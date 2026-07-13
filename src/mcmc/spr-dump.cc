// EvolMoves fork instrumentation (github.com/ihh/BAli-Phy, branch move-instrumentation)
//
// Dump accepted single-SPR (before, after) HISTORY pairs on a running chain, so
// the EvolMoves sampler can be tested on whether it can reproduce them.  See
// spr-dump.H for the file format.  No behaviour change when $BALIPHY_SPR_DUMP_DIR
// is unset.

#include "mcmc/spr-dump.H"

#include <cstdlib>            // for getenv
#include <fstream>
#include <map>
#include <set>
#include <algorithm>
#include <string>
#include <vector>
#include <filesystem>

#include "models/parameters.H"          // for Parameters, write_newick
#include "models/TreeInterface.H"
#include "alignment/alignment.H"
#include "sequence/alphabet.H"
#include "sequence/sequence.H"
#include "sequence/sequence-format.H"   // for write_fasta
#include "dp/2way.H"                     // for construct(), pairwise_alignment_t
#include "util/matrix.H"
#include "util/myexception.H"
#include "util/log-level.H"             // for log_verbose

using std::string;
using std::vector;
using std::map;
namespace fs = std::filesystem;

namespace SPRDump
{
    // --- configuration (read once from the environment) ----------------------

    // Skip this many SPR ATTEMPTS (accepted or not) before we start dumping, so
    // the chain is past burn-in.  Overridable with $BALIPHY_SPR_DUMP_BURNIN.
    static const long DEFAULT_BURN_IN_SKIP = 1500;
    // Stop after this many (before,after) pairs are written.  Overridable with
    // $BALIPHY_SPR_DUMP_MAX.
    static const int  DEFAULT_MAX_MOVES    = 50;

    static long env_long(const char* name, long fallback)
    {
        if (const char* v = std::getenv(name))
            try { return std::stol(v); } catch (...) {}
        return fallback;
    }

    struct Config
    {
        bool   active = false;
        string dir;
        long   burn_in = DEFAULT_BURN_IN_SKIP;
        int    max_moves = DEFAULT_MAX_MOVES;
        Config()
        {
            if (const char* p = std::getenv("BALIPHY_SPR_DUMP_DIR"))
            {
                dir = p;
                active = true;
                burn_in   = env_long("BALIPHY_SPR_DUMP_BURNIN", DEFAULT_BURN_IN_SKIP);
                max_moves = (int)env_long("BALIPHY_SPR_DUMP_MAX", DEFAULT_MAX_MOVES);
                std::error_code ec;
                fs::create_directories(dir, ec);
            }
        }
    };
    static Config& config() { static Config C; return C; }

    bool enabled() { return config().active; }

    // --- captured input leaf sequences (name -> ungapped residue letters) -----

    struct LeafLetters
    {
        std::shared_ptr<const alphabet> alph;
        map<string, vector<int>> by_name;   // ungapped residue indices, input order
    };
    static LeafLetters& leaves() { static LeafLetters L; return L; }

    void register_alignment(const alignment& A)
    {
        if (not enabled()) return;
        auto& L = leaves();
        if (not L.alph) L.alph = A.get_alphabet_ptr();
        // convert_to_letters() strips gaps -> ungapped residue indices, in the
        // sequence's input residue order (the same order construct()'s index
        // matrix counts residues in).
        auto seqs = A.convert_to_letters();
        for (int i = 0; i < A.n_sequences(); i++)
            L.by_name[A.seq(i).name] = seqs[i];
    }

    // --- the dump -------------------------------------------------------------

    static long n_attempts = 0;   // SPR moves attempted (accepted or not)
    static int  n_written  = 0;   // pairs actually written

    bool finished() { return n_written >= config().max_moves; }

    void note_spr_attempt()
    {
        if (enabled()) n_attempts++;
    }

    // Canonical leaf-bipartition key for one internal branch: the sorted list of
    // leaf-node ids on the smaller side (ties broken lexicographically).  Leaves
    // are nodes 0..n_leaves-1 (bali-phy convention), so the same physical split
    // gets the same key in two different trees over the same taxa.
    static string bipartition_key(ParametersTreeInterface t, int b, int n_leaves)
    {
        std::vector<int> side, other;
        auto part = t.partition(b);                 // node set on target side of b
        for (int leaf = 0; leaf < n_leaves; leaf++)
            (part.count(leaf) ? side : other).push_back(leaf);
        std::vector<int>& s = (side.size() < other.size()
                               or (side.size() == other.size() and side < other))
                              ? side : other;
        std::sort(s.begin(), s.end());
        string key;
        for (int x : s) { key += std::to_string(x); key += ','; }
        return key;
    }

    static std::set<string> leaf_bipartitions(const Parameters& P)
    {
        auto t = P.t();
        int n_leaves = t.n_leaves();
        std::set<string> bips;
        for (int b : t.internal_branches())
            bips.insert(bipartition_key(t, b, n_leaves));
        return bips;
    }

    // Robinson-Foulds distance between two histories' topologies (symmetric
    // difference of their non-trivial leaf-bipartition sets).  A single SPR that
    // changes the topology gives RF == 2.
    static int rf_distance(const Parameters& a, const Parameters& b)
    {
        auto A = leaf_bipartitions(a);
        auto B = leaf_bipartitions(b);
        int d = 0;
        for (const auto& x : A) if (not B.count(x)) d++;
        for (const auto& x : B) if (not A.count(x)) d++;
        return d;
    }

    // Node-keyed reimplementation of dp/2way.cc's Construct: build the alignment
    // index matrix M(column, node) from a tree + its per-branch pairwise
    // alignments.  bali-phy's construct(TreeInterface, vector) indexes the
    // pairwise vector by SIGNED branch id (target.reverse() = -b), which is not
    // usable from a std::vector; so we key everything by node instead, fetching
    // each node's incoming (parent->node) pairwise alignment by node pair.  The
    // column-emission logic (write_match / write_insertions / main loop) is a
    // faithful copy of Construct, which is the same algorithm that emits
    // C1.P<n>.fastas.
    struct NodeConstruct
    {
        // All of A / pos / L / children are NODE-keyed, exactly as in Construct.
        std::vector<pairwise_alignment_t> A;   // A[node] = parent(node) -> node
        std::vector<int> pos, L;
        std::vector<std::vector<int>> children;
        matrix<int> M;
        int c = 0;

        // Read a state of node's incoming alignment and pass it down to children.
        // (Verbatim from dp/2way.cc Construct::write_match.)
        void write_match(int node0)
        {
            using namespace A2;
            int S = states::E;
            if (pos[node0] < A[node0].size())
            {
                S = A[node0].get_state(pos[node0]);
                pos[node0]++;
            }
            if (S == states::M or S == states::E)
                for (int n : children[node0])
                    write_match(n);
            if (S == states::M)
                M(c, node0) = L[node0]++;
        }

        // Emit columns of node's insertions (G1) before the next non-insert state.
        // (Verbatim from dp/2way.cc Construct::write_insertions.)
        int write_insertions(int node0)
        {
            using namespace A2;
            while (true)
            {
                for (int n : children[node0])
                    write_insertions(n);
                if (pos[node0] >= A[node0].size())
                    return states::E;
                int S = A[node0].get_state(pos[node0]);
                if (S != states::G1) return S;
                for (int n : children[node0])
                    write_match(n);
                M(c, node0) = L[node0]++;
                c++;
                pos[node0]++;
            }
        }

        NodeConstruct(const Parameters& P, ParametersTreeInterface t)
            : A(t.n_nodes()), pos(t.n_nodes(), 0), L(t.n_nodes(), 0),
              children(t.n_nodes())
        {
            using namespace A2;

            // 1. Record, per node, its incoming (parent->node) pairwise alignment
            //    and its children.  get_pairwise_alignment() accepts the signed
            //    directed branch id natively (this is what Construct could not do
            //    via a std::vector indexed by signed b).
            std::vector<int> branches = t.all_branches_from_node(0);
            for (int b : branches)
            {
                int target = t.target(b);
                A[target] = P[0].get_pairwise_alignment(b);
                children[target] = t.branches_after(b);
                for (int& x : children[target])
                    x = t.target(x);
            }

            // 2. Total number of alignment columns (== Construct step 2).
            int b0 = branches[0];
            int source0 = t.source(b0);   // the root, node 0
            int target0 = t.target(b0);
            int AL = A[target0].length1();
            for (int b : branches)
                AL += A[t.target(b)].count(states::G1);

            // 3. Walk, driven by the root's first child (== Construct step 3-4).
            M.resize(AL, t.n_nodes(), -1);
            while (true)
            {
                int S = write_insertions(target0);
                write_match(target0);
                if (S == states::E) break;
                M(c, source0) = L[source0]++;
                c++;
            }
        }
    };

    // Build the gapped letter strings for the current state of P, by
    // reconstructing the alignment index matrix (NodeConstruct, == the C1.fastas
    // algorithm).  Emits a row for EVERY tree node — leaves AND internal
    // (ancestral) nodes.  Leaf rows substitute the captured input residue letters
    // (mirroring the Haskell substituteLetters logger).  Internal nodes carry no
    // observed residue (bali-phy integrates ancestral residues out via
    // Felsenstein); only their HOMOLOGY matters — which columns the node is
    // present in — so internal rows get a '*' placeholder where present and the
    // gap letter where absent.  This matches the EvolMoves convention
    // (historyToStockholm writes ancestral nodes as '*'-placeholder rows, which
    // its parser maps to present-but-residue-marginalised), so EvolMoves loads
    // bali-phy's EXACT internal indel structure instead of re-imputing it.
    static vector<sequence> full_alignment(const Parameters& P)
    {
        auto t = P.t();

        NodeConstruct NC(P, t);
        const matrix<int>& M = NC.M;

        const alphabet& a = *leaves().alph;

        // Robust leaf test independent of node-numbering convention.
        std::set<int> leafset;
        for (int ln : t.leaf_nodes()) leafset.insert(ln);

        // 3. Emit one gapped letter-string per tree node (leaves + ancestors).
        //    EVERY column is kept (including internal-only insertion columns), so
        //    the dump preserves bali-phy's full indel structure.  Internal rows
        //    carry '*' where present and the gap letter where absent.
        vector<sequence> out;
        for (int n = 0; n < t.n_nodes(); n++)
        {
            const bool is_leaf = leafset.count(n) > 0;

            string name;
            if (auto lbl = t.label(n)) name = *lbl;
            else if (is_leaf)
                throw myexception() << "SPR-dump: leaf node " << n << " has no label";
            else
                name = "Anode" + std::to_string(n);   // unlabeled-ancestor fallback

            const vector<int>* letters = nullptr;
            if (is_leaf)
            {
                auto it = leaves().by_name.find(name);
                if (it == leaves().by_name.end())
                    throw myexception() << "SPR-dump: no captured input letters for leaf '" << name << "'";
                letters = &it->second;
            }

            string row;
            row.reserve(M.size1());
            int n_chars = 0;
            for (int c = 0; c < (int)M.size1(); c++)
            {
                int idx = M(c, n);
                if (idx >= 0)
                {
                    if (is_leaf)
                    {
                        if (idx >= (int)letters->size())
                            throw myexception() << "SPR-dump: residue index " << idx
                                                << " out of range for leaf '" << name
                                                << "' (length " << letters->size() << ")";
                        row += a.lookup((*letters)[idx]);
                    }
                    else
                        row += '*';                       // present; residue marginalised
                    n_chars++;
                }
                else
                    row += a.gap_letter;
            }

            // Strong self-check on LEAVES: the leaf sequences are immutable input,
            // so the reconstructed residue count must equal the model's sequence
            // length.  (Ancestral lengths are sampled state, not checkable.)
            if (is_leaf && n_chars != P[0].seqlength(n))
                throw myexception() << "SPR-dump: leaf '" << name << "' reconstructed "
                                    << n_chars << " residues but seqlength is "
                                    << P[0].seqlength(n);

            out.push_back(sequence(name, ""));
            static_cast<string&>(out.back()) = row;
        }
        return out;
    }

    static void write_state(const Parameters& P, const string& stem)
    {
        // Tree: canonical Newick WITH branch lengths (same writer as C1.trees).
        {
            std::ofstream f(stem + ".tree");
            f << write_newick(P, /*print_lengths=*/true) << "\n";
        }
        // Full alignment: FASTA with a row per tree node — leaves (real residues)
        // AND internal/ancestral nodes ('*' placeholder where present, '-' where
        // absent).  Carries bali-phy's exact internal indel structure so EvolMoves
        // does not have to re-impute ancestral presence.
        {
            vector<sequence> seqs = full_alignment(P);
            std::ofstream f(stem + ".fasta");
            sequence_format::write_fasta(f, seqs);
        }
    }

    void accepted_topology_change(const Parameters& before, const Parameters& after)
    {
        if (not enabled()) return;

        // Skip burn-in (gated on SPR attempts so far).
        if (n_attempts < config().burn_in) return;

        // Cap.
        if (n_written >= config().max_moves) return;

        // Only meaningful with a captured alphabet (i.e. at least one partition
        // registered its sequences).
        if (not leaves().alph) return;

        // The caller fires this whenever it adopted the new-tree option (C==1),
        // but that does NOT guarantee a single-SPR topology change: the regraft
        // target can be adjacent (no change, RF 0), and some paths can land >1
        // SPR away (RF 4).  Require an EXACT single SPR (RF == 2) so the library
        // contains only genuine adjacent histories.
        int rf = rf_distance(before, after);
        if (rf != 2)
        {
            if (log_verbose >= 2)
                std::cerr << "[SPR-dump] skipped a C==1 move with RF=" << rf
                          << " (not a single SPR)\n";
            return;
        }

        try
        {
            int N = n_written;   // 0-based move index in the dumped library
            string base = config().dir + "/move_" + std::to_string(N);
            write_state(before, base + ".before");
            write_state(after,  base + ".after");
            n_written++;
            if (log_verbose >= 1)
                std::cerr << "[SPR-dump] wrote accepted single-SPR move " << N
                          << " (RF=2; " << n_written << "/" << config().max_moves
                          << ", after " << n_attempts << " SPR attempts) to "
                          << config().dir << "\n";
        }
        catch (std::exception& e)
        {
            // Never let instrumentation abort the chain.
            if (log_verbose >= 0)
                std::cerr << "[SPR-dump] skipped a move: " << e.what() << "\n";
        }
    }
}
