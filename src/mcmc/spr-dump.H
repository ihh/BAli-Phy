// -*- C++ -*-
//
// EvolMoves fork instrumentation (github.com/ihh/BAli-Phy, branch move-instrumentation)
//
// Dump a LIBRARY of actual accepted single-SPR MOVES (before/after history pairs)
// so that the EvolMoves sampler can be tested on whether it can reproduce them.
//
// Each accepted SPR move that actually changes the topology is written as two
// histories (BEFORE applying, AFTER applying):
//
//   $BALIPHY_SPR_DUMP_DIR/move_<N>.before.tree   Newick WITH branch lengths
//   $BALIPHY_SPR_DUMP_DIR/move_<N>.before.fasta  FULL alignment (all tree nodes)
//   $BALIPHY_SPR_DUMP_DIR/move_<N>.after.tree
//   $BALIPHY_SPR_DUMP_DIR/move_<N>.after.fasta
//
// The tree is written via the canonical write_newick() (the same code that emits
// C1.trees); the alignment is reconstructed via the canonical construct()
// index-matrix (the same code that emits C1.P<n>.fastas).  Unlike C1.fastas it
// emits a row for EVERY node -- leaves carry their real input residues; internal
// (ancestral) nodes carry a '*' placeholder where present and '-' where absent,
// preserving bali-phy's exact internal indel structure (the ancestral residues
// themselves are integrated out via Felsenstein, so only homology is dumped).
// Internal rows are named by their tree label (so they map onto the .tree's
// internal node labels); an unlabeled ancestor falls back to "Anode<id>".
//
// Behaviour is unchanged when $BALIPHY_SPR_DUMP_DIR is unset (every entry point
// is a no-op).

#ifndef SPR_DUMP_H
#define SPR_DUMP_H

class alignment;
class Parameters;

namespace SPRDump
{
    // Is dumping enabled (i.e. is $BALIPHY_SPR_DUMP_DIR set)?  Cheap to call.
    bool enabled();

    // Have we already collected the cap (~50) of moves and stopped?
    bool finished();

    // Register one input partition's leaf sequences (name -> ungapped letters)
    // and its alphabet, so the dump can render real residues.  Call once per
    // partition at startup, from where the loaded alignments are in scope.
    void register_alignment(const alignment& A);

    // Call at the top of every SPR move (accepted or not).  Used to skip a
    // burn-in's worth of SPR attempts before dumping starts.
    void note_spr_attempt();

    // Call on EVERY SPR move that was accepted AND changed the topology, passing
    // the state just BEFORE the accepted move is applied and the state just AFTER.
    // Handles burn-in skip, the move cap, and env-var gating internally.
    void accepted_topology_change(const Parameters& before, const Parameters& after);
}

#endif
