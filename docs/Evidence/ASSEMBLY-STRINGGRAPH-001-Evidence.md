# Evidence: ASSEMBLY-STRINGGRAPH-001 — string-graph assembly (R1-WP19, audit item A1-3)

## Sources actually opened
- SGA (jts/sga, master) raw sources, fetched 2026-12-03 with a neutral User-Agent: `src/StringGraph/SGVisitors.cpp` (`SGTransitiveReductionVisitor::visit`
  lines 46-142: FUZZ = 10, stage 1 `trans_len <= longestLen`, stage 2 `len < FUZZ || j == 0`, decisions recorded on edge colours and applied in
  `postvisit` via `sweepEdges`, twin removed with the edge; `SGTrimVisitor` lines 297-340: remove vertex with no edges, or no edges in one direction, and
  `getSeqLen() < m_minLength`; `SGSmoothingVisitor` lines 527-780), `src/StringGraph/SGSearch.cpp` (`findVariantWalks`, `findCollapsedWalks`: MAX_WALKS 10,
  MAX_DISTANCE 5000, same end orientation, cleanly-removable closure), `src/SGA/assemble.cpp` (order containment → [TR] → simplify → trim rounds → simplify →
  bubble rounds; defaults `-x 10 -l 300 -b 3 -d 0.05 -g 0.01 --max-indel 20`).
- **Not opened:** Myers 2005 (academic.oup.com / PMC / doi.org return an anti-bot page, Europe PMC has no full text) and Simpson & Durbin 2012 (PMC / cshlp blocked).
  The reduction is therefore verified against SGA's code, which implements Myers' Algorithm 1 and cites it. (The brief's citation "Suppl.1 i79" is Suppl 2 ii79-85 per Europe PMC metadata.)

## Numbers
- Oracle `tools/review/oracles/B10/string_graph_oracle.py tr 20261203 1200` (independent Python port; dict adjacency; random bidirected graphs and exact overlap graphs of genome
  reads on both strands, fuzz in {0, 3, 10}): 51 453 edges, 29 353 removed, 834 of 1200 graphs lose at least one edge. C# `TransitiveReduceStringGraph` = oracle in 1200/1200 (edge sets).
- `genome 7 300` (repeat-free 80-200 bp genomes with unique 10-mers on both strands, reads 30-50 bp at step 5-15, random strand, minOverlap 15, identity 1): C# `AssembleStringGraph` = one contig equal
  to the canonical genome in 300/300, `AssembledReads` = read count.
- Hand values: A→B 5, B→C 5, A→C 10, fuzz 0: A→C removed (5 + 5 ≤ 10); A→B 5, A→C 8, B→D 3, B→C 12: nothing removed (5 + 12 > 8, C not shortest edge of B).

## Deviations recorded
Tip removal opt-in (SGA default 300 deletes short genome ends); only simple (unbranched-chain) bubbles recognised instead of SGA's BFS search tree; SGA's cumulative `gapLength` used as the longest-indel
measure is replaced by the longest single indel run; tie order of equal-length edges fixed by target node. No SGA binary was built or run (not attempted: the oracle is a source transcription).
