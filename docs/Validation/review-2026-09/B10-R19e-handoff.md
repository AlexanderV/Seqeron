# B10 round 19e: ABySS / SSPACE parity, hand-off (F1740-F1799)

Worker round 19e (this file is the hand-off; `B10.md` is lead-owned and was not edited). Real binaries: apt `abyss` 2.3.7 (`/usr/lib/abyss/*`, `abyss-pe`), apt `sspace` 2.1.1, bowtie 1.3.1, bwa, bowtie2.

## Done

| F | What | Evidence |
|---|---|---|
| F1740 | `SequenceAssembler.AssembleAbyss` = port of ABySS `ABYSS` (load, histogram parameters, `--kc`, adjacency, erosion `-e/-E`, tip trimming `-t`, low-coverage contig removal `-c`, bubble popping `-b`, branch-point splitting, strand-specific `--SS`). Second de Bruijn oracle for `AssembleDeBruijn`. MCP `assemble_de_bruijn.engine = "abyss"` + `abyss*` options. | 150 generated read sets and 36 `abyss-pe` libraries equal the real binary (`SequenceAssembler_AbyssAssemblerReal_Tests`), oracle `tools/review/oracles/B10/abyss_assembler_real_oracle.py`, corpus `TestData/Assembly/abyss_assembler_real_oracle.jsonl.gz` |
| F1741-F1743 | real-binary behaviours reproduced / declared deviation (equal-coverage bubble ties follow the binary's hash order) | `docs/Evidence/ASSEMBLY-DBG-001-Evidence.md` (R19e) |
| F1744 | evaluation of the `ReadPlacementOptions` default flip (below), nothing flipped | this file |

## Task 3: flipping the default placement of `BuildScaffoldLinksFromPairs` to `Bowtie1Exact` (NOT flipped; the lead decides in WP17)

Measured on a private worktree of HEAD with `placement ?? ReadPlacementOptions.Bowtie1Exact` in `BuildScaffoldLinksFromPairs` (the MCP wrapper maps `bowtie2` / omitted to `null`, so it would follow the library default; `placement = "bowtie2"` would then have to map to an explicit `new ReadPlacementOptions()`).

* Library tests (`SequenceAssembler_SspaceReal_Tests`, `SequenceAssembler_ReadPairLinks_Tests`, `AssemblyReadPairsMultiKFuzzTests`; 10 tests): **2 fail, 8 pass**.
  * `SequenceAssembler_ReadPairLinks_Tests.BuildScaffoldLinksFromPairs_MatchesPlacementAndSspaceOracle`: the R1 corpus `readpairs_links_oracle.jsonl` is generated with the Bowtie 2 end-to-end model; with the flip **18 of its 34 cases differ** (default vs `Bowtie1Exact`: 18 differ; `Bowtie1Exact` vs that oracle: the same 18). The corpus would have to be regenerated against real sspace (the F1380 corpus `sspace_real_oracle.py` already is) or the test pinned to `placement: new ReadPlacementOptions()`.
  * `SequenceAssembler_SspaceReal_Tests.BuildScaffoldLinksFromPairs_DefaultBowtie2Placement_CountsMorePairsThanSspace_OnCase0`: locks the old default on purpose (weight > 42 on case 0); it must be inverted or pinned.
  * The other tests of those classes pass explicit placements or do not depend on it.
* MCP tests (`AbyssToolsTests`, `ReadPairsMultiKTests`, `ToolRegistrationContractTests`; 16 tests): **0 fail**.
* Docs that would need a text change: `docs/mcp/tools/alignment/build_scaffold_links_from_pairs.{md,mcp.json}` (`placement` default), `docs/algorithms/Extended_Assembly/Scaffolding.md`, `docs/Evidence/ASSEMBLY-SCAFFOLD-001-Evidence.md`, `tests/TestSpecs/ASSEMBLY-SCAFFOLD-001.md`, and the `[Description]` of `placement` in `AlignmentTools.BuildScaffoldLinksFromPairs`.
* No tool-count or catalog files change (no tool is added or removed).

## Not done in this round (each DOABLE; nothing is impossible, the round ended on the run time of the ABYSS port and its oracle)

| Item | Real artifact | Notes for the next worker |
|---|---|---|
| `PathOverlap` | `/usr/lib/abyss/PathOverlap` (also stage `x-4.path*` of every paired `abyss-pe` run; the stage files are in the corpus rows `kind: pe`, `stages["4"]`) | source: bcgsc/abyss `PathOverlap/PathOverlap.cpp`; inputs are the `.dot` graph + paths; the oracle script needs `--dot`/`--adj` inputs from `AdjList` |
| `MergePaths`, `PathConsensus` | `/usr/lib/abyss/MergePaths`, `PathConsensus` (`x-7`, `x-8` stages) | PathConsensus aligns path branches with the same overlap/consensus code that F1372 ported (`mergeContigs/createConsensus`) |
| branching-graph `abyss-scaffold` (`--complex`, `--SS`, `-n A-B:S`) | `/usr/lib/abyss/abyss-scaffold` | F1373 covered chains only; the paired corpus rows (12 libraries) hold the real `x-6.path` stages |
| `abyss-fixmate` | `/usr/bin/abyss-fixmate` | emits the histogram that `DistanceEst` (F1370) reads |
| ABYSS-level `PopBubbles` / `abyss-filtergraph` | `/usr/lib/abyss/PopBubbles`, `abyss-filtergraph` | they explain the 4 of 36 `abyss-pe` libraries whose final unitigs differ from the ABYSS stage-1 contigs |
| SSPACE contig extension `-x 1` (`-m/-o/-r/-t`), several libraries, `-g > 0`, repeat edges / `-a` on branching graphs, `.summaryfile` insert statistics (>= 80 runs per feature) | `sspace` 2.1.1 + bowtie 1.3.1 | F1380/F1381 cover the links and the merge; the extension reads (`.extendedcontigs`) are not ported |

F-numbers F1745-F1799 are unused and reserved for these items.
