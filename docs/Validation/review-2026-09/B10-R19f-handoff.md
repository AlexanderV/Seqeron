# B10 round 19f: SSPACE features and abyss-fixmate; ABySS path-graph hand-off (F1745-F1799)

Worker round 19f (this file is the hand-off; `B10.md` is lead-owned and was not edited). Real binaries: apt `sspace` 2.1.1+dfsg-7, `bowtie` 1.3.1, `abyss` 2.3.7-2ubuntu3 (`OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1` for `abyss-pe` as root).

## Done

| F | What | Evidence / tests |
|---|---|---|
| F1780 | SSPACE contig extension `-x 1` (`-m -o -r -t -g -u`) = `ExtendContigsSspace`, MCP `sspace_scaffold` | 160 of 160 real `.extendedcontigs.fasta` equal (`SequenceAssembler_SspaceFeatures_Tests`) |
| F1781 | real behaviours: `-t` trims also unextended contigs, `-x 1 -z>0` scaffolds the original contigs, 1-based header counter, tie rules | same tests |
| F1782 | `-g 1..3`: exhaustive Hamming `bowtie -v g -m 1` (`PlaceReadPairsSspace`) | 96 runs equal; `Bowtie1Exact` differs on 17 of 48 `-x 0` runs |
| F1783 | mapping on contig edges only (`processContig` / `StoreResults`) | 112 edge runs equal; the whole-contig `Bowtie1Exact` path differs on 54 of 112 |
| F1784 | pairs with N dropped, duplicate filter on reads as sequenced and before the same-contig test | repeat / multi / edge corpora (PCR duplicates) |
| F1785 | several libraries = `RunSspace` | 90 runs equal |
| F1786 | repeat edges / `-a` on branching graphs: confirmed, no defect | 96 runs (56 with repeated edges) equal |
| F1787 | `.summaryfile.txt` read-pair statistics, mean / median insert size | all runs of the five corpora |
| F1788 | MCP: `placement = "sspace"` + `maxMismatches`, `sspace_scaffold` | `AbyssToolsTests` |
| F1745-F1746 | `abyss-fixmate` = `AbyssFixMate`, MCP `abyss_fixmate` | 240 of 240 real runs equal (`SequenceAssembler_AbyssFixMateReal_Tests`) |

Nothing flipped: the default placement of `BuildScaffoldLinksFromPairs` is still the Bowtie 2 model (see the R19e hand-off, task 3).

## New MCP tools and the files that carry a tool count (not edited by this worker, except the contract test)

Added: `sspace_scaffold`, `abyss_fixmate` (Alignment server, 2 tools; `docs/mcp/tools/alignment/*.md` and `*.mcp.json` written). Files that list or count the Alignment tools and need the two rows / the new totals:
- `tests/Seqeron/Seqeron.Mcp.Alignment.Tests/Contracts/ToolRegistrationContractTests.cs` (the two names were added by this worker; any server-wide total test is the lead's)
- `docs/skills/_generated/tool-catalog.md`, `docs/skills/_generated/catalog.json`, `.claude/skills/bio-alignment/_generated/tools.md` (generated catalogs: regenerate)
- `docs/mcp/traceability.md` (two rows), `docs/mcp/MCP_STATUS.md` and `src/Seqeron/Mcp/Seqeron.Mcp.Alignment/README.md` (tool list / counts)
- `.claude/skills/seqeron-discovery/SKILL.md` and the other places that quote "486 MCP tools" (+2)

## Not done (each DOABLE; the round ended with the SSPACE work and the run time on a machine at load 30-80)

Sources fetched as text (tag 2.3.7, raw files): `PathOverlap/PathOverlap.cpp` (734 lines), `MergePaths/MergePaths.cpp` (1545), `PopBubbles/PopBubbles.cpp` (730), `Scaffold/scaffold.cc` (1186), `Common/ContigPath.h` (86). `PathConsensus` is not at `PathConsensus/PathConsensus.{cpp,cc}` in the tag (404): find its file name first. The stage files `x-3 .. x-8` of the 12 paired libraries are in `abyss_assembler_real_oracle.jsonl.gz` (rows `kind: pe`, `stages`); fresh `abyss-pe` runs need the `.dot`/`.adj` graph (`AdjList`) as extra frozen files, which the current corpus does not keep.

| Item | Real artifact | Plan |
|---|---|---|
| `PathOverlap` | `/usr/lib/abyss/PathOverlap` | oracle: run `AdjList -k K --adj x-1.fa`, `abyss-fixmate`, `DistanceEst`, `abyss-scaffold`, then `PathOverlap --overlap --graph x-3.dot x-3.path` and freeze `.dot`, input paths and output; port `PathOverlap.cpp` on `ContigPath` |
| `MergePaths`, `PathConsensus` | `/usr/lib/abyss/MergePaths`, `PathConsensus` | same frozen inputs; `PathConsensus` uses the `mergeContigs/createConsensus` code of F1372 |
| branching `abyss-scaffold` (`--complex`, `--SS`, `-n A-B:S`) | `/usr/lib/abyss/abyss-scaffold` | `scaffold.cc` + `ContigGraph` + `Graph/*`; inputs are `.dist` lines (the F1370 port writes them) and contig lengths; generate libraries with repeat contigs so that the graph branches |
| ABYSS-level `PopBubbles` / `abyss-filtergraph` | `/usr/lib/abyss/PopBubbles`, `abyss-filtergraph` | the 4 of 36 `abyss-pe` libraries whose unitigs differ from the ABYSS stage 1 |

SSPACE items not covered: TAB-file libraries (`-l` with `TAB`), `-T > 1` (multi-thread bowtie output order), `-p` dot output, `-u` unpaired reads in the real comparison (the code path exists and is unit-tested only through the extension API), and the fractional branch of `StoreResults` (all corpora have an integral `insert*(1+error)+200`).
