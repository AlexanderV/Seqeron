# B10 round 20c: Bowtie 2 paired reporting, ABySS PathOverlap; hand-off (F1900-F1979)

Worker round 20c (this file is the hand-off; `B10.md` is lead-owned and was not edited). Real binaries: apt `bowtie2` 2.5.2-1, `abyss` 2.3.7-2ubuntu3 (`OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1` for `abyss-pe` as root).

## Done

| F | What | Evidence |
|---|---|---|
| F1900-F1902 | Bowtie 2 paired `-k` / `-a`: `AlignReadPairMulti` (`SequenceAssembler.Bowtie2PairedMulti.cs`), `ReportingState` with `khits`, pair `selectByScore`, XS / YS / MAPQ 255 rules, per-alignment mate rescue, `--tighten` off, `-D` / extend / DP / ungapped / per-range mate-streak scaling | 7,560 pair rows of the real bowtie2 2.5.2 equal (`SequenceAssembler_Bowtie2RealR20c_Tests`), oracle `bowtie2_real_r20c_oracle.py`, corpus `bowtie2_real_r20c_oracle.jsonl.gz` |
| F1903 | `--nofw` / `--norc` for pairs through the mate orientation (`Bowtie2SearchOptions.NoReverse`) | 2,160 rows equal |
| F1904 | `-I/-X/--no-mixed/--no-discordant/--no-contain/--no-overlap/--dovetail/--ff/--rf` on the FULL SAM record (FLAG POS MAPQ CIGAR PNEXT TLEN AS XS YS XN XM XO XG NM MD ZS YT) | 8,208 rows equal, no defect |
| F1905 | `XN:i` was a constant 0 (single end and pairs) | 960 pair rows + 2,200 single-end rows over N-bearing references equal |
| F1906 | `-d` does not exist in bowtie2 2.5.2 (2.5.5 adds it): cannot be compared, not implemented | `bowtie2 --help` |
| F1913 (OPEN) | `--local -N 1` over N-bearing references: 2 of 440 rows align in the real binary and not in the port | `SingleEndOverNReference_...` excludes those rows |
| F1940 | ABySS `PathOverlap` (`--overlap`, `--assemble`, `--assemble --SS`, `--trim`, `-r`, `-g` ADJ graph): `AbyssPathOverlap`, MCP `abyss_path_overlap` | 960 / 960 real runs equal (paths, repeats, graph) (`SequenceAssembler_AbyssPathOverlapReal_Tests`), oracle `abyss_pathoverlap_real_oracle.py` |

`Heuristic` default flip (WP17): evidence recorded in `docs/Evidence/ASSEMBLY-COVER-001-Evidence.md` (R20c), nothing flipped.

## New MCP tool and the files that carry a tool count (not edited by this worker, except the contract test)

Added: `abyss_path_overlap` (Alignment server, 1 tool; `docs/mcp/tools/alignment/abyss_path_overlap.{md,mcp.json}` written). Existing tools changed: `align_read_pair` (`reportLimit`, `reportAll`, `noForward`, `noReverse`, `seedMismatches`, result `records`), `align_read_multi` (`referenceNs`). Files that list or count the Alignment tools and need the row / the new totals:
- `tests/Seqeron/Seqeron.Mcp.Alignment.Tests/Contracts/ToolRegistrationContractTests.cs` (name added by this worker; any server-wide total test is the lead's)
- `docs/skills/_generated/tool-catalog.md`, `docs/skills/_generated/catalog.json`, `.claude/skills/bio-alignment/_generated/tools.md` (generated catalogs: regenerate)
- `docs/mcp/traceability.md`, `docs/mcp/MCP_STATUS.md`, `src/Seqeron/Mcp/Seqeron.Mcp.Alignment/README.md` (tool list / counts)
- `.claude/skills/seqeron-discovery/SKILL.md` and the other places that quote the MCP tool total (+1)

## Not done (each DOABLE; the round ended on the run time of the .NET builds at load 13-17, 4-8 minutes each)

Sources fetched as text (tag 2.3.7, raw files): `MergePaths/MergePaths.cpp` (1545 lines), `MergePaths/PathConsensus.cpp` (PathConsensus lives in the `MergePaths` directory, not in `PathConsensus/`), `PopBubbles/PopBubbles.cpp` (730), `Scaffold/scaffold.cc` (1186), `abyss-filtergraph` (source file not located: not at `FilterGraph/abyss-filtergraph.cc`), `Graph/*` (the graph model needed by all of them is now ported in `SequenceAssembler.AbyssPathOverlap.cs`: `PoGraph` = `ContigGraph<DirectedGraph>` without vertex / edge properties).

| Item | Real artifact | Plan |
|---|---|---|
| `MergePaths` | `/usr/lib/abyss/MergePaths` | stage `x-4.path1 -> x-4.path2` (`MergePaths -o x-4.path2 - x-4.path1` with the `.fai` of x-3 and x-4 on stdin). Oracle: run the pipeline `AdjList`, `abyss-fixmate`, `DistanceEst`, `Overlap`, `SimpleGraph` on a library that has repeats; freeze `.fai`, `path1` and the output. The ADJ graph and path file formats are already parsed by `PoGraph.ReadAdj` / `AbyssPathOverlap` |
| `PathConsensus` | `/usr/lib/abyss/PathConsensus` | needs the F1372 `createConsensus` / `alignOverlap` code (`SequenceAssembler.AbyssMerge.cs`) plus the branch-alignment search of `PathConsensus.cpp`; inputs `x-3.fa x-4.fa x-4.adj x-4.path3` |
| branching `abyss-scaffold` | `/usr/lib/abyss/abyss-scaffold` | `scaffold.cc` on `PoGraph`: `--complex`, `--SS`, `-n A-B:S`; inputs `.dist.dot` lines (F1370 writes them) and contig lengths; the generator of this round (`make_chain_graph` / `make_graph` of `abyss_pathoverlap_real_oracle.py`) already writes graphs with branches |
| ABYSS-level `PopBubbles` / `abyss-filtergraph` | `/usr/lib/abyss/PopBubbles`, `abyss-filtergraph` | explain the 4 of 36 `abyss-pe` libraries whose unitigs differ from the stage-1 contigs; same ADJ + `.fa` inputs (`AdjList --adj x-1.fa` is reproducible from the stored `x-1.fa` stage) |
| `PathOverlap` other graph formats (`--dot`, `--asqg`, `--gfa`, `--sam`) | `PathOverlap --dot` | the ADJ writer (`PoGraph.WriteAdj`) and the vertex / edge properties are modelled; `write_dot` etc. are formatters |
| paired `-d` | bowtie2 2.5.5 | not installable (apt has 2.5.2) |
| `--local -N 1` over reference Ns (F1913) | `bowtie2 --local -N 1` | 2 rows in `bowtie2_real_r20c_oracle.jsonl.gz`: `Q143` / `Q183` of set `N1`/`N2` |
