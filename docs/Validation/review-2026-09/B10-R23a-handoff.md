# B10 round 23a: ABySS MergePaths, PathConsensus, PopBubbles, abyss-scaffold (branching), abyss-filtergraph; hand-off (F2140-F2179)

Worker round 23a (`B10.md` is lead-owned and was not edited). Real binaries: apt `abyss` 2.3.7-2ubuntu3 (`OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1` for `abyss-pe` as root). Source read as text only (tag 2.3.7, raw files); nothing built or run from source. WIP checkpoints on `claude/stoic-maxwell-0olr2z-wip-B10-r23a`.

## Done

| F | What | Real runs equal |
|---|------|-----------------|
| F2140-F2142 | `MergePaths` (`AbyssMergePaths`; `--no-greedy`, `--greedy`, `-s`, `-G`, `-g`; statistics line reuses `CalculateAbyssContiguity`) | 1000 / 1000 generated LEN / PATH sets (49 aborted runs not frozen) |
| F2143 | `PathConsensus` (`AbyssPathConsensus`; `-k -d -a -p -g`). DIALIGN-TX is never called by the binary: for more than two alternatives `alignGlobal.h` aligns progressively with match count `min(0, ...)` = 0 | 700 / 700 (467 consensus contigs, 35 rows with 3+ paths, 21 warnings) |
| F2144 | `PopBubbles` (`AbyssPopBubbles`; `-a -b -p -c --scaffold --SS -g --bubble-graph`) | 800 / 800 (stdout, `-g` graph, `-v` summary) |
| F2145 | branching `abyss-scaffold` (`AbyssScaffold`; `-n`, `-n A-B:S`, `-s A-B`, `--grid`, `--line`, `--complex`, `--SS`, `--min-gap`, `--max-gap`, `-G`, `-g`; .fai / ADJ + .dist / dot inputs) | 700 / 700 (2 aborted not frozen) |
| F2146 | `abyss-filtergraph` (`AbyssFilterGraph`; shims, islands, tips, `-c -C -l -L -m -T -t`, `-i`, `-r`, FASTA edge check, `--assemble --SS`) | 700 / 700 |
| F2147 | `abyss-pe` stage by stage (`abyss_pipeline_real_oracle`): filtergraph, PopBubbles, MergePaths, PathOverlap x2, PathConsensus x2, abyss-scaffold on the real stage files of 80 libraries (44 generated paired, 36 replayed from the R19e corpus) | 80 / 80 libraries at every stage |

**The open question of R19f / R20c is answered:** the 4 of 36 `abyss-pe` libraries whose final unitigs differ from the ABYSS stage 1 (cases 4, 8, 14, 27) are explained by **`abyss-filtergraph` shim removal** (`x-1` -> `x-2`) followed by `MergeContigs`; `PopBubbles` pops nothing in any of the 80 libraries (`x-2.path` empty). Locked in `Corpus_HasNonTrivialStages_AndTheFourLibrariesWhoseUnitigsDifferFromStage1AreFiltergraphShims`.

Code: `SequenceAssembler.AbyssGraphAlgorithms.cs` (shared `IAbyssGraph`, `depthFirstSearch`, `assembleDFS`, transitive edges, `constrainedSearch`, bubbles, `assemble`), `...AbyssMergePaths.cs`, `...AbyssPathConsensus.cs` (+ `AbyssAlignGlobal`), `...AbyssPopBubbles.cs`, `...AbyssScaffold.cs` (`ScGraph`), `...AbyssFilterGraph.cs`; `PoGraph` (`AbyssPathOverlap.cs`) implements `IAbyssGraph` and gained `RemoveEdge`; `AbyssFac.cs` gained `CalculateAbyssContiguityFromLengths`. Tests: `SequenceAssembler_AbyssMergePathsReal_Tests`, `SequenceAssembler_AbyssGraphToolsReal_Tests.cs` (PathConsensus, PopBubbles, abyss-scaffold, filtergraph, pipeline), MCP `AssemblyToolsR23aTests`. Docs: `Scaffolding.md` section 5.15, ASSEMBLY-SCAFFOLD-001 Evidence and TestSpec (R23a), `docs/mcp/tools/alignment/abyss_{merge_paths,path_consensus,pop_bubbles,scaffold,filter_graph}.{md,mcp.json}`. No default flipped.

## New MCP tools and the files that carry a tool count (not edited by this worker; the registration contract test and the csproj embed list were)

Added (Alignment server, 5 tools): `abyss_merge_paths`, `abyss_path_consensus`, `abyss_pop_bubbles`, `abyss_scaffold`, `abyss_filter_graph`. Files that list or count the Alignment tools and need the five rows / the new totals (+5):
- `docs/skills/_generated/tool-catalog.md`, `docs/skills/_generated/catalog.json`, `.claude/skills/bio-alignment/_generated/tools.md` (generated catalogs: regenerate)
- `docs/mcp/traceability.md` (five rows), `docs/mcp/MCP_STATUS.md` (Alignment row and the "Alignment ... tools" heading), `src/Seqeron/Mcp/Seqeron.Mcp.Alignment/README.md`
- the places that quote the server-wide total ("486 MCP tools"): `.claude/skills/seqeron-discovery/SKILL.md`, `.claude/skills/seqeron-setup/SKILL.md`, `.claude/skills/README.md`, `.github/skills/*` copies, `docs/skills/STRATEGY.md`
- `tests/Seqeron/Seqeron.Genomics.Tests/Seqeron.Genomics.Tests.csproj` (six `EmbeddedResource` lines added by this worker; shared file, additive)

## Not done (each DOABLE unless stated)

| Item | Why / plan |
|------|-----------|
| `AdjList`, `Overlap`, `SimpleGraph` ports | the stage tests feed the real `x-N.adj` / `x-4.path1`; `AdjList` is the (k-1)-mer overlap graph of a FASTA (about 300 lines), `Overlap` / `SimpleGraph` need `abyss-map` alignments; with them the whole `abyss-pe` chain could run in C# |
| `MergeContigs` as a whole-graph tool | F1372 spells single paths; the binary (`MergeContigs.cpp`) also assigns names and merges all paths of an ADJ graph (needed to reproduce `x-3.fa`) |
| `abyss-scaffold` FASTA / GFA / ASQG / SAM inputs, other output graph formats of all tools, `--db`, verbose output | formatters and readers only |
| `MergePaths -j > 1` | edge insertion order depends on OpenMP scheduling (the oracle runs `-j1`) |
| `PopBubbles` with more than 16 branches | libstdc++ `std::sort` is unstable above 16 elements; the port keeps the input order of equal coverage (tested up to 8 branches) |
| `removeSubsumedPaths` reading `end()->first` | undefined behaviour in the binary (compares an erased id with `std::map::size()` on libstdc++); treated as no match, no corpus row differs |
