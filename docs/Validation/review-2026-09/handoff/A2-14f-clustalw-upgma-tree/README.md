**STATUS: INTEGRATED (2026-12-10, B09 WP108c / F406; `returned/A2-14f-clustalw-upgma-tree-out.zip` -> `clustalw_upgma_tree_oracle.jsonl.gz`: 1 800 sets, run twice each, 0 non-deterministic; the port equals all 1 800 byte for byte in stdout, stderr, exit status and every file, first run; the 22 "crash" rows are exit status 255 refusals, not signals; the `-O2` build segfaults on 20 of 20 probe sets).**

# TEMPORARY hand-off package A2-14f-clustalw-upgma-tree - oracle for ClustalW 2.1 `-TREE -CLUSTERING=UPGMA` (Docker, for the user's Mac)

**Why.** B09 audit item R15-6 (A2-14f) asks for the tree commands of ClustalW. `-TREE` with the default neighbour joining, `-BOOTSTRAP`, `-OUTPUTTREE`, `-KIMURA`, `-TOSSGAPS`, `-PIM`, `-STATS`, `-SEED`, `-BOOTLABELS` and the input readers are
integrated against the installed `/usr/bin/clustalw` (`TestData/Alignment/clustalw_tree_oracle.jsonl.gz`, `clustalw_input_formats_oracle.jsonl.gz`: 2 700 + 2 700 sets, byte for byte). `-TREE -CLUSTERING=UPGMA` is the rooted tree of
`RootedClusterTree::treeFromAlignment` (`UPGMAAlgorithm` verbose log "UPGMA Method", `RootedTreeOutput::printPhylipTree` / `printNexusTree`); the installed binary (Debian 2.1+lgpl-7, `-O2`) **segmentation-faults on every UPGMA run**
(the earlier package `../A2-14-clustalw-upgma` found the same source built at `-O0` runs to the end). The port is `ClustalWTreeCommands.RootedTreeFromAlignment` in `Seqeron.Genomics.ClustalW` (the UPGMA algorithm itself, `ClustalWAligner.ClustalWUpgmaTree`, is
locked by the 600 + 800 sets of `A2-14-clustalw-upgma` / `A2-14-upgma-iteration`); what is new and unverified is the file output of `-TREE` (the `.nj` log, the `.ph` and `.tre` trees of a rooted tree, the stream formats of the heights, the two-sequence special cases, and the files / messages shared with the NJ run).

| | |
|---|---|
| `inputs/cases.jsonl.gz` | 1 800 sets = 6 groups x 300 (`upgmatree`, `upgmaoutputtree`, `upgmakimura`, `upgmatossgaps`, `upgmapim`, `upgmastats`): the option groups of `scripts/alignment/generate_clustalw_tree_oracle.py` with `-TREE -CLUSTERING=UPGMA`, written by `make_cases.py` (deterministic; the committed file is reproduced exactly) |
| `run_cases.py` | runs every set TWICE with the `-O0` build in two fresh directories (empty environment except PATH), writes `out/clustalw_upgma_tree_oracle.jsonl.gz` (stdout, stderr, exit status and every file written), `out/nondeterministic.txt`, `out/SUMMARY.txt`, `out/probe.txt` (the `-O2` build on 20 sets: documents the crash) |
| pre-flight | one tiny UPGMA `-TREE` run must exit 0 and write the `.ph` file, else `PREFLIGHT FAILED` is printed and nothing else runs (a dead run costs the image build only) |
| `selftest.py` | network-free, a few seconds: the harness against mock programs (works / crashes / not deterministic / missing) and the shape of `inputs/cases.jsonl.gz`; `run.sh` runs it first |

## Run it (Apple Silicon: x86-64 image, emulated; docker must be running)

```bash
cd docs/Validation/review-2026-09/handoff/A2-14f-clustalw-upgma-tree
./run.sh                  # self-test, builds the image (two builds of ClustalW from the Debian source: about 10 - 25 minutes emulated), runs 1 800 sets twice (a few minutes), zips ./out
ls -l returned/           # A2-14f-clustalw-upgma-tree-out.zip
```

`run.sh` needs only `docker`, `python3` (for the self-test) and `zip` or `tar`. Nothing aborts: a set on which the program fails is recorded with its exit status. No account data; the source download uses the User-Agent `Seqeron-review/1.0`.

## What to send back

`returned/A2-14f-clustalw-upgma-tree-out.zip` (or `.tar.gz`), kept in this repository under `docs/Validation/review-2026-09/handoff/A2-14f-clustalw-upgma-tree/returned/` (`out/ENV.txt`, `out/build_O0.log`, `out/build_O2.log`, `out/preflight.txt`,
`out/fetch_src.sha256`, `out/clustalw_upgma_tree_oracle.jsonl.gz`, `out/nondeterministic.txt`, `out/SUMMARY.txt`, `out/probe.txt`, `out/run.log`).

## How the next session integrates it

1. In a NEW EMPTY directory: `python3 -I <repo>/scripts/alignment/build_clustalw_upgma_tree_oracle.py <repo>/docs/.../returned/A2-14f-clustalw-upgma-tree-out.zip <repo>/tests/Seqeron/Seqeron.Genomics.ClustalW.Tests/TestData/Alignment/clustalw_upgma_tree_oracle.jsonl.gz` (the archive is untrusted: only the one member is read, validated, never extracted).
2. Add `<EmbeddedResource Include="TestData\Alignment\clustalw_upgma_tree_oracle.jsonl.gz" />` to `Seqeron.Genomics.ClustalW.Tests.csproj` and a test like `SequenceAligner_ClustalWTreeCommands_Tests.Group_ReproducesTheProgram_ByteForByte` for the six groups (`ClustalWProgramOracle.Load("clustalw_upgma_tree_oracle.jsonl")`); the first run shows the differences, which are fixed in `ClustalWTreeCommands.RootedTreeFromAlignment` (the nodes of the algorithm are already verified; look first at the stream state of the `.nj` log: `fixed` after the distance lines, `setprecision(5)` of the join heights).
3. A set the `-O0` program itself crashes on (exit status 139 / -11) is an oracle row of a crash: the port must then throw a clear `NotSupportedException` for that input, decided when the rows are read. If `nondeterministic.txt` lists sets, they are not oracle rows and are reported honestly in `### Leftovers`.

**Result of the integration (WP108c).** No row of the `-O0` build died from a signal: of the 1 800 rows 1 729 exit 0, 49 exit 1 (`-OUTPUTTREE` without a parameter) and 22 exit 255 (`ERROR: Empty sequences found`; the harness counted every status above 128 as a "crash", these are `exit(-1)` refusals the port reproduces). The `-O2` probe (20 sets) exits -11 on all of them: the crash is a property of the optimised build only, so there is no crash row for the port to reproduce and it never crashes. The converter is `scripts/alignment/build_clustalw_upgma_tree_oracle.py` (`--check` compares the committed data with the archive); the tests are `UpgmaGroup_ReproducesTheO0BuildOfTheProgram_ByteForByte` (6 x 300) in `SequenceAligner_ClustalWTreeCommands_Tests`.
