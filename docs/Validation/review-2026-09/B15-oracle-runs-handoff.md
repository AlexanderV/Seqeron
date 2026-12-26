# B15 hand-off: three oracle runs the batch could not do itself

Status: **OPEN, still DOABLE** (README rule: a halted item is not reclassified). The B15 session stopped at each item
because the auto-mode safety classifier refused the one step named below (building or running a downloaded program
locally). Nothing here is BLOCKED by missing information. Whoever can run the step (the owner, or a session with that
permission) closes the item; the sweep and the final B15 report wait for H1-H3.

Common verification (after each item):
```
export DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1
dotnet build Seqeron.sln -c Debug 2>&1 | grep -E " error |Error\(s\)" | sort -u | tail
dotnet test tests/Seqeron/Seqeron.Genomics.Tests -c Debug --no-build --filter "FullyQualifiedName!~.Fuzzing.&FullyQualifiedName!~.Properties.&FullyQualifiedName!~.Metamorphic.&FullyQualifiedName~<class>"
dotnet test tests/Seqeron/Seqeron.Mcp.Annotation.Tests -c Debug --no-build
```

## STATUS (updated after the owner authorised building public oracle sources, B15 F117 / F118)
- H3 DONE: original `cpg_lh` built with gcc, 0 mismatches (F117).
- H1 DONE except the residual in F118: engine implemented and locked to the Porter5 BRNN library; the Atchley scale, X/U/B/Z handling and the first p53 region need the original `disbinD/N/X`: owner Docker package `tools/review/docker/B15/espritz/`.
- H2 NOT done: the black-box `import AIMER` was refused by the classifier; owner Docker package `tools/review/docker/B15/aimer/` (B15 F119).

## H1 (R2-A2): ESpritz-D / -N / -X forward pass (members 3-5 of the MobiDB-lite consensus)

Today: `DisorderPredictor.MobiDbLiteConsensus.cs` (`MobiDbLitePredictor.EspritzD/N/X`, thresholds 0.5072 / 0.3089 / 0.1434)
takes the three ESpritz score tracks from the caller. Goal: compute them in the library.

What is already established (B15.md F66): the model files `bin/ESpritz/models/**/trained-0.model` and
`model_definition/*` in the MobiDB-lite repository are text files of Pollastri's BRNN 3.01 library (public source in
Porter5, `scripts/Predict_BRNN/{BRNN,NN,NNt,Layer,MModel}.{h,cxx}`, `Sequence.h`, CC BY-NC-SA). Layout: `MModel` header
(`NU NY NH context / NF NB NH2 CoF CoB Cseg Cwin Step shortcut Moore cycles / thresholds`), then per stage two `BRNN`
blocks (`NetOut` softmax; `NetF`/`NetB` tanh recurrent nets), 2 stages (`cycles = 2`, stage-2 input 32 = NY*(2*Cseg+2)).
Observed layer sizes (`2 14 1 168`) match the constructor formulas. ESpritz-D = mean of 10 models, -N and -X = mean of 5.

Unknowns that need a reference run (not written in any text file): (1) residue order of the 20-class categorical input
(`ACDEFGHIKLMNPQRSTVWY` suggested by the row order of `atchley`); (2) whether the Atchley factors are scaled;
(3) handling of X/U/B/Z (zero vector?); (4) which output (class 0 or 1) is printed as the score.

Steps (permission needed: compile and run locally a small C++ driver built from the public Porter5 source):
1. `git clone` Porter5 (public), build a throw-away driver that loads one `trained-0.model` through `MModel` and prints the
   per-residue output for 5-6 test sequences (poly-A, alpha-synuclein, a random 200-mer, one with X). Keep the driver and
   its source under `tools/review/oracles/B15/` (not the model files' licence text).
2. Write `DisorderPredictor.Espritz.cs`: loader (about 150 lines) plus forward pass, mean over the model list, binary
   threshold from the consensus table; public API `PredictEspritz(string protein, EspritzFlavor f, ReadOnlySpan<string> modelFiles)`
   with model files caller-supplied (the ESpritz files are not redistributed here).
3. Tests: lock the per-residue scores to the driver's output at 1e-6 (store the expected TSV under `TestData/Disorder/`);
   `MobiDbLiteConsensus` test that uses the library scores instead of caller scores; MCP `predict_mobidb_lite_consensus`
   gets an optional `espritzModels` input; docs `Disordered_Region_Detection.md`, `DISORDER-REGION-001-Evidence.md:261`,
   TestSpec, B15.md "Leftovers".

## H2 (R2-A1): four AIMER pieces (B15.md F64)

Constraint that produced the stop: the reference `get_bin.so`, `bin_extension.so`, `get_amr.so` ship only compiled; the
campaign forbids inspecting them (`strings`, disassembly). The classifier refused a row that suggested `strings`. So:
(a) `get_amr` logistic coefficients (5), (b) window sliding and read-to-bin rule of `get_bin`, (c) EM start and tolerance,
(d) boundary-bin rule of `bin_extension`. They are caller parameters today (`AimerLogisticModel`, `AimerExtensionOptions`).

Closable by any of: (1) the authors publish the Python (`ZhaoLab-TMU/AIMER`, issue or e-mail to the corresponding
author of Luo et al. 2024, PMC10809074), (2) the owner explicitly authorises inspecting the compiled modules, or (3) a
fit of the logistic coefficients is accepted by the owner as "derived", from the 33 rounded probabilities of Table 2 /
S2 (B15 decided against this: it would be an invented fit). Oracle for (b)/(d): `examples/` of the AIMER repository
(`bin.bed` 239 bins -> `extended.bed`; the library reproduces 6 of 9 regions, see F64 (b)).

## H3 (R2-A8.3): original-binary cross-check of UCSC `cpg_lh` (F90)

`FindCpGIslandsUcsc` is a statement-by-statement port of kent `src/utils/cpgIslandExt/cpg_lh.c` (+ `readseq.c`),
cross-checked against a line-by-line Python transcription (200 sequences, 182 islands, 0 mismatches). Never run
against the real program because the classifier refused `gcc` on the downloaded C source.

Steps: fetch `cpg_lh.c`, `readseq.c` and headers from `ucscGenomeBrowser/kent` (raw.githubusercontent.com),
`gcc -O2 -o cpg_lh cpg_lh.c readseq.c ... -lm` (commands in `docs/Evidence/EPIGEN-CPG-001-Evidence.md`), run on the
200-sequence corpus `tests/Seqeron/Seqeron.Genomics.Tests/TestData/CpGIslands/sequences.tsv` (convert to FASTA; expected islands are in `ucsc_cpg_lh.tsv`), compare BED start/end
and the O/E / GC columns with `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/EpigeneticsAnalyzer_CpGIslandVariants_Tests.cs`.
If they agree, replace the "Python transcription" oracle wording in the Evidence, TestSpec section 4.5, F90 and
`CpG_Site_Detection.md` section 5.4 with the binary's output files; if not, fix `FindCpGIslandsUcsc` to the binary.
