# B14 WP10 hand-off: decoder for a user-supplied TMHMM 2.0 model file

**State: DOABLE with this hand-off; not implemented.** No code was written. Two inputs are missing here, and the owner can get both:
the TMHMM 2.0 package (model file and `decodeanhmm`) under its own licence, and a decision on whether to use it.

Bundling the trained parameters is a separate item and stays **BLOCKED** (see "Licence").

## Why it cannot be finished in this session

| Needed | Available here | Missing |
|--------|----------------|---------|
| Architecture | Sonnhammer et al. 1998, read in full | the exact ladder transitions (only drawn in Fig. 1C) |
| Decoding | Krogh 1997, 1-best algorithm, read in the text | what `decodeanhmm` does beyond the paper (pruning, ties, unknown residues) |
| Parameters | none; the 1998 paper prints none and points to a web page | the 216 trained values, i.e. `TMHMM2.0.model` |
| File format | not described in either paper or in the two user guides opened | the grammar of `TMHMM2.0.model` |
| Reference values | one published topology without probabilities | `decodeanhmm` output on a test set |

A parser written now would rest on a guessed format, and a decoder could only be compared with itself. Campaign rule 1 (sourced and
confirmed against a reference) cannot be met. The generic parts alone (Forward/Backward, 1-best over labelled states) could be checked on toy
models, but nothing could use them without the parser.

**Access history.** The permission system denied an earlier agent one command: `pip download` of tmhmm.py, pyTMHMM, topmodel, deeptmhmm and
phobius, with `curl` of their READMEs. This work package did not fetch those packages, their source or a model file by any route.
The README rule for work the environment refuses applies: the item stays DOABLE and needs this hand-off.

## Sources

Opened in this work package:

- **S1.** Sonnhammer ELL, von Heijne G, Krogh A (1998), ISMB-98. https://cdn.aaai.org/ISMB/1998/ISMB98-021.pdf
- **S2.** Krogh A (1997), "Two methods for improving performance of an HMM and their application for gene finding", ISMB-97, 179-186.
  https://cdn.aaai.org/ISMB/1997/ISMB97-026.pdf
- **S3.** TMHMM 2.0 guide, DTU. https://services.healthtech.dtu.dk/services/TMHMM-2.0/2-Guide.php (read through a page summary)
- **S4.** TMHMM 2.0 guide, VCRU copy. https://vcru.wisc.edu/simonlab/bioinformatics/programs/tmhmm/TMHMM2.0.html (read through a page summary)

Not opened: Krogh et al. 2001 (J Mol Biol 305:567-580; abstract in a search result only).

### Architecture (S1)

- Seven state types, each with one tied emission distribution: helix core, cytoplasmic cap, non-cytoplasmic cap, cytoplasmic loop, short
  non-cytoplasmic loop, long non-cytoplasmic loop, globular.
- Core: 25 states, 5 to 25 residues. The first three and last two states are always visited. 21 transition probabilities.
- Caps: 5 residues on each side, labelled as helix. A helix is therefore 15 to 35 residues long.
- Inward and outward helices are mirrored, with all parameters tied.
- Each loop module: a 2 × 10 ladder plus one self-looping globular state, 21 free transition probabilities.
- 7 × 19 + 20 + 3 × 21 = 216 free parameters.
- S1 describes the 1998 model. Whether the 2.0 file has the same structure must be read from the file.

### Decoding (S2, equation 5)

1. A hypothesis is a labelling of the prefix. Keep its probability γ_k(h) for every state k.
2. Extend: γ_l(h·y_l) = [Σ_k a_kl γ_k(h)] · b_l(x_{i+1}), where y_l is the label of state l.
3. In every state keep the hypothesis with the highest probability. Drop hypotheses that no state keeps.
4. At the end, sum each hypothesis over the states and return the highest.

S3 describes the TMHMM output as the most probable structure summed over all paths with the same helix locations and directions. The
per-residue posteriors (inside, outside, membrane) need Forward and Backward. S3 defines "Exp number of AAs in TMHs" (above 18: very likely a
membrane protein) and "Exp number, first 60 AAs" (above 10: possible N-terminal signal sequence).

## Oracle (owner runs this)

1. Get `tmhmm-2.0c` from DTU Health Tech under a licence that fits the use, and read its terms on publishing output.
2. Input `tm_test.fa`: at least 500 proteins (the *E. coli* and human sets of `membrane_topology_toppred_oracle.py`), COX2_BACSU, sequences of
   1 to 20 residues, a protein with 10 or more helices, and copies with X, B, Z, U and O.
3. Run the command of S4, once with the shipped options and once for posteriors. Take the posterior option from the package's own documentation.

```bash
cat tm_test.fa | decodeanhmm -f TMHMM2.0.options -modelfile TMHMM2.0.model > tm_labels.txt
tmhmm -short tm_test.fa > tm_short.txt    # check the option name in the package
```

4. Return `tm_test.fa`, both outputs, the posterior output, a description of the model file grammar in your own words, and the licence text.
   **Do not commit the model file or the package.**

Published check value (S3, S4): COX2_BACSU, 278 residues, 3 helices, `Topology=i7-29o44-66i87-109o`.

## Files to change

Line numbers at commit d351ad4c4.

| File | Change |
|------|--------|
| `src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/TmhmmModel.cs` (new) | parser and decoder |
| `.../Seqeron.Genomics.Analysis/ProteinMotifFinder.MembraneTopology.cs` 12-22 | reuse `MembraneSide`; no change to the TopPred code |
| `src/Seqeron/Mcp/Seqeron.Mcp.Analysis/Tools/AnalysisTools.cs` 2436-2484 | `predict_transmembrane_helices`: `method = "tmhmm"`, optional `modelPath` |
| `src/Seqeron/Mcp/Seqeron.Mcp.Analysis/Models/Results.cs` 785-795 | optional posterior fields |
| `docs/algorithms/ProteinMotif/Transmembrane_Helix_Prediction.md` 47-53, 161-163 | comparison table, "Not implemented" |
| `tests/TestSpecs/PROTMOTIF-TM-001.md`, `docs/Evidence/PROTMOTIF-TM-001-Evidence.md`, the tool's page in `docs/mcp/tools/` | new requirement rows, sources, parameters |

`scan_prosite_database` (`AnalysisTools.cs` 2319-2341) is the pattern for a tool that reads a licensed file from the server's disk.

## Planned API (additive)

```csharp
public sealed class TmhmmModel
{
    public static TmhmmModel Parse(TextReader reader);          // FormatException on a malformed file
    public TmhmmPrediction Predict(string proteinSequence);
}

public sealed record TmhmmPrediction(
    IReadOnlyList<(int Start, int End)> Helices,                // 0-based inclusive
    ProteinMotifFinder.MembraneSide NTerminus,
    string Topology,                                            // "i7-29o44-66i87-109o", 1-based as TMHMM
    IReadOnlyList<(double Inside, double Membrane, double Outside)> Posteriors,
    double ExpectedMembraneResidues,
    double ExpectedMembraneResiduesFirst60);
```

- Work in log space with `StatisticsHelper.LogAddExp` (`Seqeron.Genomics.Infrastructure/StatisticsHelper.cs` 1386), or scale each column.
- Upper-case with `SequenceCase.ToUpperAscii`.
- Take the treatment of non-standard residues from the oracle output, not from an assumption.

## Tests that must pass

1. Labels equal `decodeanhmm` for every oracle sequence. Any difference needs a cause (a tie or float32 rounding), shown on that sequence.
2. Posteriors and expected residue counts equal the printed values to the printed precision.
3. COX2_BACSU gives the published topology.
4. Toy labelled model: posteriors equal enumeration of all paths; 1-best is never less probable than the Viterbi labelling (S2).
5. Invariants: posteriors sum to 1 per residue; sides alternate between helices; helix lengths stay in the range the model allows.
6. Malformed files throw `FormatException`; empty and null sequences follow the contract of `PredictMembraneTopology`.

Tests 1 to 3 need the licensed model, which is not in the repository. Read its path from an environment variable. When it is unset, the test must say
that it was not run and must not count as a pass; the owner's run is recorded in the B14 report. Tests 4 to 6 use a model written for the test.

## How to verify the returned result

Build the solution with 0 errors, run the `PROTMOTIF-TM-001` tests and the Analysis MCP tests, and check with `git diff --stat` that no model file
was added. Then add the finding to B14.md and tick WP10.

## Licence

- **TMHMM 2.0:** the licence text was not seen. The DTU service page lists downloads without terms. Search summaries say that the Anaconda recipe
  "cannot distribute tmhmm directly" and that the University of Minnesota limits use to academic researchers. One Pasteur/Mobyle packaging record
  calls it LGPLv2, which conflicts with this. Until the owner has the text, the parameters must not be bundled.
- **Phobius:** search summary of its download page: private study, education or nonprofit research only, and the model is licensed separately. The
  page itself returned HTTP 503.

## DeepSig (signal peptides): licence check only

- `LICENSE` in https://github.com/BolognaBiocomp/deepsig is **GPL-3.0**: copyleft, not permissive. This repository is MIT.
- The README tells users to clone the repository and point `DEEPSIG_ROOT` at it, and the root has a `models/` directory. The weights therefore appear to be
  in the repository. Its contents were not listed, and no separate terms for the weights were found.
- **Bundling** the weights or porting the code would put GPL-3.0 material in an MIT repository. That is an owner decision.
- **Implementing it** would need the layer and CRF definitions, a converter from Keras 2.4.3 / TensorFlow 2.2.0 weights, inference code in C#, and an oracle run of
  `deepsig -k euk|gramp|gramn` on the B14 signal-peptide set. A loader for user-supplied converted weights avoids bundling them, but
  code derived from the GPL source raises the same question.
