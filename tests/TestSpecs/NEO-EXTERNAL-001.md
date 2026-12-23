# Test Specification: NEO-EXTERNAL-001

**Test Unit ID:** NEO-EXTERNAL-001
**Area:** Oncology
**Algorithm:** Adapter for the caller-installed NetMHCpan-4.1 / NetMHCIIpan-4.0 executables (vendor-format input writer, command builder, output parser with version read from the output, caller licence attestation, local-process runner, no web-service path) and the funnel (permissive open-model pre-filter, calibration on percentile rank per allele, union of models)
**Status:** ☐ In Progress (phase U3: Evidence + oracle data + this spec; no production code, no tests yet)
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

All results of this unit are **research-grade, alpha, not for clinical or diagnostic use**; every XML summary of the new public members carries this sentence. The unit embeds no vendor model and sends nothing over a network.

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

Full text, verbatim points and the list of unreachable sources: `docs/Evidence/NEO-EXTERNAL-001-Evidence.md` (S1-S9).

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| S1 | NetMHCpan-4.1 service page (instructions, output format, example) | 2 | https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/ | 2026-12-23 |
| S2 | NetMHCIIpan-4.0 service page (instructions, output format, example, peptide examples) | 2 | https://services.healthtech.dtu.dk/services/NetMHCIIpan-4.0/ | 2026-12-23 |
| S3 | NetMHCpan-4.1b standalone package test directory (real outputs + `comm` command lines), sha256 33f802f3...a6cfb7 | 2 | https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/test.tar.gz | 2026-12-23 |
| S4 | Vendor allele-name tables (`data/allelenames`, `data/version`; IIpan `data/allele.list`) | 2 | https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/data.tar.gz ; .../NetMHCIIpan-4.0/data.tar.gz | 2026-12-23 |
| S5 | Reynisson et al. 2020, NAR 48:W449 | 1 | https://doi.org/10.1093/nar/gkaa379 (PMC7319546) | 2026-12-23 |
| S6 | DTU academic licence agreements (read-only) | 2 | https://services.healthtech.dtu.dk/cgi-bin/sw_request?software=netMHCpan&version=4.1&packageversion=4.1b&platform=Linux | 2026-12-23 |
| S7 | Jurtz et al. 2017, J Immunol 199:3360 (NetMHCpan-4.0) | 1 | https://doi.org/10.4049/jimmunol.1700893 (PMC5679736) | 2026-12-23 |
| S8 | `mhctools` 4.38.1 parsers/wrappers (Apache-2.0) | 3 | https://pypi.org/project/mhctools/4.38.1/ | 2026-12-23 |
| S9 | `pvactools` 7.1.7 (BSD-3-Clause-Clear): consumes IEDB TSV, not the vendor text | 3 | https://pypi.org/project/pvactools/7.1.7/ | 2026-12-23 |

### 1.2 Key Evidence Points

1. The vendor output is a plain-text table delimited by dashed lines; the header names the columns; class I: `Pos HLA|MHC Peptide Core Of Gp Gl Ip Il Icore Identity Score_EL %Rank_EL|Rnk_EL [Score_BA %Rank_BA Aff(nM)] [Exp] BindLevel`; class II: `Pos MHC Peptide Of Core Core_Rel Identity Score_EL %Rank_EL Exp_Bind [Score_BA Affinity(nM) %Rank_BA] BindLevel` — S1 pt 5, 7; S2 pt 6-7; S3 pt 5-6.
2. The banner `# NetMHCpan version 4.1b` / `# NetMHCIIpan version 4.0` is the only version marker — S3 pt 4, 12; S4.
3. `Pos` is 1-based in every vendor output (documentation says 0) — S1 pt 9; S2 pt 8; S3 pt 11.
4. %Rank is the percentile of the score among random natural peptides of the same allele; lower is better; SB/WB use strict `<`: class I 0.5 / 2, class II 2 / 10 — S5 pt 1-2; S7 pt 1.
5. Input: PEPTIDE = one peptide per line (no empty lines); FASTA = `>id` + sequence; alphabet `ACDEFGHIKLMNPQRSTVWYX`; class I >= 8 aa, class II >= 9 aa — S1 pt 1; S2 pt 1-2; S3 pt 3.
6. Command lines: `netMHCpan -p test.pep -BA -a HLA-A01:01,HLA-A02:01`, `netMHCpan test.fsa`; flags `-a -f -p -l -BA -rth -rlt -t -tdir -inptype`; alleles are written **without** `*` on input and printed **with** it — S3 pt 1-2; S4 pt 1.
7. The vendor licence is academic, internal research only, no commercialisation, no publication of benchmark results without consent — S6.
8. The percentile rank, not the IC50, is the quantity comparable across models and alleles (IC50 scales differ between models) — S5 pt 1, S7 pt 1.

### 1.3 Documented Corner Cases

`Pos` 1-based; `Rnk_EL` vs `%Rank_EL`; optional `Exp`/`Exp_Bind`/BA columns; `BindLevel` as `<= SB` (2 tokens, class I) or `<=SB` (1 token, class II) or empty; `-99.900` rank for a user-defined MHC; `Core` with `-` (insertion) and deletions (`Gp/Gl`), `Icore` shorter than `Peptide`; `Identity` rewritten/truncated (`143B_BOVIN_P293`) or `PEPLIST`; several blocks with `X : Distance to training data` lines in between; footers; a 4.0 output file inside a 4.1b test directory — Evidence "Documented Corner Cases".

### 1.4 Known Failure Modes / Pitfalls

1. Fixed column indices break when `Exp` is present (mhctools `parse_netmhcpan41_stdout`) — S8 pt 1; the parser here is header-driven.
2. Trusting `Pos` as 0-based mis-locates every peptide by one residue — S1 pt 9.
3. Keying on `Identity` loses the mapping (rewritten/truncated) — S3 pt 7.
4. Comparing IC50 across models or alleles instead of percentile rank — S5 pt 1.
5. A web-service path would send tumour-derived peptides off the machine — ROADMAP NEO-EXTERNAL-001 (3), S9 pt 3.
6. Vendor tool silently converts non-alphabet symbols to `X` — S1 pt 1 (the writer rejects them: ASSUMPTION W2).

---

## 2. Canonical Methods Under Test

New file: `src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/ExternalMhcPredictors.cs`, namespace `Seqeron.Genomics.Oncology`. Two new `public static class`es and their records; additive, no existing file edited. Exceptions: `FormatException` = malformed vendor text; `ArgumentException`/`ArgumentOutOfRangeException`/`ArgumentNullException` = bad arguments; the three exception types below for run-time conditions.

```csharp
public enum ExternalMhcTool { NetMhcPan41, NetMhcIIPan40 }      // class I / class II (OncologyAnalyzer.MhcClass ClassI / ClassII)
public enum ExternalBindLevel { None, Weak, Strong }
public enum ExternalInputKind { Peptides, Fasta }

public sealed record ExternalToolAttestation(ExternalMhcTool Tool, bool LicenceCoversIntendedUse, string IntendedUse, string AttestedBy);
public sealed class ExternalToolLicenceException : InvalidOperationException { ... }   // attestation missing / false / empty text
public sealed class ExternalToolException : InvalidOperationException { ... }          // non-zero exit, vendor error text
public sealed class ExternalToolVersionException : InvalidOperationException { ... }   // version not accepted

public sealed record ExternalMhcVersion(string Program, string Version);               // ("NetMHCpan","4.1b"), ("NetMHCIIpan","4.0")
public sealed record ExternalMhcPrediction(
    int Pos, int StartIndex, string Allele, string Peptide, string Core, int? CoreOffset,
    int? DeletionPos, int? DeletionLength, int? InsertionPos, int? InsertionLength, string? Icore,
    double? CoreReliability, string Identity, double ScoreEl, double? RankEl,
    double? ScoreBa, double? RankBa, double? AffinityNm, double? ExpectedValue, ExternalBindLevel BindLevel);
public sealed record ExternalMhcBlockSummary(string Protein, string Allele, int StrongBinders, int WeakBinders, int PeptideCount);
public sealed record ExternalMhcOutput(ExternalMhcVersion? Version, IReadOnlyList<ExternalMhcPrediction> Predictions, IReadOnlyList<ExternalMhcBlockSummary> Blocks);
public sealed record ExternalProtein(string Id, string Sequence);
public sealed record ExternalCommand(string Executable, IReadOnlyList<string> Arguments);
public sealed record ExternalCommandOptions(ExternalMhcTool Tool, string ExecutablePath, string InputFilePath, ExternalInputKind InputKind,
    IReadOnlyList<string> Alleles, IReadOnlyList<int>? PeptideLengths = null, bool IncludeBindingAffinity = false,
    double? StrongRankThreshold = null, double? WeakRankThreshold = null, double? OutputRankThreshold = null,
    string? TempDirectory = null, IReadOnlyList<string>? ExtraArguments = null);
public sealed record ExternalProcessResult(int ExitCode, string StandardOutput, string StandardError);
public interface IExternalProcessRunner { ExternalProcessResult Run(ExternalCommand command, string? workingDirectory, TimeSpan timeout); }
public sealed class LocalProcessRunner : IExternalProcessRunner { ... }                // Process.Start, ArgumentList, UseShellExecute=false
public sealed record ExternalMhcRunRequest(ExternalMhcTool Tool, string ExecutablePath, IReadOnlyList<string> Peptides, IReadOnlyList<string> Alleles,
    bool IncludeBindingAffinity = false, int? ClassIIPeptideLength = null, bool AllowOtherVersion = false,
    int MaxPeptidesPerFile = 10_000, int MaxAllelesPerCommand = 20, string? WorkingDirectory = null, TimeSpan? Timeout = null);
public sealed record ExternalMhcRunResult(ExternalMhcOutput Output, ExternalToolAttestation Attestation, int CommandCount);

public static class ExternalMhcPredictors
{
    public static ExternalMhcOutput ParseOutput(ExternalMhcTool tool, string stdout);
    public static ExternalMhcVersion? ReadVersion(string stdout);
    public static void RequireAcceptedVersion(ExternalMhcTool tool, ExternalMhcVersion? version, bool allowOtherVersion);
    public static string WritePeptideFile(ExternalMhcTool tool, IReadOnlyList<string> peptides);
    public static string WriteFastaFile(ExternalMhcTool tool, IReadOnlyList<ExternalProtein> proteins);
    public static string ToVendorAlleleName(ExternalMhcTool tool, string allele);
    public static string AlleleKey(string allele);
    public static ExternalCommand BuildCommand(ExternalCommandOptions options);
    public static void RequireAttestation(ExternalToolAttestation? attestation, ExternalMhcTool tool);
    public static ExternalMhcRunResult Run(ExternalToolAttestation attestation, ExternalMhcRunRequest request, IExternalProcessRunner runner);
}

public sealed record FunnelObservation(string Peptide, string Allele, IReadOnlyList<double> OpenRanks, double VendorRankEl);
public sealed record FunnelAlleleRecall(int Positives, int PositivesForwarded);
public sealed record FunnelCalibration(double VendorBinderRank, double RecallTarget, IReadOnlyList<double> Thresholds,
    int ObservationCount, int PositiveCount, IReadOnlyList<double> RecallPerModel, double RecallUnion, int ForwardedCount,
    IReadOnlyDictionary<string, FunnelAlleleRecall> PerAllele);
public sealed record FunnelCandidate(string Peptide, string Allele);
public sealed record FunnelOptions(bool ScoreAll = false, bool UnionBaRank = false);
public sealed record FunnelItem(FunnelCandidate Candidate, IReadOnlyList<double> OpenRanks, bool PassedPreFilter, bool VendorScored,
    double? VendorRankEl, double? VendorRankBa, bool IsVendorBinder);
public sealed record FunnelResult(IReadOnlyList<FunnelItem> Items, int ForwardedCount, int VendorScoredCount, int BinderCount, int MissedByPreFilter);

public static class ExternalMhcFunnel
{
    public static double DefaultVendorBinderRank(OncologyAnalyzer.MhcClass mhcClass);                       // 2.0 / 10.0
    public static FunnelCalibration Calibrate(IReadOnlyList<FunnelObservation> observations, double vendorBinderRank, double recallTarget);
    public static bool PassesPreFilter(FunnelCalibration calibration, IReadOnlyList<double> openRanks);
    public static FunnelResult RunFunnel(IReadOnlyList<FunnelCandidate> candidates,
        Func<FunnelCandidate, IReadOnlyList<double>> openRanks, FunnelCalibration calibration,
        Func<IReadOnlyList<FunnelCandidate>, IReadOnlyList<ExternalMhcPrediction>> vendorScorer, FunnelOptions? options = null);
}
```

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `ParseOutput(tool, stdout)` | ExternalMhcPredictors | Canonical | header-driven reader; `Pos` as printed + `StartIndex = Pos-1`; optional columns; `Rnk_EL` alias; `-99.9` -> null; footer check; vendor-error detection (S8 pt 4) |
| `ReadVersion(stdout)` | ExternalMhcPredictors | Canonical | regex `^#\s*(NetMHC(?:II)?pan)\s+version\s+(\S+)` first match, else null |
| `RequireAcceptedVersion` | ExternalMhcPredictors | Canonical | `4.1*` for class I, `4.0*` for class II unless opted in (ASSUMPTION P2) |
| `WritePeptideFile` / `WriteFastaFile` | ExternalMhcPredictors | Canonical | vendor input formats (S1, S2, S3) |
| `ToVendorAlleleName` / `AlleleKey` | ExternalMhcPredictors | Canonical | S4 rule; F5 key |
| `BuildCommand` | ExternalMhcPredictors | Canonical | tokens as in S3 `comm` and the option table; class II 4.0 flags (ASSUMPTION W1) |
| `RequireAttestation` / `Run` | ExternalMhcPredictors | Canonical | licence attestation, batching, runner, parse, version check; no network |
| `LocalProcessRunner.Run` | LocalProcessRunner | Delegate | smoke only: runs a trivial local program that exists on every CI image (the .NET host itself via `Environment.ProcessPath` with `--version`-free argument) — optional, else COULD |
| `DefaultVendorBinderRank` | ExternalMhcFunnel | Canonical | 2.0 / 10.0 (S5 pt 2) |
| `Calibrate` | ExternalMhcFunnel | Canonical | order-statistic rule (Evidence "Funnel hand computations", ASSUMPTION F1-F3) |
| `PassesPreFilter` | ExternalMhcFunnel | Canonical | `any(r_m <= t_m or NaN)` |
| `RunFunnel` | ExternalMhcFunnel | Canonical | pre-filter -> one batched vendor call on the forwarded set -> binder rule `rank < c` (ASSUMPTION F2, F4) |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-01 | `StartIndex = Pos - 1`, and for the two published sources `source[StartIndex, StartIndex+len(Peptide)) == Peptide` for every row | Yes | S1 pt 9, S2 pt 8, oracle `file_facts` (946/946) |
| INV-02 | Parsing is header-driven: permuting nothing but adding/removing optional columns (`Exp`, BA, `Exp_Bind`) never changes the values of the others | Yes | fixtures `I-pep-EL` vs `I-pep-ELBA`; S8 pt 1 |
| INV-03 | `BindLevel` printed equals `Strong` iff `RankEl < strongThreshold`, `Weak` iff `strong <= RankEl < weak` on every vendor row with thresholds 0.5/2 (class I) | Yes | S3 pt 11 (946/946), S5 pt 2 |
| INV-04 | The footer counts equal the data rows (SB, WB, peptides) of each block | Yes | S3 pt 11 (946; 10 x 3) — enforcement is ASSUMPTION P1 |
| INV-05 | `ToVendorAlleleName` output contains no `*` (class I) and equals a name of the vendor list; `AlleleKey(a) = AlleleKey(b)` for both spellings of one allele and for no two different alleles of the vendor lists | Yes | S4; oracle `allele_names_*` (0 collisions) |
| INV-06 | The writer's output, parsed by splitting lines, returns the input peptides in order, one per line, no empty line | Yes | S2 pt 2 |
| INV-07 | `Run` calls the runner 0 times unless the attestation is valid; the runner receives only local argument tokens (no URL) | Yes | S6, ROADMAP (3) |
| INV-08 | Calibration: for every model m, recall of the calibration positives with `r_m <= t_m` is `>= recallTarget`; `RecallUnion >=` every `RecallPerModel[m]`; raising `recallTarget` never lowers any `t_m` | Yes | order-statistic definition; Evidence cases A, B |
| INV-09 | `PassesPreFilter` is monotone: lowering any open rank of a passing candidate keeps it passing; NaN always passes | Yes | definition; ASSUMPTION F3 |
| INV-10 | Funnel decisions depend on ranks only: the API has no IC50 member; swapping the open scorer for another with identical ranks gives identical results | Yes | S5 pt 1 (design) |
| INV-11 | `RunFunnel`: `VendorScoredCount = ForwardedCount` (or all candidates with `ScoreAll`); the vendor scorer sees exactly the forwarded set, once; `BinderCount` counts `rank < c` among vendor-scored | Yes | design; hand computation |
| INV-12 | `Calibrate` and `RunFunnel` are deterministic (no clock, no random, no I/O) | Yes | — |

---

## 4. Test Cases

Data: `TestData/NetMhcPan/neo_external_parse_oracle.jsonl.gz` and `neo_external_funnel_oracle.jsonl.gz` (the test csproj needs `<EmbeddedResource Include="TestData\NetMhcPan\*.jsonl.gz" />`, added in U4), loaded with `OracleData.ReadRows("neo_external_parse_oracle.jsonl")`. A `fixture` row: `id`, `text` (feed to `ParseOutput`), `rows` (printed strings per header name; the test converts: `Pos`, `Score_EL`, `%Rank_EL|Rnk_EL`, ...), `footers`. Expected values are the **printed strings of the vendor** (oracle independent of C#; cross-checked with mhctools 4.38.1).

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Version banner | `ReadVersion` on `I-pep-EL`, `I-web-example`, `II-web-example`, and on text without banner | (`NetMHCpan`,`4.1b`); (`NetMHCpan`,`4.1`); (`NetMHCIIpan`,`4.0`); `null` | S3 pt 4; S1 pt 7; S2 pt 6; S4 `data/version` |
| M2 | Class I EL rows (vendor test.pep.out) | `ParseOutput(NetMhcPan41, I-pep-EL)` | 10 predictions; row 1: `Pos 1, StartIndex 0, Allele HLA-A*02:01, Peptide=Core=Icore AAAWYLWEV, CoreOffset 0, Gp/Gl/Ip/Il 0/0/0/0` (deletion/insertion lengths 0 stay 0, not null), `Identity PEPLIST, ScoreEl 0.4403830, RankEl 0.472, ExpectedValue 0.74258, BindLevel Strong`, BA fields null; row 2 `AAGLQDCTM 0.0001440 36.583 level None`; footer block (`PEPLIST`,`HLA-A*02:01`, SB 1, WB 0, n 10) | S3 pt 5, 9 |
| M3 | Class I EL+BA | `I-pep-ELBA` | row 1: `ScoreBa 0.804144, RankBa 0.095, AffinityNm 8.32`; row 2: `0.038592, 50.111, 32932.71`; EL fields equal M2 | S3 pt 6 |
| M4 | FASTA rows, deletions, rewritten Identity | `I-fsa-EL-12rows` | 12 rows, no `Exp` (null), no BA; row 1 `TMDKSELVQKA` Core `TMDELVQKA` `Gp 3 Gl 2` Icore `TMDKSELVQKA`, `Identity 143B_BOVIN_P293`, `ScoreEl 0.0408360`, `RankEl 3.291`; row 11 `AKLAEQAERYD` Core `ALAEQAERY` `Gp 1 Gl 1` Icore `AKLAEQAERY` (Icore shorter than Peptide), `RankEl 49.750`; no footer -> `Blocks` empty (tolerated) | S3 pt 7, 8, 9 |
| M5 | BindLevel levels | `I-fsa-EL-bindlevels`; `I-web-example` | `QLLDKYLIPNA` 0.785 Weak; `IMQLLRDNLTL` 1.393 Weak; `QLLRDNLTL` Pos 220 0.285 **Strong** (class I two-token `<= SB`/`<= WB`); web example: `HQAAMQMLK` Strong, `GHQAAMQMLK` 1.084 Weak, `VGGHQAAMQMLK` (4.089) None | S3 pt 11; S1 pt 7 |
| M6 | Rank column alias `Rnk_EL` | `I-web-example` | `RankEl` of row 1 = 0.259, row 10 `TVGGHQAAM` 14.043; 10 rows; insertion row `QAAMQMLK` Core `QAA-MQMLK` `Ip 3 Il 1` Icore `QAAMQMLK` `RankEl 8.777`; allele `HLA-A*03:01`; `Identity Gag_180_209` | S1 pt 5, 7 |
| M7 | Class II rows | `ParseOutput(NetMhcIIPan40, II-web-example)` | 12 rows; row 1 `Pos 40, DRB1_0101, QGQWRGAAGTAAQAA, CoreOffset 3, Core WRGAAGTAA, CoreReliability 1.000, Identity P9WNK5, ScoreEl 0.826571, RankEl 0.45, ExpectedValue null` (`NA`), `BindLevel Strong` (one-token `<=SB`); rows 4-9 Weak (2.17 .. 9.80); rows 10-12 None (10.82, 10.87, 11.70); Gp/Ip/Icore null; row 5 `CoreReliability 0.907`; version (`NetMHCIIpan`,`4.0`) | S2 pt 6, 7 |
| M8 | Pos is 1-based (published sequences) | class I web example against `TPQDLNTMLNTVGGHQAAMQMLKETINEEA` (all 10 rows), class II web example against the 100-aa P9WNK5 sequence of S2 (all 12 rows); both sequences are in oracle row `source_sequences`; oracle `file_facts` row | `seq[StartIndex, +len) == Peptide` for 10/10 and 12/12; `file_facts`: `pos_one_based_matches == rows == 946` (asserts the recorded fact; the 946-row file itself is not committed) | S1 pt 9; S2 pt 8; S3 pt 11 |
| M9 | Rank unavailable | `I-pep-userMHC` | allele `USER_DEF`, 10 rows, `RankEl == null` (printed `-99.900`), `ScoreEl 0.0008220` for row 1, BindLevel None, footer (`PEPLIST`,`USER_DEF`, 0, 0, 10) | S3 pt 10 |
| M10 | Footers | `I-pep-EL`, `I-pep-ELBA`, `I-pep-userMHC` | `Blocks` count 1; (SB, WB, n) = (1,0,10), (1,0,10), (0,0,10) | S3 pt 9 |
| M11 | Malformed input | empty string; text with no header; a data row with fewer tokens than the header; `null` | empty/no-header -> `FormatException`; empty `Predictions` only when the text has a header and no rows; `null` -> `ArgumentNullException` | input contract (S8 `ValueError` on missing header) |
| M12 | Peptide writer | `WritePeptideFile` of the 10 vendor example peptides (`ILYQVPFSV` ... `ILSSLGLPV`) for class I; class II with 15-mers | text equals the vendor example (one peptide per line, `\n`, final newline; oracle `writer.peptide_file_text`); round trip by splitting lines (INV-06) | S1/S3 pt 3 (`peptide.example.php`); S2 pt 2 |
| M13 | Writer validation | lower-case, empty, `*`, digits, whitespace inside, `null` element; class I length 7 and 15; class II length 8; empty list | each -> `ArgumentException` (empty list `ArgumentException`, `null` list `ArgumentNullException`); class I 8-14 and class II >= 9 accepted; `X` accepted | S1 pt 1 (alphabet, min 8); S2 pt 1 (min 9); S5 pt 3 (8-14); ASSUMPTION W2 |
| M14 | FASTA writer | `WriteFastaFile` `[("Gag_180_209","TPQDLNTMLNTVGGHQAAMQMLKETINEEA")]` | `">Gag_180_209\nTPQDLNTMLNTVGGHQAAMQMLKETINEEA\n"` (oracle `writer.fasta_example.text`); ids with space/`>`/empty, duplicate ids, sequence shorter than 8 (class I) / 9 (class II) -> `ArgumentException` | S1 pt 1, 7; S3 pt 7; ASSUMPTION W2 |
| M15 | Command builder, class I, vendor lines | options reproducing S3 `comm`: peptide input `test.pep`; `-BA`; alleles `HLA-A01:01`,`HLA-A02:01` given as `HLA-A*01:01`,`HLA-A*02:01`; FASTA `test.fsa` | arguments `["-p","test.pep"]`; `["-p","test.pep","-BA"]`; `["-p","test.pep","-BA","-a","HLA-A01:01,HLA-A02:01"]`; FASTA `["test.fsa"]`; with lengths `["test.fsa","-l","8,9,10,11"]`; executable and tokens unchanged (no shell quoting, no `*`) | S3 pt 1, 2; S4 pt 1 |
| M16 | Command builder, thresholds and class II | `StrongRankThreshold 0.5`, `WeakRankThreshold 2`, `OutputRankThreshold 5` -> `-rth 0.5 -rlt 2 -t 5` (invariant culture, no exponent); class II: `["-f","x.pep","-inptype","1","-a","DRB1_0101","-length","15","-BA"]` and `-tdir` when given; class II with `StrongRankThreshold` -> `ArgumentException` (flag not sourced) | S3 pt 2 (`-rth -rlt -t`); S8 pt 5 (class II flags) — ASSUMPTION W1 |
| M17 | Command builder validation | empty/`null` alleles; > 1 length for class II; a class I length outside 8-14; executable path starting with `http://`, `https://`, `ftp://` or containing `://`; empty input path | `ArgumentException`/`ArgumentNullException`; URL-like executable -> `ArgumentException` (no web path) | S5 pt 3; S8 pt 5; ROADMAP (3) |
| M18 | Allele names, class I | `ToVendorAlleleName(NetMhcPan41, x)` for `HLA-A*02:01`, `HLA-A02:01`, `HLA-A0201`, `A*02:01`, `HLA-B*07:02`, `HLA-C*07:02`, `HLA-E*01:01`; the 13 vendor `sample` pairs of oracle `allele_names_I` | `HLA-A02:01`, `HLA-A02:01`, `HLA-A0201`, `HLA-A02:01`, `HLA-B07:02`, `HLA-C07:02`, `HLA-E01:01`; for every sample pair `ToVendorAlleleName(print name) == input name` (input name has no `*`) | S4 pt 1 |
| M19 | Allele names, class II | `ToVendorAlleleName(NetMhcIIPan40, x)` for `DRB1*01:01`, `HLA-DRB1*01:01`, `DRB1_0101`, `DRB3*01:01`, `HLA-DPA1*01:03-DPB1*02:01`, `HLA-DQA1*05:01-DQB1*02:01`, `H-2-IAb`; the 7 vendor `sample` names | `DRB1_0101`, `DRB1_0101`, `DRB1_0101`, `DRB3_0101`, `HLA-DPA10103-DPB10201`, `HLA-DQA10501-DQB10201`, `H-2-IAb`; each vendor sample name maps to itself | S4 pt 2 |
| M20 | AlleleKey | `AlleleKey` of `HLA-A*02:01`, `HLA-A02:01`, `HLA-A0201`, `hla-a*02:01` -> same; `DRB1_0101`, `DRB1*01:01`, `HLA-DRB1*01:01` -> same; `HLA-A*02:01` vs `HLA-A*02:02`, `DRB1_0101` vs `DRB1_0102`, `HLA-A*01:01` vs `HLA-B*01:01` -> different; oracle `key_collisions == 0` (class I 11,274 keys, class II 5,628 keys) | equal / different as listed; recorded facts asserted | S4; ASSUMPTION F5 |
| M21 | Attestation gate | `Run` with `null`, `LicenceCoversIntendedUse=false`, empty `IntendedUse`, empty `AttestedBy`, attestation for the other tool | `ExternalToolLicenceException` (null -> `ArgumentNullException`); the fake runner call count stays 0 and no file is written | S6; ROADMAP (1) |
| M22 | Run end to end (fake runner) | valid attestation; request: 3 peptides (9-mers), alleles `HLA-A*02:01`,`HLA-B*07:02`, `IncludeBindingAffinity=true`; fake runner returns the text of `I-pep-ELBA` with a callback that records `command.Arguments` and reads the input file while it exists | 1 command; arguments `["-p", <file>, "-BA", "-a", "HLA-A02:01,HLA-B07:02"]`; the file content at call time equals `WritePeptideFile` of the 3 peptides; the file is deleted afterwards; `Output` equals `ParseOutput` of the returned text; `Output.Version == (NetMHCpan, 4.1b)`; `Attestation` is the object passed in; `CommandCount 1` | S3 pt 1-3; S4; INV-07 |
| M23 | Run: failure and version | runner returns exit code 1; stdout `# Error ...`; stdout of `NetMHCpan version 4.2d`; stdout without banner; `AllowOtherVersion=true` for 4.2d | `ExternalToolException` (exit code; vendor error line, S8 pt 4); `ExternalToolVersionException` for 4.2d and for no banner; with `AllowOtherVersion` the 4.2d text parses | S8 pt 4; S3 pt 12; ASSUMPTION P2 |
| M24 | No web path | reflection over the public surface of `ExternalMhcPredictors`, `ExternalMhcFunnel`, the records and `IExternalProcessRunner`: no member or parameter of type `Uri`, `HttpClient`, `HttpMessageHandler`, `WebClient`, `Socket`; no parameter whose name contains `url`/`endpoint` (case-insensitive) | none found; plus the URL rejection of M17 and `Run` with `ExecutablePath="https://services.healthtech.dtu.dk/..."` -> `ArgumentException`, runner count 0 | ROADMAP NEO-EXTERNAL-001 (3); S9 pt 3 |
| M25 | Calibrate, case A (hand) | oracle `calibrate` rows case A (12 observations, one model, cut-off 2.0) for targets 0.5, 0.8, 0.9, 1.0, 0.2 | (internal `k` = 3,4,5,5,1); `Thresholds[0]` = 0.8, 1.5, 6.0, 6.0, 0.1; `PositiveCount 5`; `RecallUnion` = 0.6, 0.8, 1.0, 1.0, 0.2; `ForwardedCount` = 4, 6, 9, 9, 1; `ObservationCount 12` (exact doubles: ranks are decimal literals copied from the data) | Evidence "Funnel hand computations" case A |
| M26 | Calibrate, case B (union) | case B, target 0.8, two models | `Thresholds = [1.5, 2.0]`; `RecallPerModel = [0.8, 0.8]`; `RecallUnion = 1.0`; `ForwardedCount = 8` | case B (hand); INV-08 |
| M27 | Calibrate, case C (strict positives) | case C, cut-off 2.0, target 1.0 | `PositiveCount 2` (vendor rank exactly 2.0 excluded), `Thresholds [1.0]`, `ForwardedCount 2` | case C; S5 pt 2 (strict `<`) |
| M28 | Pre-filter, NaN and boundary | `PassesPreFilter` with the case-A calibration (T=0.8, t=1.5): ranks 1.5 -> true (closed), 1.5000001 -> false, 0.0 -> true, NaN -> true; case-D calibration: NaN item forwarded (`ForwardedCount 2`); two-model: `[9, 0.3]` with case-B thresholds -> true (model 2), `[9, 9]` -> false | as listed | cases A-D; ASSUMPTION F3 |
| M29 | Calibrate validation | empty observations; `recallTarget` 0, > 1, NaN; `vendorBinderRank` <= 0 / NaN; no positives; observations with differing numbers of models; zero models; `null` | `ArgumentException`/`ArgumentOutOfRangeException`; no positives -> `InvalidOperationException` (cannot calibrate) | definition |
| M30 | RunFunnel: forwarding and binders | 6 candidates, one model, calibration case-A T=0.8 (t=1.5, cut-off 2.0), open ranks `[0.2, 1.5, 1.6, 0.0, NaN, 40]`, fake vendor scorer returning `RankEl` 0.3, 2.0, (not asked), 1.999, 5.0, (not asked) for the forwarded ones | forwarded = candidates 1,2,4,5 (`ForwardedCount 4`); the scorer was called once with exactly those 4 candidates in input order; binders: 1 (0.3) yes, 2 (**2.0 not < 2.0**) no, 4 (1.999) yes, 5 (5.0) no -> `BinderCount 2`; candidates 3 and 6 `VendorScored=false`, `VendorRankEl=null`, `IsVendorBinder=false`; `MissedByPreFilter 0` (not measured without `ScoreAll`) | cases A, D; S5 pt 2 |
| M31 | RunFunnel: nothing forwarded and score-all | all open ranks above `t` -> vendor scorer never called, `BinderCount 0`; `ScoreAll=true` with the M30 setup and vendor ranks for the two dropped candidates 1.0 (candidate 3) and 9.0 (candidate 6) | no call; with `ScoreAll`: scorer called once with all 6, `VendorScoredCount 6`, `PassedPreFilter` still false for 3 and 6, `BinderCount 3`, `MissedByPreFilter 1` (candidate 3 at 1.0 < 2 was dropped) | INV-11; hand computation |
| M32 | Class-dependent cut-off | `DefaultVendorBinderRank(ClassI) = 2.0`, `(ClassII) = 10.0`; class II vendor rank 9.99 binder, 10.0 not | as listed | S5 pt 2; S2 pt 5 |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Multi-block output | `I-multi-allele` | 2 predictions with alleles `HLA-A*02:01`, `HLA-A*24:02` in order; 2 block summaries; the `X : Distance to training data` line between blocks is skipped | S8 pt 3 (layout rank 3; synthetic second block, not vendor numbers) |
| S2 | Class II `-BA` layout | `II-v40-BA-layout` | row 1: `ScoreBa 0.327674, AffinityNm 1442.91, RankBa 54.35`, `RankEl 79.79`, level None; row 2: `RankEl 0.50`, `ExpectedValue 0.000`, `Strong`; header order `Score_BA, Affinity(nM), %Rank_BA` respected | S8 pt 2 (rank 3, layout only) |
| S3 | Footer mismatch / truncation | `I-pep-EL` with the footer count changed 10 -> 11, SB 1 -> 0; and the same text with the last 3 rows removed (footer kept) | `FormatException` for both; text with rows but no footer parses | ASSUMPTION P1 |
| S4 | Vendor error text | stdout `# Error: ...`, a line `Error in input` after the banner, a FASTA id containing `error` in a data row | the first two -> `ExternalToolException`; the data-row id does NOT trigger it | S8 pt 4 |
| S5 | Line endings and padding | `I-pep-EL` with `\r\n`, with tabs instead of spaces between columns, leading/trailing blank lines | identical parse result | robustness (header-driven tokens) |
| S6 | Batching | `Run` with 25,001 peptides and `MaxPeptidesPerFile=10,000` -> 3 files; 45 alleles with `MaxAllelesPerCommand 20` -> 3 command groups; `CommandCount` = files x allele groups; predictions concatenated in command order | counts as computed; `MaxPeptidesPerFile < 1` / `MaxAllelesPerCommand < 1` -> `ArgumentOutOfRangeException` | ASSUMPTION W3 |
| S7 | Class II run | `Run` with `Tool=NetMhcIIPan40`, 15-mers, `ClassIIPeptideLength 15`; fake runner returns `II-web-example` text | arguments as M16 class II; parse as M7; peptide of another length -> `ArgumentException` | S2; ASSUMPTION W1 |
| S8 | Context encoding | `PEPTIDECONT` is not offered; any request for it -> not available | no API member exists (checked by M24-style reflection: no member named `*Context*`) | ASSUMPTION C1 |
| S9 | Per-allele report | `Calibrate` on observations from two alleles (A: 3 positives, 3 forwarded; B: 2 positives, 1 forwarded) | `PerAllele["A"] = (3,3)`, `PerAllele["B"] = (2,1)`; keys are `AlleleKey`s | F1 (reports instead of hiding) |
| S10 | Allele spelling robustness in `RunFunnel` | candidate `HLA-A*02:01` and vendor row `HLA-A*02:01` / candidate `HLA-A02:01`; a forwarded candidate missing from the vendor output | matched via `AlleleKey`; missing -> `InvalidOperationException`; duplicate rows for one (peptide, allele) -> `InvalidOperationException` | ASSUMPTION F5 |
| S11 | Throughput | `ParseOutput` of a synthetic 100,000-row class I table built from the 12 fixture rows | completes, 100,000 predictions (no timing assertion) | scalability smoke |
| S12 | Rank-only API (INV-10) | `FunnelObservation`, `FunnelItem`, `FunnelCalibration` expose no member named `*Ic50*`/`*Affinity*` except `VendorRankBa`; two open scorers with identical ranks -> equal `FunnelResult` | holds | S5 pt 1 |
| S13 | Determinism | repeat `Calibrate` and `RunFunnel` twice | equal results (record equality of items; dictionary content equal) | INV-12 |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | **[External]** real binary | `[Category("RequiresExternalTool")]`, env `SEQERON_NETMHCPAN_EXE` (a caller-licensed 4.1b) + the vendor `test/` directory: `Run` on `test.pep`'s 10 peptides, HLA-A*02:01, with BA | parsed ranks equal the vendor `test.pep_wBA.out` rows (tolerance 0: printed decimals) | hand-off package; never runs in CI |
| C2 | **[External]** class II binary | same for `SEQERON_NETMHCIIPAN_EXE` with the service-page example | equal to M7 values | hand-off package |
| C3 | Workload helper | `300 x 6 x (8+9+10+11) = 68,400` | helper (if added) returns 68,400 | Evidence "Workload check" |
| C4 | 4.2x layout | when a vendor 4.2 file is available | accepted with `AllowOtherVersion` | S8 pt 7 (unverified) |
| C5 | Calibration with ties | open ranks equal to `t` among positives and negatives | equal-rank negatives forwarded (closed `<=`) | INV-08 |
| C6 | `LocalProcessRunner` smoke | runs the .NET host (`Environment.ProcessPath`) with an argument that prints nothing harmful, asserts `ExitCode`, `StandardOutput` captured, timeout kills a sleeping child | exit code / output as expected | process delegate; optional on CI images |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- No tests exist for any member (the types do not exist yet). Neighbouring conventions: `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/` (`OncologyAnalyzer_*_Tests.cs`, `MhcflurryAffinityPredictor_PredictIc50_Tests.cs`, `Helpers/OracleData`).
- The existing open path (MHCflurry) is consumed only through the `openRanks` delegate (`MhcflurryModelSet.Predict(...).Percentile` once B29 MHC-WEIGHTS-001 lands); this unit has no compile-time dependency on it.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1-M32, S1-S13, C1-C6 | ❌ Missing | new unit |

### 5.3 Consolidation Plan

- **Canonical files** (`tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/`): `ExternalMhcPredictors_ParseOutput_Tests.cs` (M1-M11, S1-S5, S11), `ExternalMhcPredictors_WriteInput_Tests.cs` (M12-M14), `ExternalMhcPredictors_BuildCommand_Tests.cs` (M15-M17), `ExternalMhcPredictors_AlleleNames_Tests.cs` (M18-M20), `ExternalMhcPredictors_Run_Tests.cs` (M21-M24, S6-S8, C1-C2, C6), `ExternalMhcFunnel_Calibrate_Tests.cs` (M25-M29, S9, C5), `ExternalMhcFunnel_RunFunnel_Tests.cs` (M30-M32, S10, S12, S13). A test-only fake `IExternalProcessRunner` in `Helpers/`.
- **Remove:** none.

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| (7 files above) | canonical | to be filled in U4 (planned 32 MUST + 13 SHOULD + 6 COULD rows) |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1 | all rows | ❌ | to be written in U4 | — |

**Total items:** 51 rows
**✅ Done:** 0 | **⛔ Blocked:** 0 | **Remaining:** all (spec phase)

### 5.6 Post-Implementation Coverage

(To be filled after U5.)

---

## 6. Assumption Register

**Total assumptions:** 13 (all design decisions or single-source layouts; none changes a sourced number)

| # | Assumption | Used In |
|---|-----------|---------|
| F1 | Calibration rule = k-th order statistic of vendor positives on the open percentile rank, `k = ceil(T*|P|)`; per-model thresholds; union = any model passes; no published algorithm (ROADMAP gives only the shape) | M25-M29, INV-08 |
| F2 | Vendor positive = `%Rank_EL < c` with `c` = weak-binder threshold (2 / 10) | M27, M30-M32 |
| F3 | NaN open rank always passes the pre-filter | M28, M30 |
| F4 | Optional union with `%Rank_BA < c` (`UnionBaRank`, default off) | (S-level; add test in U4 if implemented) |
| F5 | `AlleleKey` = upper-case, drop `HLA-`, drop `* : _ -` (machine-checked: 0 collisions on the vendor tables) | M20, S10 |
| F6 | The caller supplies the calibration set (both answers known) | M25, M29 |
| P1 | Footer integrity check (count mismatch = corrupt); missing footer tolerated | M10, S3 |
| P2 | Accepted versions `4.1*` (class I) / `4.0*` (class II); others need `AllowOtherVersion`; missing banner rejected | M23 |
| W1 | NetMHCIIpan-4.0 command line `-f -inptype 1 -a -length -BA -tdir` from mhctools only | M16, S7 |
| W2 | Writer rejects what the tool would silently convert (non-alphabet, lower case) and restricts FASTA ids | M13, M14 |
| W3 | Defaults `MaxPeptidesPerFile 10,000` (mhctools), `MaxAllelesPerCommand 20` (web limit) | S6 |
| C1 | `PEPTIDECONT` (class II context) not supported | S8 |
| O1 | DP/DQ printed names kept verbatim; matched by `AlleleKey` | S10 |

## 7. Open Questions / Decisions

1. **Which "union of several models"** the owner wants beyond the open models list (F1) and the optional BA rank (F4): the ROADMAP does not say. The spec implements the minimum that is well-defined (any of M open models passes the pre-filter; optional vendor BA rank in the binder rule). Lead: confirm or extend.
2. **Per-allele thresholds.** Only a global threshold per model is calibrated; the per-allele recall is reported (S9), not enforced. A per-allele threshold needs a minimum number of positives per allele, a number the sources do not give; deferred.
3. **MHCflurry dependency.** `RunFunnel` takes a delegate so that B29's `MhcflurryModelSet` can be plugged in without a compile-time dependency; if the lead prefers a direct overload `RunFunnel(candidates, MhcflurryModelSet, ...)` it must wait for B29 (WAITING ON MHC-WEIGHTS-001).
4. **Licence of the committed fragments.** The vendor publishes no redistribution licence for its example files; only the short fragments listed in Evidence are committed, with citation. If the owner objects, the fixtures can be regenerated at test time only by a caller who fetches them (the oracle script already does that); the tests would then be `[RequiresExternalData]`.
5. **MCP tools (U7).** Candidates: `neoantigen_parse_netmhcpan_output` (text in -> structured out; pure, no process), `neoantigen_funnel_calibrate` (observations in -> thresholds out). `Run`/`LocalProcessRunner` spawn a caller-installed executable and are **not** proposed as MCP tools without an explicit owner decision (command execution from an LLM session; licence attestation must stay with the human).
6. **LIMITATIONS.md text** is in the Evidence file ("LIMITATIONS.md proposal").
