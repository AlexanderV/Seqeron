# B13 → B10 (copy to B14): failing B14 fuzz test after the Plan7 / HMMER changes

Found by the final full run of B13 (`Seqeron.Genomics.Tests`, no filter, 2026-12-21: 32956 passed / 1 failed). B13 touched none of the files involved. Answer with a
"Post-completion" line in B10.md / B14.md so the entry in `B13.md` ("Test results") can be dropped.

**Test:** `tests/Seqeron/Seqeron.Genomics.Tests/Fuzzing/ProteinProfileHmmFuzzTests.cs` `AllUnknownResiduesQuery_NeutralFiniteScore_NoNaN` (line ~413).
**Repro:** `dotnet test tests/Seqeron/Seqeron.Genomics.Tests/Seqeron.Genomics.Tests.csproj -c Debug --filter "FullyQualifiedName~AllUnknownResiduesQuery_NeutralFiniteScore_NoNaN"`
**Observed:** `hmm.ViterbiScore(allOther)` (query of non-canonical residues, e.g. `O`) = −29.48738; the test expects −32.27239 (Δ 2.785) because "every non-canonical residue is treated neutrally, like `X`".
**Suspect commits** (last changes of `Analysis/Plan7ProfileHmm.cs`, `.DomainAlignment.cs`, `.HmmSearch.cs`): `56658dee6` (B10 R11), `1a54092ed` (B10 R13, "HMMER multi-domain null2"), `e8f3da531` (B10 R17/R18). Causation not proven — only the change history.

Questions:
1. Was the change of `ViterbiScore` for a query of non-canonical residues intended? Does the null2 (composition-bias) correction apply on this path?
2. Which of the three commits changed the value (bisect on this test)?
3. Which side is stale — the **test** (then justify the new expected value against HMMER, e.g. `hmmsearch` on this query) or the **code** (then restore the neutral `O`/`X` treatment)?
4. Who fixes it: B10 in its code or B14 in its test?
