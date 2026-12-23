// NEO-PROTEIN-001 — Mutant protein builder: differential sweep against the varcode / pyensembl oracle
//                    (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/NEO-PROTEIN-001-Evidence.md  (section "Oracle corpora")
// TestSpec: tests/TestSpecs/NEO-PROTEIN-001.md  (M19, INV-3..INV-6, INV-11)
// Source: varcode 15.14.1 + pyensembl 2.47.0 (openvax) on the Ensembl 116 model of BRAF, KRAS, TP53, HBA2 and the synthetic SYN1/SYN2/SYN3 transcripts
//         - https://pypi.org/project/varcode/ ; https://pypi.org/project/pyensembl/
//         HGVS protein nomenclature (names), Ensembl VEP TranscriptVariationAllele.pm (extension count), NCBI genetic codes 1 and 2.
// Oracle: tools/review/oracles/B30/neo_protein_oracle.py -> TestData/NeoProteinOracle/neo_protein_sweep.jsonl.gz (1075 rows: 72 start/stop-codon bases x 3 alts,
//         396 both sides of every exon junction x 3 alts, 229 seeded random CDS SNVs, 378 synthetic-CDS rows; compact: mutant length + SHA-256 of the mutant protein).
//         The spec form of the names is expected where varcode differs (A7-A9).

using static Seqeron.Genomics.Tests.Helpers.NeoProteinOracleData;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class MutantProteinBuilder_Differential_Tests
{
    #region ApplyVariant against the sweep corpus

    // M19 - the corpus has the documented size and groups.
    [Test]
    public void Sweep_Corpus_HasDocumentedGroupsAndSize()
    {
        var counts = Sweep.GroupBy(r => r.Group).ToDictionary(g => g.Key, g => g.Count());

        Assert.That(Sweep, Has.Count.EqualTo(1075), "TestSpec section 4: 1075 sweep rows");
        Assert.That(counts["sweep_start_stop"], Is.EqualTo(72), "start/stop codon bases x 3 alts");
        Assert.That(counts["sweep_junction"], Is.EqualTo(396), "both sides of every exon junction");
        Assert.That(counts["sweep_random"], Is.EqualTo(229), "seeded random CDS SNVs");
        Assert.That(counts["sweep_synthetic"], Is.EqualTo(378), "synthetic CDS sweep");
        Assert.That(Sweep.All(r => r.IsSnv), Is.True, "the sweep holds SNVs only");
    }

    // M19 - status, position, both names, extension, mutant length, SHA-256 of the mutant protein and the stop-loss tail equal the varcode + spec corpus.
    [TestCase("sweep_start_stop", 72)]
    [TestCase("sweep_junction", 396)]
    [TestCase("sweep_random", 229)]
    [TestCase("sweep_synthetic", 378)]
    public void ApplyVariant_SweepGroup_EqualsOracle(string group, int expectedRows)
    {
        var rows = Sweep.Where(r => r.Group == group).ToList();
        var failures = rows.SelectMany(row => Mismatches(row, Apply(row))).ToList();

        Assert.That(rows, Has.Count.EqualTo(expectedRows), $"{group}: row count of the corpus");
        Assert.That(failures, Is.Empty,
            $"{group}: status / position / names / extension / mutant length + SHA-256 / stop-loss tail equal varcode 15.14.1 + spec naming on all {expectedRows} rows (first mismatches: {string.Join("; ", failures.Take(5))})");
    }

    // M19 / INV-3..INV-6, INV-11 - invariants of the specification hold on every sweep row (independent of the corpus strings).
    [Test]
    public void ApplyVariant_SweepRows_SatisfyInvariants()
    {
        var violations = new List<string>();
        foreach (var row in Sweep)
        {
            var r = Apply(row);
            string wt = Transcripts[row.Gene].Protein;
            string? mutant = r.MutantProtein;

            if (mutant is not null && mutant.IndexOfAny(new[] { '*', '?', 'X' }) >= 0)
                violations.Add($"{row.Id}: INV-11 mutant protein contains *, ? or X");

            switch (r.Status)
            {
                case MutantProteinStatus.Synonymous or MutantProteinStatus.StopRetained:
                    if (mutant != wt) violations.Add($"{row.Id}: INV-3 {r.Status} must keep the protein");
                    break;
                case MutantProteinStatus.StartLost:
                    if (mutant is not null) violations.Add($"{row.Id}: INV-3 start loss must have no mutant protein");
                    break;
                case MutantProteinStatus.Nonsense:
                    if (mutant != wt.Substring(0, r.ProteinPosition!.Value - 1)) violations.Add($"{row.Id}: INV-4 nonsense mutant must be WT[..p-1]");
                    if (!r.HgvsProtein!.EndsWith("Ter", StringComparison.Ordinal)) violations.Add($"{row.Id}: INV-4 nonsense name must end in Ter ({r.HgvsProtein})");
                    if (!r.HgvsProteinOneLetter!.EndsWith('*')) violations.Add($"{row.Id}: INV-4 one-letter nonsense name must end in * ({r.HgvsProteinOneLetter})");
                    break;
                case MutantProteinStatus.Ok:
                    if (mutant!.Length != wt.Length || mutant.Where((c, i) => c != wt[i]).Count() != 1)
                        violations.Add($"{row.Id}: INV-5 a missense SNV changes exactly one residue of an equal-length protein");
                    break;
                case MutantProteinStatus.StopLost:
                    if (r.ExtensionLength is int k && mutant!.Length != wt.Length + k)
                        violations.Add($"{row.Id}: INV-6 len(mutant) must be len(WT) + ExtensionLength");
                    if (!mutant!.StartsWith(wt, StringComparison.Ordinal)) violations.Add($"{row.Id}: INV-6 the wild type is a prefix of a stop-loss protein");
                    break;
                default:
                    violations.Add($"{row.Id}: unexpected status {r.Status} for a coding SNV of the sweep");
                    break;
            }
        }

        Assert.That(violations, Is.Empty, $"INV-3..6 and INV-11 over {Sweep.Count} sweep rows (first violations: {string.Join("; ", violations.Take(5))})");
    }

    // M19 - the SHA-256 column is the lower-case hex of the UTF-8 bytes of the mutant protein: pinned on one row with a stored full protein.
    [Test]
    public void Sweep_Sha256Convention_MatchesCuratedMutantProtein()
    {
        var curated = Row("D2-22");
        var sweep = Sweep.Single(r => r.Id == "KRAS-c290G>A");

        Assert.That(sweep.MutantSha256, Is.EqualTo(Sha256Hex(curated.MutantProtein!)), "same variant (KRAS R97K, split codon) in the curated and the sweep corpus: SHA-256 of the full mutant protein");
        Assert.That(Apply(sweep).MutantProtein, Is.EqualTo(curated.MutantProtein), "the builder reproduces the full protein stored in the curated corpus");
    }

    #endregion
}
