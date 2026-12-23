// MHC-WEIGHTS-001 — MHCflurry percent-rank table: percent_ranks.csv reader and transform (M17, M18, M19, S7)
// Evidence: docs/Evidence/MHC-WEIGHTS-001-Evidence.md (S2 points 10-11, S4 point 5, corner case 6,
//           "U2 addendum" 1 and 3 — which supersede the Evidence recommendation M10)
// TestSpec: tests/TestSpecs/MHC-WEIGHTS-001.md (M17, M18, M19, S7; INV-3)
// Source: MHCflurry 2.5.45 / 2.0.6 (Apache-2.0) histogram_percent_rank_transform.py / percent_rank_transform.py —
//         fit: cdf[0]=0, cdf[1]=0, cdf[2:-1]=cumsum(hist*100/sum(hist)), cdf[-1]=100;
//         transform: numpy.minimum(cdf[numpy.searchsorted(bin_edges, values)], 100.0);
//         to_series/from_series: index = [nan] + bin_edges + [nan];
//         class1_affinity_predictor.percentile_ranks: an allele without a transform falls back to an allele with an
//         identical pseudosequence, else ValueError (NaN with throw=False). https://pypi.org/project/mhcflurry/
//         Released percent_ranks.csv of models_class1_pan.selected.20200610 (S4 point 5: header bin,<alleles>,
//         empty first/last bin cells, 1000 edges 1.0 .. 50000.0, stored CDF values up to 100.00000000000001).
// Oracle: tools/review/oracles/B29/mhc_weights_oracle.py synthetic — rows kind="percent_rank" (edges, cdf and 15
//         probes per allele, cross-checked exactly against mhcflurry HistogramPercentRankTransform), kind=
//         "percent_clip" and kind="percent_fallback"; table in TestData/Mhcflurry/mhcflurry_tiny_model_dir.zip.
// Research-grade, alpha, not for clinical or diagnostic use.

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class PercentRankTable_Transform_Tests
{
    // The transform is a table lookup on values that are read verbatim from the CSV, so the only error source is
    // the decimal round trip of repr()-printed doubles: 1e-12 absolute is the TestSpec tolerance.
    private const double AbsTol = 1e-12;

    private static PercentRankTable ReadTinyTable(MhcflurryPackTestData.TempModelDirectory dir)
    {
        using var reader = new StreamReader(Path.Combine(dir.ModelDirectory, "percent_ranks.csv"));
        return PercentRankTable.Read(reader);
    }

    private static IReadOnlyDictionary<string, string> ReadTinySequences(
        MhcflurryPackTestData.TempModelDirectory dir)
    {
        using var reader = new StreamReader(Path.Combine(dir.ModelDirectory, "allele_sequences.csv"));
        return MhcflurryWeightPack.ReadAlleleSequences(reader);
    }

    private static List<JsonElement> PercentRankRows() =>
        MhcflurryPackTestData.Rows(MhcflurryPackTestData.SyntheticOracle, "percent_rank");

    #region PercentRankTable.Read(TextReader)

    // M17 — the synthetic percent_ranks.csv follows the released layout (S4 point 5): the header is bin followed by
    // one column per allele, the first and last data rows have an EMPTY bin cell (they carry cdf[0] and cdf[-1]),
    // and the 11 rows in between are the bin edges 1.0 .. 50000.0. The CDF vector is therefore edges+2 long.
    [Test]
    public void Read_TinyPercentRanksCsv_ExposesElevenEdgesAndBothAlleles()
    {
        var rows = PercentRankRows();
        double[] expectedEdges = MhcflurryPackTestData.Numbers(rows[0].GetProperty("edges"));
        using var dir = MhcflurryPackTestData.ExtractTinyModelDirectory();

        var table = ReadTinyTable(dir);

        Assert.Multiple(() =>
        {
            Assert.That(table.Edges, Has.Count.EqualTo(11),
                "The synthetic table has 11 bin edges (the released one has 1000, S4 point 5).");
            for (int i = 0; i < expectedEdges.Length; i++)
            {
                Assert.That(table.Edges[i], Is.EqualTo(expectedEdges[i]).Within(AbsTol),
                    $"Edge {i} must be the oracle's bin edge (default bins to_ic50(linspace(1,0,n)), S2 point 10).");
            }
            Assert.That(table.Edges[0], Is.EqualTo(1.0).Within(AbsTol), "The first edge is IC50 1.0 nM.");
            Assert.That(table.Edges[^1], Is.EqualTo(50000.0).Within(AbsTol), "The last edge is the 50000 nM ceiling.");
            Assert.That(table.Alleles, Is.EquivalentTo(new[] { "HLA-A*02:01", "HLA-B*07:02" }),
                "One column per allele, named by the header (S2 point 2: percent_ranks.csv index_col=0).");
        });
    }

    // M17 — every oracle probe of both alleles, computed as cdf[searchsorted(edges, x)] clipped at 100 and
    // cross-checked exactly against mhcflurry's own HistogramPercentRankTransform. Named values for HLA-A*02:01:
    // 0.5/1.0/1.0001/2.9505093853369178/8.705505632961238/7.3 -> 0; 50.0 -> 0.3333333333333333;
    // 332.1 -> 11.666666666666666; 1000.0 -> 30.333333333333336; 11927.2 and 16946.22638669916 ->
    // 86.66666666666667; 49999.0 and 50000.0 -> 98.0; 60000.0 -> 100; NaN -> NaN.
    [Test]
    public void Transform_TinyTableProbes_MatchTheOracleForBothAlleles()
    {
        using var dir = MhcflurryPackTestData.ExtractTinyModelDirectory();
        var table = ReadTinyTable(dir);

        Assert.Multiple(() =>
        {
            foreach (JsonElement row in PercentRankRows())
            {
                string allele = row.GetProperty("allele").GetString()!;
                foreach (JsonElement probe in row.GetProperty("probes").EnumerateArray())
                {
                    double x = MhcflurryPackTestData.NumberOrNaN(probe.GetProperty("x"));
                    double expected = MhcflurryPackTestData.NumberOrNaN(probe.GetProperty("pct"));

                    double actual = table.Transform(allele, x);

                    if (double.IsNaN(expected))
                    {
                        Assert.That(actual, Is.NaN,
                            $"{allele}: a NaN IC50 yields a NaN percentile (S2 point 10, corner case 6).");
                    }
                    else
                    {
                        Assert.That(actual, Is.EqualTo(expected).Within(AbsTol),
                            $"{allele}: percentile of IC50 {x} must be the oracle value {expected}.");
                    }
                    Assert.That(table.TryTransform(allele, x, out double viaTry), Is.True,
                        $"{allele} has its own column, so TryTransform must succeed for IC50 {x}.");
                    Assert.That(double.IsNaN(viaTry) ? double.IsNaN(actual) : viaTry.Equals(actual), Is.True,
                        $"{allele}: TryTransform must return exactly what Transform returns for IC50 {x}.");
                }
            }
        });
    }

    #endregion

    #region PercentRankTable.Transform(ReadOnlySpan<double>, ReadOnlySpan<double>, double)

    // M18 — the stored CDF may exceed 100 by float noise (the released file holds 100.00000000000001, S4 point 5 /
    // corner case 6); transform clips with numpy.minimum(., 100.0), so a value above 100 must never be returned.
    // Oracle 'percent_clip' row: edges [1,10,100], cdf [0,0,50,100.00000000000001,100], x = 150 -> exactly 100.0.
    [Test]
    public void Transform_StaticOverload_ClipsStoredCdfAboveHundred()
    {
        JsonElement clip = MhcflurryPackTestData.Row(MhcflurryPackTestData.SyntheticOracle, "percent_clip");
        double[] edges = MhcflurryPackTestData.Numbers(clip.GetProperty("edges"));
        double[] cdf = MhcflurryPackTestData.Numbers(clip.GetProperty("cdf"));
        double x = clip.GetProperty("x").GetDouble();
        double expected = clip.GetProperty("expected").GetDouble();

        double actual = PercentRankTable.Transform(edges, cdf, x);

        Assert.Multiple(() =>
        {
            Assert.That(cdf[3], Is.GreaterThan(100.0),
                "The fixture really stores a CDF above 100 (100.00000000000001), otherwise clipping is untested.");
            Assert.That(expected, Is.EqualTo(100.0), "The oracle expects exactly 100.0 after clipping.");
            Assert.That(actual, Is.EqualTo(100.0),
                "searchsorted index 3 selects 100.00000000000001, which minimum(., 100) clips (S2 point 10).");
            Assert.That(actual, Is.LessThanOrEqualTo(100.0), "INV-3: the percentile never exceeds 100.");
        });
    }

    // M18 — boundary behaviour of searchsorted on the left side (U2 addendum 1, which corrects the Evidence
    // recommendation M10): below and AT the first edge the index is 0/1, both cdf 0; AT the LAST edge the index is
    // len(edges)-1, i.e. the CDF of the bin before the last one (98.0 here), NOT 100; only strictly above the last
    // edge is 100 reached. HLA-B*07:02 stores 100.00000000000001 there, so the clip must still return exactly 100.
    [Test]
    public void Transform_EdgeBoundaries_FollowSearchsortedLeftAndNeverExceedHundred()
    {
        using var dir = MhcflurryPackTestData.ExtractTinyModelDirectory();
        var table = ReadTinyTable(dir);
        var rows = PercentRankRows();
        double[] edges = MhcflurryPackTestData.Numbers(rows[0].GetProperty("edges"));
        double[] cdfB0702 = MhcflurryPackTestData.Numbers(
            rows.Single(r => r.GetProperty("allele").GetString() == "HLA-B*07:02").GetProperty("cdf"));

        Assert.Multiple(() =>
        {
            Assert.That(table.Transform("HLA-A*02:01", 0.5), Is.EqualTo(0.0),
                "An IC50 below the first edge lands on cdf[0] = 0 (corner case 6).");
            Assert.That(table.Transform("HLA-A*02:01", edges[0]), Is.EqualTo(0.0),
                "At the first edge searchsorted(left) gives index 0 -> cdf[0] = 0.");
            Assert.That(table.Transform("HLA-A*02:01", edges[^1]), Is.EqualTo(98.0).Within(AbsTol),
                "At the last edge (50000) the index is len(edges)-1, so the result is 98.0, not 100 (U2 addendum 1).");
            Assert.That(table.Transform("HLA-A*02:01", 60000.0), Is.EqualTo(100.0).Within(AbsTol),
                "Only above the last edge is the full cumulative sum (100) reached.");
            Assert.That(cdfB0702[^2], Is.GreaterThan(100.0),
                "HLA-B*07:02 stores 100.00000000000001 for the last bin (float noise of the cumulative sum).");
            Assert.That(table.Transform("HLA-B*07:02", 60000.0), Is.EqualTo(100.0),
                "The stored 100.00000000000001 must be clipped to exactly 100 and never returned as-is.");
            Assert.That(PercentRankTable.Transform(edges, cdfB0702, double.NaN), Is.NaN,
                "NaN in -> NaN out, in the static overload as well (S2 point 10).");
        });
    }

    // S7 / INV-3 — the transform is a cumulative distribution, so it is non-decreasing in IC50 and stays inside
    // [0,100]. Swept over 2,000 log-spaced IC50 values in [0.5, 60000] on the synthetic table (deterministic grid,
    // no randomness).
    [Test]
    public void Transform_LogSpacedSweep_IsMonotonicAndWithinZeroToHundred()
    {
        using var dir = MhcflurryPackTestData.ExtractTinyModelDirectory();
        var table = ReadTinyTable(dir);
        const int steps = 2000;
        double logLow = Math.Log(0.5);
        double logHigh = Math.Log(60000.0);

        Assert.Multiple(() =>
        {
            foreach (string allele in new[] { "HLA-A*02:01", "HLA-B*07:02" })
            {
                double previous = double.NegativeInfinity;
                for (int i = 0; i < steps; i++)
                {
                    double x = Math.Exp(logLow + ((logHigh - logLow) * i / (steps - 1.0)));
                    double pct = table.Transform(allele, x);
                    Assert.That(pct, Is.InRange(0.0, 100.0),
                        $"INV-3: {allele} percentile of IC50 {x} must lie in [0,100].");
                    Assert.That(pct, Is.GreaterThanOrEqualTo(previous),
                        $"INV-3: {allele} percentile must not decrease when IC50 rises to {x}.");
                    previous = pct;
                }
            }
        });
    }

    #endregion

    #region Equal-pseudosequence fallback (M19)

    // M19 — HLA-A*02:09 has no column in percent_ranks.csv but allele_sequences.csv gives it the pseudosequence of
    // HLA-A*02:01, so the reference falls back to that allele's transform (S2 point 11; confirmed on the real
    // release by U2 addendum 3: HLA-A*24:02 borrows HLA-A*24:01). Oracle 'percent_fallback':
    // Transform("HLA-A*02:09", 332.1) = 11.666666666666666, the donor's value.
    [Test]
    public void Transform_AlleleWithoutColumnButEqualPseudosequence_UsesTheDonorsTransform()
    {
        JsonElement fallback = MhcflurryPackTestData.Row(MhcflurryPackTestData.SyntheticOracle, "percent_fallback");
        string allele = fallback.GetProperty("allele").GetString()!;
        string donor = fallback.GetProperty("same_sequence_as").GetString()!;
        double x = fallback.GetProperty("x").GetDouble();
        double expected = fallback.GetProperty("expected").GetDouble();

        using var dir = MhcflurryPackTestData.ExtractTinyModelDirectory();
        var sequences = ReadTinySequences(dir);
        using var reader = new StreamReader(Path.Combine(dir.ModelDirectory, "percent_ranks.csv"));
        var table = PercentRankTable.Read(reader, sequences);

        Assert.Multiple(() =>
        {
            Assert.That(sequences[allele], Is.EqualTo(sequences[donor]),
                $"{allele} and {donor} share a pseudosequence, which is what licenses the fallback (S2 point 11).");
            Assert.That(table.Transform(allele, x), Is.EqualTo(expected).Within(AbsTol),
                $"{allele} must borrow {donor}'s transform: {expected} (oracle 'percent_fallback').");
            Assert.That(table.TryTransform(allele, x, out double viaTry), Is.True,
                "TryTransform succeeds when a donor exists.");
            Assert.That(viaTry, Is.EqualTo(expected).Within(AbsTol), "TryTransform returns the donor's percentile.");
        });
    }

    // M19 — HLA-A*01:01 has a pseudosequence of its own but neither a column nor an allele with an identical
    // pseudosequence: the reference raises (throw=True) or yields NaN (throw=False), so Transform throws
    // KeyNotFoundException and TryTransform returns false (TestSpec §7 item 4). The same holds for an allele that
    // the table and the sequence file do not know at all.
    [Test]
    public void Transform_AlleleWithoutColumnAndWithoutDonor_ThrowsAndTryTransformIsFalse()
    {
        JsonElement fallback = MhcflurryPackTestData.Row(MhcflurryPackTestData.SyntheticOracle, "percent_fallback");
        string orphan = fallback.GetProperty("no_donor_allele").GetString()!;

        using var dir = MhcflurryPackTestData.ExtractTinyModelDirectory();
        var sequences = ReadTinySequences(dir);
        using var reader = new StreamReader(Path.Combine(dir.ModelDirectory, "percent_ranks.csv"));
        var table = PercentRankTable.Read(reader, sequences);

        Assert.Multiple(() =>
        {
            Assert.That(fallback.GetProperty("no_donor_expected").ValueKind, Is.EqualTo(JsonValueKind.Null),
                $"The oracle records no percentile for {orphan} (throw=False gives NaN).");
            Assert.That(table.Alleles, Does.Not.Contain(orphan), $"{orphan} has no column of its own.");
            Assert.Throws<KeyNotFoundException>(() => table.Transform(orphan, 332.1),
                $"{orphan} has a unique pseudosequence, so no donor exists (S2 point 11, TestSpec §7 item 4).");
            Assert.That(table.TryTransform(orphan, 332.1, out double percentile), Is.False,
                "TryTransform follows the reference's throw=False mode and reports failure.");
            Assert.That(percentile, Is.NaN.Or.EqualTo(0.0),
                "A failed TryTransform must not leave a meaningful percentile behind.");
            Assert.Throws<KeyNotFoundException>(() => table.Transform("HLA-A*68:01", 332.1),
                "An allele that is in neither file cannot be ranked.");
            Assert.That(table.TryTransform("HLA-A*68:01", 332.1, out _), Is.False,
                "TryTransform reports failure for a completely unknown allele.");
        });
    }

    // M19 — the model-set entry point inherits the same contract: an allele whose percentile cannot be resolved
    // makes Predict throw KeyNotFoundException while TryPredict returns false (TestSpec §7 item 4).
    [Test]
    public void MhcflurryModelSet_AlleleWithoutPercentileDonor_ThrowsFromPredictAndFailsTryPredict()
    {
        JsonElement fallback = MhcflurryPackTestData.Row(MhcflurryPackTestData.SyntheticOracle, "percent_fallback");
        string orphan = fallback.GetProperty("no_donor_allele").GetString()!;

        using var dir = MhcflurryPackTestData.ExtractTinyModelDirectory();
        var modelSet = MhcflurryModelSet.Load(dir.ModelDirectory);

        Assert.Multiple(() =>
        {
            Assert.Throws<KeyNotFoundException>(() => modelSet.Predict("SIINFEKL", orphan),
                $"{orphan} has a pseudosequence but no percent-rank transform (decision, TestSpec §7 item 4).");
            Assert.That(modelSet.TryPredict("SIINFEKL", orphan, out _), Is.False,
                "TryPredict follows the reference's throw=False mode: no prediction.");
        });
    }

    // M17 / S9 — argument contracts of the table.
    [Test]
    public void PercentRankTable_NullArguments_Throw()
    {
        using var dir = MhcflurryPackTestData.ExtractTinyModelDirectory();
        var table = ReadTinyTable(dir);

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => PercentRankTable.Read(null!),
                "A null reader is an argument error.");
            Assert.Throws<ArgumentNullException>(() => table.Transform(null!, 100.0),
                "A null allele name is an argument error.");
            Assert.Throws<ArgumentNullException>(() => table.TryTransform(null!, 100.0, out _),
                "A null allele name is an argument error in the Try variant too.");
            Assert.Throws<InvalidDataException>(
                () => PercentRankTable.Read(new StringReader("not,a,percent,rank,table\n")),
                "A file whose first column header is not 'bin' is not a percent_ranks.csv (S4 point 5).");
            Assert.Throws<InvalidDataException>(() => PercentRankTable.Read(new StringReader("bin,HLA-A*02:01\n")),
                "A table without the cdf[0]/cdf[-1] rows and at least one edge is malformed (S2 point 10).");
        });
    }

    #endregion
}
