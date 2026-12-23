// EPIGEN-BISULF-001 (campaign review 2026-09, B15) — Bismark-conformant read calling on both strands in every context,
// non-conversion-rate estimation from an unmethylated control, merging of the two strands of a symmetric site, and seeded
// bisulfite conversion with incomplete conversion.
// Evidence: docs/Evidence/EPIGEN-BISULF-001-Evidence.md   TestSpec: tests/TestSpecs/EPIGEN-BISULF-001.md
// Oracles (all run unmodified, committed under TestData/Epigenetics):
//   bismark_bisulfite_oracle.tsv       Bismark v0.24.2 `methylation_call` (perl), CT (top) and GA (bottom) reads, 300 genomes / 16,364 calls
//   bismark_merge_oracle.tsv           Bismark v0.24.2 `coverage2cytosine --merge_CpG [--discordance]` (perl), 60 genomes
//   methylpy_non_conversion_oracle.tsv methylpy 1.4.7 `calculate_non_conversion_rate` (python)
//   binomial interval constants        scipy.stats.binom.ppf(5e-5 / 0.99995)
// Sources: Frommer et al. (1992) PNAS 89:1827; Krueger & Andrews (2011) Bioinformatics 27:1571; Schultz et al. (2012) Trends Genet. 28:583.

using System.Globalization;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using BisulfiteRead = EpigeneticsAnalyzer.BisulfiteRead;
using MethylationProfile = EpigeneticsAnalyzer.MethylationProfile;
using MethylationSite = EpigeneticsAnalyzer.MethylationSite;
using MethylationType = EpigeneticsAnalyzer.MethylationType;

[TestFixture]
public class EpigeneticsAnalyzer_BisulfiteCalling_Tests
{
    private static List<string[]> LoadRows(string resource)
    {
        using var stream = typeof(EpigeneticsAnalyzer_BisulfiteCalling_Tests).Assembly
            .GetManifestResourceStream($"Seqeron.Genomics.Tests.TestData.Epigenetics.{resource}")!;
        using var reader = new StreamReader(stream);
        var rows = new List<string[]>();
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
        {
            if (line.StartsWith('#') || line.Length == 0) continue;
            rows.Add(line.Split('\t'));
        }
        return rows;
    }

    private static readonly IReadOnlySet<MethylationType> OnlyCpG = new HashSet<MethylationType> { MethylationType.CpG };

    private static (int Position, bool Reverse, MethylationType Type, int Methylated, int Coverage) Key(MethylationSite s) =>
        (s.Position, s.ReverseStrand, s.Type, (int)Math.Round(s.MethylationLevel * s.Coverage), s.Coverage);

    #region Calling from reads — Bismark methylation_call oracle

    // Bismark methylation_call, both strands, all contexts: every (position, strand) of every case equals the Perl subroutine.
    [Test]
    public void CalculateMethylationFromBisulfite_AllContextsBothStrands_EqualsBismarkOracle()
    {
        var rows = LoadRows("bismark_bisulfite_oracle.tsv");
        Assert.That(rows, Has.Count.EqualTo(300));

        int calls = 0;
        foreach (var row in rows)
        {
            string genome = row[0];
            var reads = row[1].Split(';', StringSplitOptions.RemoveEmptyEntries).Select(r =>
            {
                var f = r.Split(':');
                return new BisulfiteRead(f[2], int.Parse(f[1], CultureInfo.InvariantCulture), ReverseStrand: f[0] == "R");
            }).ToList();

            var expected = row[2].Split(';', StringSplitOptions.RemoveEmptyEntries).Select(t =>
            {
                var f = t.Split(':');
                return (Position: int.Parse(f[0], CultureInfo.InvariantCulture), Reverse: f[1] == "R",
                        Type: Enum.Parse<MethylationType>(f[2]), Methylated: int.Parse(f[3], CultureInfo.InvariantCulture),
                        Coverage: int.Parse(f[4], CultureInfo.InvariantCulture));
            }).ToList();

            var actual = EpigeneticsAnalyzer.CalculateMethylationFromBisulfite(genome, reads).Select(Key).ToList();

            Assert.That(actual, Is.EqualTo(expected), $"genome {genome}");
            calls += expected.Sum(e => e.Coverage);
        }

        Assert.That(calls, Is.EqualTo(16364), "all Bismark Z/z/X/x/H/h calls are accounted for");
    }

    // The existing tuple overload is the CpG / top-strand case of the Bismark call (the new overload equals the oracle above).
    [Test]
    public void CalculateMethylationFromBisulfite_TupleOverload_IsTheTopStrandCpGCase()
    {
        int sites = 0;
        foreach (var row in LoadRows("bismark_bisulfite_oracle.tsv"))
        {
            var reads = row[1].Split(';', StringSplitOptions.RemoveEmptyEntries)
                .Select(r => r.Split(':'))
                .Select(f => (Sequence: f[2], Start: int.Parse(f[1], CultureInfo.InvariantCulture)))
                .ToList();

            var viaTuple = EpigeneticsAnalyzer.CalculateMethylationFromBisulfite(row[0], reads).ToList();
            var viaNew = EpigeneticsAnalyzer.CalculateMethylationFromBisulfite(
                row[0], reads.Select(r => new BisulfiteRead(r.Sequence, r.Start)).ToList(), OnlyCpG).ToList();

            Assert.That(viaTuple, Is.EqualTo(viaNew));
            Assert.That(viaTuple.All(k => !k.ReverseStrand && k.Type == MethylationType.CpG), Is.True);
            sites += viaTuple.Count;
        }
        Assert.That(sites, Is.GreaterThan(100));
    }

    // Worked example (bottom strand, Bismark GA rule): ref ACGTACGT has bottom-strand CpG cytosines opposite G@2 and G@6.
    // A GA read shows A at the converted one (unmethylated) and G at the protected one (methylated).
    [Test]
    public void CalculateMethylationFromBisulfite_BottomStrandRead_CallsOppositeG()
    {
        var sites = EpigeneticsAnalyzer.CalculateMethylationFromBisulfite(
            "ACGTACGT", new[] { new BisulfiteRead("ACATACGT", 0, ReverseStrand: true) }).ToList();

        Assert.That(sites, Is.EqualTo(new[]
        {
            new MethylationSite(2, MethylationType.CpG, "CGT", 0.0, 1, ReverseStrand: true),
            new MethylationSite(6, MethylationType.CpG, "CGT", 1.0, 1, ReverseStrand: true),
        }), "G→A at the bottom-strand CpG cytosine = unmethylated, G kept = methylated (Bismark GA)");
    }

    // Worked example (CHG / CHH on the top strand) and the contexts filter.
    [Test]
    public void CalculateMethylationFromBisulfite_ChgAndChh_ReportedAndFiltered()
    {
        // ACAGCTTA: C@1 = CAG (CHG), C@4 = CTT (CHH). Read ATAGCTTA: C@1 → T (unmethylated), C@4 stays C (methylated).
        var all = EpigeneticsAnalyzer.CalculateMethylationFromBisulfite(
            "ACAGCTTA", new[] { new BisulfiteRead("ATAGCTTA", 0) }).ToList();
        Assert.That(all, Is.EqualTo(new[]
        {
            new MethylationSite(1, MethylationType.CHG, "CAG", 0.0, 1),
            new MethylationSite(4, MethylationType.CHH, "CTT", 1.0, 1),
        }));

        var chhOnly = EpigeneticsAnalyzer.CalculateMethylationFromBisulfite(
            "ACAGCTTA", new[] { new BisulfiteRead("ATAGCTTA", 0) }, new HashSet<MethylationType> { MethylationType.CHH }).ToList();
        Assert.That(chhOnly.Select(s => s.Position), Is.EqualTo(new[] { 4 }));
    }

    // A read base that is neither the protected nor the converted base, and N, is not a call (Bismark '.').
    [Test]
    public void CalculateMethylationFromBisulfite_MismatchAndN_NotCalled()
    {
        var sites = EpigeneticsAnalyzer.CalculateMethylationFromBisulfite(
            "ACGTACGT",
            new[] { new BisulfiteRead("AAGTANGT", 0), new BisulfiteRead("ATGTACAT", 0, ReverseStrand: true) }).ToList();
        // top read: A at C@1 and N at C@5 are not calls; bottom read ATGTACAT: G kept at G@2 (methylated), A at G@6 (unmethylated)
        Assert.That(sites.Select(Key), Is.EqualTo(new[]
        {
            (2, true, MethylationType.CpG, 1, 1),
            (6, true, MethylationType.CpG, 0, 1),
        }));
    }

    // Reads partly outside the reference: bases left of 0 / right of the end are ignored, no overflow for huge starts.
    [Test]
    public void CalculateMethylationFromBisulfite_ReadsOutsideReference_Ignored()
    {
        var sites = EpigeneticsAnalyzer.CalculateMethylationFromBisulfite(
            "ACGTACGT",
            new[]
            {
                new BisulfiteRead("NNC", -1),            // base 2 → ref index 1 (C of CpG) = methylated
                new BisulfiteRead("CCCC", int.MaxValue), // entirely beyond the reference
                new BisulfiteRead("CCCC", int.MinValue), // entirely before it
                new BisulfiteRead("", 3),
            }).ToList();

        Assert.That(sites.Select(Key), Is.EqualTo(new[] { (1, false, MethylationType.CpG, 1, 1) }));
    }

    // U+017F (LATIN SMALL LETTER LONG S) upper-cases to 'S' under the invariant culture; the library folds ASCII only.
    // The reported context must show the reference base, not an invented 'S' (campaign request EPIGEN-METHYL-001).
    [Test]
    public void CalculateMethylationFromBisulfite_NonAsciiReferenceBase_NotFolded()
    {
        var sites = EpigeneticsAnalyzer.CalculateMethylationFromBisulfite(
            "ACG\u017f", new[] { ("C", 1) }).ToList();

        Assert.That(sites, Has.Count.EqualTo(1));
        Assert.That(sites[0].Context, Is.EqualTo("CG\u017f"), "ASCII-only case folding (SequenceCase.ToUpperAscii)");
    }

    // Case-insensitive reference and reads (ASCII).
    [Test]
    public void CalculateMethylationFromBisulfite_LowerCaseInputs_AreFolded()
    {
        var sites = EpigeneticsAnalyzer.CalculateMethylationFromBisulfite("acgt", new[] { ("c", 1), ("t", 1) }).ToList();
        Assert.That(sites.Select(Key), Is.EqualTo(new[] { (1, false, MethylationType.CpG, 1, 2) }));
        Assert.That(sites[0].Context, Is.EqualTo("CGT"));
    }

    // Argument contract: null reads / a null read sequence throw eagerly (not only when the result is enumerated).
    [Test]
    public void CalculateMethylationFromBisulfite_NullArguments_ThrowEagerly()
    {
        Assert.Throws<ArgumentNullException>(() =>
            EpigeneticsAnalyzer.CalculateMethylationFromBisulfite("ACGT", (IEnumerable<(string, int)>)null!));
        Assert.Throws<ArgumentNullException>(() =>
            EpigeneticsAnalyzer.CalculateMethylationFromBisulfite("ACGT", (IEnumerable<BisulfiteRead>)null!));
        Assert.Throws<ArgumentException>(() =>
            EpigeneticsAnalyzer.CalculateMethylationFromBisulfite("ACGT", new[] { new BisulfiteRead(null!, 0) }));
        Assert.Throws<ArgumentException>(() =>
            EpigeneticsAnalyzer.CalculateMethylationFromBisulfite("ACGT", new[] { ((string)null!, 0) }));
        Assert.That(EpigeneticsAnalyzer.CalculateMethylationFromBisulfite("", new[] { ("C", 0) }), Is.Empty);
        Assert.That(EpigeneticsAnalyzer.CalculateMethylationFromBisulfite(null!, new[] { ("C", 0) }), Is.Empty);
    }

    #endregion

    #region Symmetric pairing of the two strands is consistent with Bismark

    // CpG pairs top C@i with bottom C opposite G@i+1; CHG (CAG/CTG) pairs top C@i with bottom C opposite G@i+2 (for CCG the
    // opposite strand reads CGG, a CpG) — checked on the Bismark CT/GA classification of the 400-sequence context corpus
    // (top call at index i, bottom call at genomic k+2).
    [Test]
    public void SymmetricContexts_PairAtPlusOneAndPlusTwo_InBismarkCorpus()
    {
        int cpg = 0, chg = 0;
        foreach (var row in LoadRows("bismark_context_oracle.tsv"))
        {
            string top = row[1], bottom = row[2];
            int calls = top.Length; // = L − 2: genomic index i ↔ top[i]; genomic index k + 2 ↔ bottom[k]
            for (int i = 0; i < calls; i++)
            {
                if (top[i] == 'X')
                {
                    // CAG/CTG: the opposite strand reads CTG/CAG (CHG). CCG: the opposite strand reads CGG, a CpG.
                    char expectedBottom = row[0][i + 1] == 'C' ? 'Z' : 'X';
                    Assert.That(bottom[i], Is.EqualTo(expectedBottom), $"top CHG C@{i} pairs with the bottom cytosine opposite G@{i + 2} ({row[0]})");
                    if (expectedBottom == 'X') chg++;
                }
                if (top[i] == 'Z' && i >= 1)
                {
                    Assert.That(bottom[i - 1], Is.EqualTo('Z'), $"CpG top C@{i} pairs with the bottom cytosine opposite G@{i + 1} ({row[0]})");
                    cpg++;
                }
            }
        }
        Assert.That(cpg, Is.GreaterThan(100));
        Assert.That(chg, Is.GreaterThan(100));
    }

    #endregion

    #region Non-conversion rate

    // methylpy calculate_non_conversion_rate (run verbatim): Σ mc / Σ total over the control chromosome or region.
    [Test]
    public void EstimateNonConversionRate_EqualsMethylpyOracle()
    {
        var rows = LoadRows("methylpy_non_conversion_oracle.tsv");
        Assert.That(rows, Has.Count.EqualTo(10));
        foreach (var row in rows)
        {
            double expected = double.Parse(row[0], CultureInfo.InvariantCulture);
            var sites = row[1].Split(';').Select((t, i) =>
            {
                var f = t.Split(':');
                int m = int.Parse(f[0], CultureInfo.InvariantCulture), n = int.Parse(f[1], CultureInfo.InvariantCulture);
                return new MethylationSite(i, MethylationType.CHH, "CTT", (double)m / n, n);
            }).ToList();

            Assert.That(EpigeneticsAnalyzer.EstimateNonConversionRate(sites), Is.EqualTo(expected).Within(1e-15));
        }
    }

    [Test]
    public void EstimateNonConversionRate_NoCoverageOrBadSite_Throws()
    {
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.EstimateNonConversionRate(Array.Empty<MethylationSite>()));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.EstimateNonConversionRate(
            new[] { new MethylationSite(1, MethylationType.CpG, "CG", 0.0, 0) }));
        Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.EstimateNonConversionRate((IEnumerable<MethylationSite>)null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.EstimateNonConversionRate(
            new[] { new MethylationSite(1, MethylationType.CpG, "CG", 1.5, 3) }));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.EstimateNonConversionRate("", Array.Empty<BisulfiteRead>()));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.EstimateNonConversionRate("AAAA", Array.Empty<BisulfiteRead>()));
    }

    // From control reads: every informative call of every context and both strands. ACAGCTTA with the read of the example above:
    // top C@1 (T) + C@4 (C) → 1 of 2; add a bottom read showing G kept at the CHG-opposite G@3 → 2 of 3.
    [Test]
    public void EstimateNonConversionRate_FromReads_PoolsContextsAndStrands()
    {
        double rate = EpigeneticsAnalyzer.EstimateNonConversionRate(
            "ACAGCTTA",
            new[] { new BisulfiteRead("ATAGCTTA", 0), new BisulfiteRead("ACAGCTTA", 0, ReverseStrand: true) });
        Assert.That(rate, Is.EqualTo(2.0 / 3.0).Within(1e-15));

        double cpgOnly = EpigeneticsAnalyzer.EstimateNonConversionRate(
            "ACGTACGT", new[] { new BisulfiteRead("ACGTATGT", 0) }, OnlyCpG);
        Assert.That(cpgOnly, Is.EqualTo(0.5).Within(1e-15));
    }

    // End to end: simulate an unmethylated control with incomplete conversion, estimate the rate back. The estimate equals the
    // true escape fraction of the simulation exactly (it is a count ratio) and lies in the binomial 99.99 % band of the rate.
    [Test]
    public void EstimateNonConversionRate_RecoversSimulatedIncompleteConversion()
    {
        var rng = new Random(20260601);
        string control = new string(Enumerable.Range(0, 12000).Select(_ => "ACGTCG"[rng.Next(6)]).ToArray());
        var classified = EpigeneticsAnalyzer.FindMethylationSites(control, includeReverseStrand: true).ToList();

        const double rate = 0.02;
        string top = EpigeneticsAnalyzer.SimulateBisulfiteConversion(control, null, rate, seed: 11);
        string bottom = EpigeneticsAnalyzer.SimulateBisulfiteConversion(control, null, rate, seed: 12, reverseStrand: true);

        int escaped = classified.Count(s => s.ReverseStrand ? bottom[s.Position] == 'G' : top[s.Position] == 'C');
        double estimate = EpigeneticsAnalyzer.EstimateNonConversionRate(
            control, new[] { new BisulfiteRead(top, 0), new BisulfiteRead(bottom, 0, ReverseStrand: true) });

        Assert.That(estimate, Is.EqualTo((double)escaped / classified.Count).Within(1e-15));
        // scipy.stats.binom.ppf([5e-5, 0.99995], n, 0.02) / n = [0.01386, 0.02686] at n = 7000 (the widest band for n >= 7000)
        Assert.That(classified.Count, Is.GreaterThan(7000));
        Assert.That(estimate, Is.InRange(0.0138, 0.0269), "99.99 % binomial band of a 2 % background over > 7000 cytosines");
    }

    // Schultz 2012: the estimated non-conversion rate can be subtracted from the mean or weighted levels.
    [Test]
    public void SubtractNonConversionRate_SubtractsFromEveryLevelAndClampsAtZero()
    {
        var profile = new MethylationProfile(0.40, 0.50, 0.03, 0.0, 7, 3, new List<(int, double)> { (1, 0.5) });
        var corrected = EpigeneticsAnalyzer.SubtractNonConversionRate(profile, 0.05);

        Assert.Multiple(() =>
        {
            Assert.That(corrected.GlobalMethylation, Is.EqualTo(0.35).Within(1e-15));
            Assert.That(corrected.CpGMethylation, Is.EqualTo(0.45).Within(1e-15));
            Assert.That(corrected.CHGMethylation, Is.EqualTo(0.0), "0.03 − 0.05 clamps at 0");
            Assert.That(corrected.CHHMethylation, Is.EqualTo(0.0));
            Assert.That(corrected.TotalCpGSites, Is.EqualTo(7));
            Assert.That(corrected.MethylationByPosition, Is.EqualTo(profile.MethylationByPosition), "per-site levels are untouched");
        });
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.SubtractNonConversionRate(profile, -0.01));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.SubtractNonConversionRate(profile, double.NaN));
    }

    #endregion

    #region Merging the strands — Bismark coverage2cytosine --merge_CpG oracle

    // Bismark coverage2cytosine --merge_CpG [--discordance D]: pooled counts of top C and bottom C of every CpG, unpaired
    // strands kept, empty units dropped, discordant pairs held back.
    [Test]
    public void MergeStrands_Cpg_EqualsBismarkMergeCpGOracle()
    {
        var rows = LoadRows("bismark_merge_oracle.tsv");
        Assert.That(rows, Has.Count.EqualTo(60));

        int discordantTotal = 0;
        foreach (var row in rows)
        {
            int disco = int.Parse(row[1], CultureInfo.InvariantCulture);
            var sites = row[2].Split(';').Select(t =>
            {
                var f = t.Split(':');
                int pos = int.Parse(f[0], CultureInfo.InvariantCulture);
                int m = int.Parse(f[2], CultureInfo.InvariantCulture), u = int.Parse(f[3], CultureInfo.InvariantCulture);
                return new MethylationSite(pos, MethylationType.CpG, "CG", m + u == 0 ? 0.0 : (double)m / (m + u), m + u, ReverseStrand: f[1] == "R");
            }).ToList();

            var merged = EpigeneticsAnalyzer.MergeStrands(sites, false, disco < 0 ? (double?)null : disco / 100.0, out var discordant);

            var expected = row[3].Split(';', StringSplitOptions.RemoveEmptyEntries).Select(t =>
            {
                var f = t.Split(':');
                return (Position: int.Parse(f[0], CultureInfo.InvariantCulture), Methylated: int.Parse(f[1], CultureInfo.InvariantCulture),
                        Coverage: int.Parse(f[1], CultureInfo.InvariantCulture) + int.Parse(f[2], CultureInfo.InvariantCulture));
            }).ToList();
            var actual = merged.Select(s => (s.Position, (int)Math.Round(s.MethylationLevel * s.Coverage), s.Coverage)).ToList();

            Assert.That(actual, Is.EqualTo(expected), $"genome {row[0]} discordance {disco}");
            Assert.That(merged.All(s => !s.ReverseStrand && s.Type == MethylationType.CpG && s.Context == "CG"), Is.True);

            var expectedDiscordant = row[4].Split(';', StringSplitOptions.RemoveEmptyEntries).Select(x => int.Parse(x, CultureInfo.InvariantCulture)).ToList();
            Assert.That(discordant.Select(d => d.Top.Position).OrderBy(p => p), Is.EqualTo(expectedDiscordant.OrderBy(p => p)));
            Assert.That(discordant.All(d => d.Bottom.Position == d.Top.Position + 1 && !d.Top.ReverseStrand && d.Bottom.ReverseStrand), Is.True);
            discordantTotal += expectedDiscordant.Count;
        }
        Assert.That(discordantTotal, Is.GreaterThan(10), "the oracle exercises the discordance filter");
    }

    // Worked example: top 2/2 methylated, bottom 2/4 → pooled 4/6; CHG pairing is off by default and an option.
    [Test]
    public void MergeStrands_WorkedExample_PoolsReadCounts()
    {
        var cpgTop = new MethylationSite(1, MethylationType.CpG, "CGT", 1.0, 2);
        var cpgBottom = new MethylationSite(2, MethylationType.CpG, "CGT", 0.5, 4, ReverseStrand: true);

        var merged = EpigeneticsAnalyzer.MergeStrands(new[] { cpgBottom, cpgTop });
        Assert.That(merged, Is.EqualTo(new[] { new MethylationSite(1, MethylationType.CpG, "CG", 4.0 / 6.0, 6) }));

        // 100 % vs 50 %: discordant at 0.3 (strict >), merged at 0.5 (equal is not discordant).
        var held = EpigeneticsAnalyzer.MergeStrands(new[] { cpgTop, cpgBottom }, false, 0.3, out var pairs);
        Assert.That(held, Is.Empty);
        Assert.That(pairs, Is.EqualTo(new[] { (cpgTop, cpgBottom) }));
        Assert.That(EpigeneticsAnalyzer.MergeStrands(new[] { cpgTop, cpgBottom }, false, 0.5), Has.Count.EqualTo(1));
    }

    [Test]
    public void MergeStrands_ChgOptionPairsPlusTwo_AndOtherSitesPassThrough()
    {
        var chgTop = new MethylationSite(1, MethylationType.CHG, "CAG", 1.0, 1);
        var chgBottom = new MethylationSite(3, MethylationType.CHG, "CTG", 0.0, 3, ReverseStrand: true);
        var chh = new MethylationSite(4, MethylationType.CHH, "CTT", 0.5, 2);

        var off = EpigeneticsAnalyzer.MergeStrands(new[] { chh, chgBottom, chgTop });
        Assert.That(off, Is.EqualTo(new[] { chgTop, chgBottom, chh }), "CHG pairing is opt-in; CHH is asymmetric and never paired");

        var on = EpigeneticsAnalyzer.MergeStrands(new[] { chh, chgBottom, chgTop }, includeChg: true);
        Assert.That(on, Is.EqualTo(new[] { new MethylationSite(1, MethylationType.CHG, "CAG", 0.25, 4), chh }));

        // bottom strand alone: its context is reverse-complemented back to the top-strand trinucleotide
        var only = EpigeneticsAnalyzer.MergeStrands(new[] { chgBottom }, includeChg: true);
        Assert.That(only, Is.EqualTo(new[] { new MethylationSite(1, MethylationType.CHG, "CAG", 0.0, 3) }));
    }

    [Test]
    public void MergeStrands_InvalidArguments_Throw()
    {
        Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.MergeStrands(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.MergeStrands(Array.Empty<MethylationSite>(), false, 1.5));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.MergeStrands(Array.Empty<MethylationSite>(), false, double.NaN));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.MergeStrands(
            new[] { new MethylationSite(1, MethylationType.CpG, "CG", 2.0, 3) }));
        Assert.That(EpigeneticsAnalyzer.MergeStrands(Array.Empty<MethylationSite>()), Is.Empty);
    }

    #endregion

    #region Simulation — bottom strand, incomplete conversion, seeding contract

    // Bottom strand: forward G → A (Bismark GA read of the converted bottom strand); protected index = forward index of the G.
    [Test]
    public void Simulate_BottomStrand_ConvertsForwardGToA()
    {
        Assert.Multiple(() =>
        {
            Assert.That(EpigeneticsAnalyzer.SimulateBisulfiteConversion("ACGTCGAA", null, reverseStrand: true), Is.EqualTo("ACATCAAA"));
            Assert.That(EpigeneticsAnalyzer.SimulateBisulfiteConversion("ACGTCGAA", new HashSet<int> { 2 }, reverseStrand: true), Is.EqualTo("ACGTCAAA"));
            Assert.That(EpigeneticsAnalyzer.SimulateBisulfiteConversion("acgtCG", null, reverseStrand: true), Is.EqualTo("acatCA"), "case preserved");
            Assert.That(EpigeneticsAnalyzer.SimulateBisulfiteConversion("ACGT", null, reverseStrand: false), Is.EqualTo("ATGT"));
            Assert.That(EpigeneticsAnalyzer.SimulateBisulfiteConversion("", null, true), Is.EqualTo(""));
            Assert.That(EpigeneticsAnalyzer.SimulateBisulfiteConversion(null!, null, true), Is.EqualTo(""));
        });
    }

    // Strand symmetry: converting the bottom strand of s equals reverse-complementing the top-strand conversion of revcomp(s),
    // with protected indices mirrored (p → L−1−p).
    [Test]
    public void Simulate_BottomStrand_IsReverseComplementOfTopStrandConversion()
    {
        var rng = new Random(5);
        for (int t = 0; t < 200; t++)
        {
            string s = new string(Enumerable.Range(0, rng.Next(1, 60)).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
            var protectedSet = Enumerable.Range(0, s.Length).Where(_ => rng.NextDouble() < 0.4).ToHashSet();

            string bottom = EpigeneticsAnalyzer.SimulateBisulfiteConversion(s, protectedSet, reverseStrand: true);

            string rc = SequenceExtensions.ReverseComplementAcgt(s);
            var mirrored = protectedSet.Select(p => s.Length - 1 - p).ToHashSet();
            string viaTop = SequenceExtensions.ReverseComplementAcgt(EpigeneticsAnalyzer.SimulateBisulfiteConversion(rc, mirrored));
            // The bottom-strand conversion shown on the forward strand is the forward-orientation image: G→A where the top-strand
            // conversion of revcomp turns C→T, i.e. the complement of T is A.
            Assert.That(bottom, Is.EqualTo(viaTop), s);
        }
    }

    // Determinism contract: one NextDouble per unprotected cytosine in index order; escape iff u < rate.
    [TestCase(1, 0.3, false)]
    [TestCase(7, 0.05, false)]
    [TestCase(2026, 0.5, true)]
    public void Simulate_SeededContract_OneDrawPerUnprotectedCytosine(int seed, double rate, bool reverse)
    {
        string s = "ACGTCCGGAcgtccggTTCCGGAACGCGCGTAGCTAGCTCCGGA";
        var protectedSet = new HashSet<int> { 1, 5, 9, 21 };
        char target = reverse ? 'G' : 'C';

        var rng = new Random(seed);
        var expected = s.ToCharArray();
        for (int i = 0; i < s.Length; i++)
        {
            char c = char.ToUpperInvariant(s[i]);
            if (c != target || protectedSet.Contains(i)) continue;
            if (rng.NextDouble() < rate) continue;
            expected[i] = char.IsUpper(s[i]) ? (reverse ? 'A' : 'T') : (reverse ? 'a' : 't');
        }

        string actual = EpigeneticsAnalyzer.SimulateBisulfiteConversion(s, protectedSet, rate, seed, reverse);
        Assert.That(actual, Is.EqualTo(new string(expected)));

        // the Random overload consumes the same stream, and the stream is left after exactly the draws
        var shared = new Random(seed);
        Assert.That(EpigeneticsAnalyzer.SimulateBisulfiteConversion(s, protectedSet, rate, shared, reverse), Is.EqualTo(actual));
        Assert.That(EpigeneticsAnalyzer.SimulateBisulfiteConversion(s, protectedSet, rate, seed, reverse), Is.EqualTo(actual), "repeatable");
    }

    [Test]
    public void Simulate_Rates_ZeroIsDeterministicConversion_OneConvertsNothing_AndEscapesGrowWithRate()
    {
        string s = string.Concat(Enumerable.Repeat("ACGTTCCG", 50));
        var protectedSet = Enumerable.Range(0, s.Length).Where(i => i % 7 == 1).ToHashSet();

        Assert.That(EpigeneticsAnalyzer.SimulateBisulfiteConversion(s, protectedSet, 0.0, seed: 3),
            Is.EqualTo(EpigeneticsAnalyzer.SimulateBisulfiteConversion(s, protectedSet)));
        Assert.That(EpigeneticsAnalyzer.SimulateBisulfiteConversion(s, protectedSet, 1.0, seed: 3), Is.EqualTo(s),
            "every cytosine escapes (protected ones are cytosines anyway)");

        // monotone in the rate for a fixed seed: escapes(rate1) ⊆ escapes(rate2) for rate1 < rate2
        var previous = new HashSet<int>();
        foreach (double rate in new[] { 0.0, 0.1, 0.3, 0.6, 0.9, 1.0 })
        {
            string r = EpigeneticsAnalyzer.SimulateBisulfiteConversion(s, null, rate, seed: 99);
            var escaped = Enumerable.Range(0, s.Length).Where(i => s[i] == 'C' && r[i] == 'C').ToHashSet();
            Assert.That(previous.IsSubsetOf(escaped), Is.True, $"rate {rate}");
            previous = escaped;
        }
    }

    // scipy.stats.binom.ppf([5e-5, 0.99995], 20000, p): p = 0.01 → [148, 257]; p = 0.1 → [1837, 2167].
    [TestCase(0.01, 148, 257)]
    [TestCase(0.1, 1837, 2167)]
    public void Simulate_EmpiricalEscapeCount_IsWithinBinomialBand(double rate, int low, int high)
    {
        string converted = EpigeneticsAnalyzer.SimulateBisulfiteConversion(new string('C', 20000), null, rate, seed: 12345);
        int escaped = converted.Count(c => c == 'C');
        Assert.That(escaped, Is.InRange(low, high));
        Assert.That(converted.All(c => c is 'C' or 'T'), Is.True);
    }

    [Test]
    public void Simulate_InvalidRateOrRandom_Throws()
    {
        foreach (double bad in new[] { -0.01, 1.01, double.NaN, double.PositiveInfinity })
            Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.SimulateBisulfiteConversion("ACGT", null, bad, seed: 1));
        Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.SimulateBisulfiteConversion("ACGT", null, 0.1, (Random)null!));
    }

    // INV-01..03 hold for every strand / rate: only an unprotected target base changes, and only to its converted base.
    [Test]
    public void Simulate_Invariants_HoldForBothStrandsAndAnyRate()
    {
        var rng = new Random(77);
        for (int t = 0; t < 300; t++)
        {
            string s = new string(Enumerable.Range(0, rng.Next(0, 80)).Select(_ => "ACGTacgtN"[rng.Next(9)]).ToArray());
            var protectedSet = Enumerable.Range(0, s.Length + 3).Where(_ => rng.NextDouble() < 0.3).ToHashSet();
            bool reverse = rng.Next(2) == 0;
            double rate = rng.NextDouble();

            string r = EpigeneticsAnalyzer.SimulateBisulfiteConversion(s, protectedSet, rate, rng.Next(), reverse);

            Assert.That(r, Has.Length.EqualTo(s.Length));
            for (int i = 0; i < s.Length; i++)
            {
                char target = reverse ? 'G' : 'C';
                bool isTarget = char.ToUpperInvariant(s[i]) == target;
                if (!isTarget || protectedSet.Contains(i))
                    Assert.That(r[i], Is.EqualTo(s[i]));
                else
                {
                    char converted = char.IsUpper(s[i]) ? (reverse ? 'A' : 'T') : (reverse ? 'a' : 't');
                    Assert.That(r[i], Is.AnyOf(s[i], converted));
                }
            }
        }
    }

    // Full round trip: simulate a methylome read on both strands (no incomplete conversion), call it back — levels equal the truth.
    [Test]
    public void SimulateThenCall_RecoversTheMethylationState()
    {
        string reference = "TTCGATCCAGCTAGCCGTACAGGCTTCGA";
        var sites = EpigeneticsAnalyzer.FindMethylationSites(reference, includeReverseStrand: true).ToList();
        var methylatedTop = sites.Where(s => !s.ReverseStrand && s.Position % 2 == 0).Select(s => s.Position).ToHashSet();
        var methylatedBottom = sites.Where(s => s.ReverseStrand && s.Position % 3 == 0).Select(s => s.Position).ToHashSet();

        var reads = new[]
        {
            new BisulfiteRead(EpigeneticsAnalyzer.SimulateBisulfiteConversion(reference, methylatedTop), 0),
            new BisulfiteRead(EpigeneticsAnalyzer.SimulateBisulfiteConversion(reference, methylatedBottom, reverseStrand: true), 0, ReverseStrand: true),
        };

        var called = EpigeneticsAnalyzer.CalculateMethylationFromBisulfite(reference, reads).ToList();

        Assert.That(called.Select(c => (c.Position, c.ReverseStrand)), Is.EqualTo(sites.Select(s => (s.Position, s.ReverseStrand))));
        foreach (var c in called)
        {
            bool truth = c.ReverseStrand ? methylatedBottom.Contains(c.Position) : methylatedTop.Contains(c.Position);
            Assert.That(c.MethylationLevel, Is.EqualTo(truth ? 1.0 : 0.0), $"{c.Position}{(c.ReverseStrand ? "R" : "F")}");
            Assert.That(c.Coverage, Is.EqualTo(1));
        }
    }

    #endregion
}
