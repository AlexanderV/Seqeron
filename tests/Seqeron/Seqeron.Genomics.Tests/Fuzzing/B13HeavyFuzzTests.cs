using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.Phylogenetics;
using static Seqeron.Genomics.Annotation.MiRnaAnalyzer;

namespace Seqeron.Genomics.Tests;

/// <summary>Deterministic generators shared by the B13 heavy-tier classes (Fuzzing / Properties / Metamorphic).</summary>
internal static class B13HeavyData
{
    // hsa-mir-21 stem-loop (miRBase MI0000077), 72 nt: a real pre-miRNA.
    public const string PreMir21 = "UGUCGGGUAGCUUAUCAGACUGAUGUUGACUGUUGAAUCUCAUGGCAACACCAGUCGAUGGGCUGUCUGACA";
    // hsa-mir-21 pri-miRNA with 5'/3' flanks (miRBase MI0000077 context), 120 nt; contains PreMir21.
    public const string PriMir21 = "CAUCGUGACAUCUCCAUGGCUGUACCACCUUGUCGGGUAGCUUAUCAGACUGAUGUUGACUGUUGAAUCUCAUGGCAACACCAGUCGAUGGGCUGUCUGACAUUUUGGUAUCUUUCAUCUGACCAUCCAUAU";
    // hsa-let-7a-5p mature (miRBase MIMAT0000062), 22 nt, RNA and DNA spelling.
    public const string Let7a = "UGAGGUAGUAGGUUGUAUAGUU";
    public const string Let7aDna = "TGAGGTAGTAGGTTGTATAGTT";
    public const string Let7aSeed = "GAGGUAG";
    // hsa-miR-21-5p mature (miRBase MIMAT0000076), 22 nt; seed AGCUUAU.
    public const string MiR21_5p = "UAGCUUAUCAGACUGAUGUUGA";

    public static string Rna(Random r, int min, int max, string alphabet = "ACGU")
    {
        int n = r.Next(min, max + 1);
        var c = new char[n];
        for (int i = 0; i < n; i++) c[i] = alphabet[r.Next(alphabet.Length)];
        return new string(c);
    }

    /// <summary>Seeded random ACGU string (shared by the MiRNA fuzz classes).</summary>
    public static string RandomRna(int length, int seed)
    {
        const string bases = "ACGU";
        var rng = new Random(seed);
        var chars = new char[length];
        for (int i = 0; i < length; i++)
            chars[i] = bases[rng.Next(bases.Length)];
        return new string(chars);
    }

    /// <summary>Strict Watson-Crick reverse complement of an RNA string (canonical <c>SequenceExtensions</c> complement).</summary>
    public static string ReverseComplement(string rna) =>
        new(Complement(rna).Reverse().ToArray());

    public static string ToDna(string rna) => rna.Replace('U', 'T').Replace('u', 't');

    public static string MixCase(Random r, string s) =>
        new(s.Select(ch => r.Next(2) == 0 ? char.ToLowerInvariant(ch) : ch).ToArray());

    public static string Complement(string rna) =>
        new(rna.Select(Seqeron.Genomics.Core.SequenceExtensions.GetRnaComplementBase).ToArray());

    public static bool WatsonCrick(char a, char b) =>
        (a, b) is ('A', 'U') or ('U', 'A') or ('G', 'C') or ('C', 'G');

    public static bool CanonicalOrWobble(char a, char b) =>
        WatsonCrick(a, b) || (a, b) is ('G', 'U') or ('U', 'G');

    /// <summary>Leaf species identifiers of the bundled TargetScan 7.0 generic tree.</summary>
    public static IReadOnlyList<string> TreeSpecies() =>
        PhylogeneticAnalyzer.GetLeaves(GetTargetScanGenericTree()).Select(l => l.Name!).ToList();

    /// <summary>
    /// Multi-species gapped 3'UTR alignment with planted 8mer / 7mer-m8 sites of <paramref name="seed"/>; every species is a
    /// mutated / gapped copy of one base row. Species keys are TargetScan species ids (reference "9606" first).
    /// </summary>
    public static Dictionary<string, string> Alignment(Random r, string seed, int speciesCount, int length = 90)
    {
        string rc = ReverseComplement(seed);        // 7mer-m8 site = reverse complement of the seed
        var chars = Rna(r, length, length).ToCharArray();
        string site8 = rc + "A";
        if (length >= 70)
            for (int i = 0; i < site8.Length; i++) { chars[30 + i] = site8[i]; if (i < rc.Length) chars[60 + i] = rc[i]; }
        string baseRow = new(chars);
        var species = new[] { "9606" }.Concat(TreeSpecies().Where(s => s != "9606").OrderBy(_ => r.Next()).Take(speciesCount - 1)).ToList();
        var aln = new Dictionary<string, string>();
        foreach (var sp in species)
        {
            var row = baseRow.ToCharArray();
            for (int i = 0; i < row.Length; i++)
            {
                bool planted = i is >= 30 and < 38 || i is >= 60 and < 67;
                double pMut = sp == "9606" ? 0.0 : planted ? 0.08 : 0.12;
                double x = r.NextDouble();
                if (x < pMut) row[i] = "ACGU"[r.Next(4)];
                else if (x < pMut + 0.04 && i > 20 && !planted) row[i] = '-';
            }
            aln[sp] = new string(row);
        }
        return aln;
    }
}

/// <summary>
/// Heavy-tier fuzz tests for the B13 (MiRNA) behaviour introduced in review rounds 2-4: the published MiPred / Triplet-SVM
/// classifiers, the Turner-2004 duplex fold, centered sites, the TargetScan 7 conservation pipeline, Randfold / dinucleotide
/// shuffle, MFEI validation and the MFE-default pre-miRNA scan. Every case asserts a documented outcome (result, null or the
/// documented argument exception) — never an undisciplined failure.
/// </summary>
[TestFixture]
[Category("Fuzzing")]
[Category("Annotation")]
public class B13HeavyFuzzTests
{
    private const string Junk = "ACGUTacgutNnX-*.() 01";

    [Test, CancelAfter(120_000)]
    public void MiPred_ArbitraryInput_NullOrWellFormedResult_NeverThrows()
    {
        var r = new Random(1301);
        for (int k = 0; k < 24; k++)
        {
            string s = k % 3 == 0 ? B13HeavyData.Rna(r, 0, 70, Junk) : B13HeavyData.Rna(r, 0, 70);
            MiPredResult? res = null;
            Assert.DoesNotThrow(() => res = ClassifyPreMiRnaMiPred(s, new Random(5), shuffleCount: 2), $"input '{s}'");
            if (res is null) continue;
            var m = res.Value;
            Assert.That(m.TreeCount, Is.EqualTo(1000));
            Assert.That(m.RealVotes, Is.InRange(0, m.TreeCount));
            Assert.That(m.IsPreMiRna, Is.EqualTo(m.Check.IsHairpinLike && m.RealVotes * 2 > m.TreeCount));
            if (!m.Check.IsHairpinLike) { Assert.That(m.Features, Is.Null); Assert.That(m.IsPreMiRna, Is.False); }
            else Assert.That(m.Features!.All(double.IsFinite));
        }
    }

    [Test]
    public void MiPred_ContractViolations_ThrowDocumentedExceptions()
    {
        Assert.Throws<ArgumentNullException>(() => ClassifyPreMiRnaMiPred(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => ClassifyPreMiRnaMiPred("GGGAAACCC", shuffleCount: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => ClassifyPreMiRnaMiPred("GGGAAACCC", shuffleCount: -3));
        Assert.Throws<ArgumentOutOfRangeException>(() => ClassifyPreMiRnaMiPred("GGGAAACCC", minLoopSize: -1));
        Assert.That(ClassifyPreMiRnaMiPred(""), Is.Null);
        Assert.That(ClassifyPreMiRnaMiPred("123 -*"), Is.Null, "nothing remains after the package clean-up");
    }

    [Test, CancelAfter(120_000)]
    public void TripletSvm_ArbitraryInput_ListOfWellFormedResults_NeverThrows()
    {
        var r = new Random(1302);
        for (int k = 0; k < 25; k++)
        {
            string s = k % 4 == 0 ? B13HeavyData.Rna(r, 0, 70, Junk) : B13HeavyData.Rna(r, 20, 80);
            IReadOnlyList<TripletSvmResult>? res = null;
            Assert.DoesNotThrow(() => res = ClassifyPreMiRnaTripletSvm(s, minBasePairs: r.Next(1, 8)), $"input '{s}'");
            foreach (var t in res!)
            {
                Assert.That(t.Features.Length, Is.EqualTo(TripletSvmFeatureCount));
                Assert.That(t.Features.Sum(), Is.EqualTo(1.0).Within(1e-9), "frequencies normalised to sum 1");
                Assert.That(t.Features.All(v => v >= 0 && double.IsFinite(v)));
                Assert.That(double.IsFinite(t.DecisionValue));
                Assert.That(t.IsPreMiRna, Is.EqualTo(t.DecisionValue > 0));
                Assert.That(t.Start, Is.InRange(1, t.End));
            }
        }
    }

    [Test]
    public void TripletSvm_ArgumentContract_F44()
    {
        foreach (int bad in new[] { 0, -1, int.MinValue })
            Assert.Throws<ArgumentOutOfRangeException>(() => ClassifyPreMiRnaTripletSvm("GGGGAAAACCCC", minBasePairs: bad));
        Assert.Throws<ArgumentOutOfRangeException>(() => ClassifyPreMiRnaTripletSvm("GGGGAAAACCCC", minLoopSize: -1));
        Assert.Throws<ArgumentNullException>(() => ClassifyPreMiRnaTripletSvm(null!));
        Assert.Throws<ArgumentException>(() => ClassifyPreMiRnaTripletSvm("GGGGAAAACCCC", "(((...)))"), "structure of another length");
        Assert.Throws<ArgumentException>(() => ClassifyPreMiRnaTripletSvm("GGGGAAAACCCC", "((((....[]))"), "structure with foreign characters");
        Assert.That(ClassifyPreMiRnaTripletSvm("GGGGNAAACCCC"), Is.Empty, "non-ACGU query is dropped like the package step 1");
    }

    [Test, CancelAfter(120_000)]
    public void FoldMiRnaDuplex_RandomRna_NullOrValidDuplex_NeverThrows()
    {
        var r = new Random(1303);
        for (int k = 0; k < 30; k++)
        {
            string m = B13HeavyData.Rna(r, 0, 24), t = B13HeavyData.Rna(r, 0, 60);
            MiRnaDuplexStructure? d = null;
            Assert.DoesNotThrow(() => d = FoldMiRnaDuplex(m, t), $"{m} / {t}");
            if (d is null) continue;
            var v = d.Value;
            Assert.That(double.IsFinite(v.FreeEnergy));
            Assert.That(v.BasePairs, Is.Not.Empty);
            foreach (var (i, j) in v.BasePairs) Assert.That(B13HeavyData.CanonicalOrWobble(v.MiRnaSequence[i], v.TargetSequence[j]));
        }
        Assert.Throws<ArgumentOutOfRangeException>(() => FoldMiRnaDuplex("GGGG", "CCCC", -1));
        Assert.That(FoldMiRnaDuplex("", "CCCC"), Is.Null);
        Assert.That(FoldMiRnaDuplex("AAAA", "AAAA"), Is.Null, "no base pair possible");
    }

    [Test]
    public void FindCenteredSites_ArbitraryInput_CoordinatesInside_NeverThrows()
    {
        var r = new Random(1304);
        for (int k = 0; k < 200; k++)
        {
            string mrna = B13HeavyData.Rna(r, 0, 80, k % 3 == 0 ? Junk : "ACGUT");
            string mirna = B13HeavyData.Rna(r, 0, 26, k % 5 == 0 ? Junk : "ACGU");
            List<TargetSite> sites = null!;
            Assert.DoesNotThrow(() => sites = FindCenteredSites(mrna, CreateMiRna("x", mirna.Length == 0 ? "A" : mirna)).ToList());
            foreach (var s in sites) Assert.That(s.Start >= 0 && s.Start <= s.End && s.End < mrna.Length);
        }
    }

    [Test, CancelAfter(120_000)]
    public void TargetScanConservation_RandomAlignments_WellFormedOrDocumentedException()
    {
        var r = new Random(1305);
        for (int k = 0; k < 12; k++)
        {
            var aln = B13HeavyData.Alignment(r, B13HeavyData.Let7aSeed, r.Next(1, 9), r.Next(20, 120));
            if (k % 4 == 0) aln["9606"] = aln["9606"].ToLowerInvariant();   // lower case = ORF-overlap flag
            TargetScanConservationResult res = null!;
            Assert.DoesNotThrow(() => res = ScoreTargetScanConservation(B13HeavyData.Let7a, aln));
            Assert.That(res.UtrBin.Bin, Is.InRange(1, 10));
            foreach (var s in res.Sites)
            {
                Assert.That(s.BranchLength >= 0 && double.IsFinite(s.BranchLength));
                if (s.Pct is double p) Assert.That(p, Is.InRange(0.0, 1.0));
            }
        }
        Assert.Throws<ArgumentNullException>(() => FindTargetScanSiteGroups(B13HeavyData.Let7a, null!));
        Assert.Throws<ArgumentException>(() => FindTargetScanSiteGroups("GAG", new Dictionary<string, string>()));
        Assert.Throws<ArgumentOutOfRangeException>(() => ScoreTargetScanConservation(B13HeavyData.Let7a, new Dictionary<string, string> { ["9606"] = "ACGU" }, utrBin: 11));
        Assert.Throws<ArgumentException>(() => AssignTargetScanUtrBin(new Dictionary<string, string> { ["10090"] = "ACGU" }), "reference species row missing");
    }

    [Test, CancelAfter(120_000)]
    public void GrimsonAndTaSps_ArbitraryInput_NeverThrows()
    {
        var r = new Random(1306);
        for (int k = 0; k < 300; k++)
        {
            string mrna = B13HeavyData.Rna(r, 0, 80, k % 3 == 0 ? Junk : "ACGU");
            string mirna = B13HeavyData.Rna(r, 0, 24, k % 3 == 0 ? Junk : "ACGU");
            int a = r.Next(-5, 90), b = r.Next(-5, 90);
            var type = (TargetSiteType)r.Next(0, 6);
            GrimsonContextScore? g = null;
            Assert.DoesNotThrow(() => g = ScoreTargetSiteGrimson(mrna, mirna, a, b, type));
            if (g is { } gv)
            {
                Assert.That(gv.LocalAuFraction, Is.InRange(0.0, 1.0));
                Assert.That(double.IsFinite(gv.ThreePrimePairingContribution) && double.IsFinite(gv.PositionContribution));
            }
            Assert.DoesNotThrow(() => TryGetTargetScanTaSps(mirna, type, out _, out _));
            Assert.DoesNotThrow(() => AnalyzeTargetContext(mrna, a, b));
        }
        Assert.Throws<ArgumentNullException>(() => TryGetTargetScanTaSps(null!, TargetSiteType.Seed8mer, out _, out _));
        Assert.Throws<ArgumentNullException>(() => ComputeTa3Utr(CreateMiRna("x", B13HeavyData.Let7a), null!));
    }

    [Test, CancelAfter(120_000)]
    public void ShuffleAndRandfold_ArbitraryInput_NeverThrows()
    {
        var r = new Random(1307);
        for (int k = 0; k < 300; k++)
        {
            string s = B13HeavyData.Rna(r, 0, 60, k % 2 == 0 ? Junk : "ACGUT");
            string sh = null!;
            Assert.DoesNotThrow(() => sh = DinucleotideShuffle(s, new Random(k)));
            Assert.That(sh.Length, Is.EqualTo(s.Length));
        }
        for (int k = 0; k < 8; k++)
        {
            string s = B13HeavyData.Rna(r, 0, 60);
            RandfoldResult? res = null;
            Assert.DoesNotThrow(() => res = CalculateRandfoldPValue(s, 3, new Random(k)));
            if (res is { } v) Assert.That(v.PValue, Is.InRange(1.0 / 4, 1.0));
            else Assert.That(s, Is.Empty);
        }
        Assert.Throws<ArgumentNullException>(() => DinucleotideShuffle("ACGU", null!));
        Assert.Throws<ArgumentNullException>(() => CalculateRandfoldPValue("ACGU", 3, null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateRandfoldPValue("ACGU", -1, new Random(1)));
    }

    [Test]
    public void CalculateMfeIndex_InvalidArguments_ThrowArgumentOutOfRange_ValidFinite()
    {
        foreach (double gc in new[] { 0.0, -1.0, 100.000001, 1e9, double.NaN, double.PositiveInfinity, double.NegativeInfinity })
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculateMfeIndex(-20, 60, gc), $"gc {gc}");
        foreach (double dg in new[] { double.NaN, double.PositiveInfinity, double.NegativeInfinity })
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculateMfeIndex(dg, 60, 50), $"dG {dg}");
        foreach (int len in new[] { 0, -1, int.MinValue })
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculateMfeIndex(-20, len, 50), $"len {len}");
        var r = new Random(1308);
        for (int k = 0; k < 500; k++)
        {
            double v = CalculateMfeIndex(-r.NextDouble() * 80, r.Next(1, 200), 1e-9 + r.NextDouble() * 100);
            Assert.That(double.IsFinite(v) && v >= 0);
        }
    }

    [Test, CancelAfter(180_000)]
    public void FindPreMiRnaHairpins_DefaultMfeMode_RandomRna_WellFormed_NeverThrows()
    {
        var r = new Random(1309);
        for (int k = 0; k < 6; k++)
        {
            string s = B13HeavyData.Rna(r, 55, 62, k % 3 == 0 ? "ACGUT" : "ACGU");
            List<PreMiRna> hp = null!;
            Assert.DoesNotThrow(() => hp = FindPreMiRnaHairpins(s, minHairpinLength: 55, maxHairpinLength: 58).ToList());
            foreach (var h in hp)
            {
                Assert.That(h.Start >= 0 && h.End < s.Length && h.End - h.Start + 1 is >= 55 and <= 58);
                Assert.That(h.FreeEnergy, Is.LessThanOrEqualTo(0.0));
                Assert.That(h.Structure.Count(c => c == '('), Is.EqualTo(h.Structure.Count(c => c == ')')));
            }
        }
        Assert.That(FindPreMiRnaHairpins("", 55).ToList(), Is.Empty);
        Assert.That(FindPreMiRnaHairpins(null!, 55).ToList(), Is.Empty);
        Assert.Throws<ArgumentOutOfRangeException>(() => FindPreMiRnaHairpins("ACGU", minHairpinLength: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindPreMiRnaHairpins("ACGU", matureLength: 0));
    }
}
