using Seqeron.Genomics.Infrastructure;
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

    /// <summary>
    /// A random stem-loop (stem 18-34 bp with a few point mutations, loop 4-12 nt) between random flanks: an input on
    /// which the pre-miRNA window scan accepts windows.
    /// </summary>
    public static string HairpinWithFlanks(Random r, int minFlank = 0, int maxFlank = 15)
    {
        string arm = Rna(r, 18, 34);
        var other = ReverseComplement(arm).ToCharArray();
        for (int m = r.Next(0, 4); m > 0; m--) other[r.Next(other.Length)] = "ACGU"[r.Next(4)];
        return Rna(r, minFlank, maxFlank) + arm + Rna(r, 4, 12) + new string(other) + Rna(r, minFlank, maxFlank);
    }

    private static readonly string[] NewickSpace = { " ", "\t", "\r", "\n", "\r\n", "  \n\t" };

    /// <summary>Joins Newick tokens with random blanks / tabs / CR / LF (or nothing) before, between and after them.</summary>
    public static string SpaceTokens(Random r, IEnumerable<string> tokens)
    {
        string Gap() => r.Next(2) == 0 ? "" : NewickSpace[r.Next(NewickSpace.Length)];
        return Gap() + string.Concat(tokens.Select(t => t + Gap()));
    }

    /// <summary>A Newick quoted label (Olsen quoted_label: <c>'…'</c>, a literal quote doubled).</summary>
    public static string Quote(string label) => "'" + label.Replace("'", "''") + "'";

    /// <summary>Token list of a random Newick tree: n-ary nodes, quoted / unquoted labels, branch lengths, optional root label.</summary>
    public static List<string> NewickTokens(Random r)
    {
        var tokens = new List<string>();
        int leaf = 0;
        string Label()
        {
            string id = "t" + leaf++;
            return r.Next(4) == 0 ? Quote(id + " (x):,;'y'[z]") : id + (r.Next(3) == 0 ? "_sp.-1" : "");
        }
        void Length()
        {
            if (r.Next(4) == 0) return;
            string[] forms = { "0", "1", "0.00499585", "12.5", "1e-3", "2.5E+1", "+0.25", ".5" };
            tokens.Add(":");
            tokens.Add(forms[r.Next(forms.Length)]);
        }
        void Node(int depth)
        {
            if (depth >= 4 || (depth > 0 && r.Next(3) == 0)) { tokens.Add(Label()); return; }
            tokens.Add("(");
            for (int c = 0, n = r.Next(2, 5); c < n; c++)
            {
                if (c > 0) tokens.Add(",");
                Node(depth + 1);
                Length();
            }
            tokens.Add(")");
            if (r.Next(3) == 0) tokens.Add(Label());
        }
        Node(0);
        Length();
        tokens.Add(";");
        return tokens;
    }

    /// <summary>Pre-order (depth, name, branch length, child count) signature of a parsed tree.</summary>
    public static List<(int Depth, string Name, double Length, int Children)> TreeSignature(PhylogeneticAnalyzer.PhyloNode root)
    {
        var list = new List<(int, string, double, int)>();
        void Walk(PhylogeneticAnalyzer.PhyloNode n, int depth)
        {
            list.Add((depth, n.Name, n.BranchLength, n.Children.Count));
            foreach (var c in n.Children) Walk(c, depth + 1);
        }
        Walk(root, 0);
        return list;
    }

    /// <summary>
    /// Random logistic-regression data: an explicit intercept column at <paramref name="intercept"/> (-1 = none), standard
    /// normal-ish features and a Bernoulli response from random true weights; both classes are present.
    /// </summary>
    public static (double[,] X, double[] Y) LogisticData(Random r, int n, int p, int intercept = 0)
    {
        var x = new double[n, p];
        var y = new double[n];
        var truth = Enumerable.Range(0, p).Select(_ => r.NextDouble() * 3 - 1.5).ToArray();
        for (int i = 0; i < n; i++)
        {
            double eta = 0;
            for (int j = 0; j < p; j++)
            {
                x[i, j] = j == intercept ? 1.0 : Math.Sqrt(-2 * Math.Log(1 - r.NextDouble())) * Math.Cos(2 * Math.PI * r.NextDouble());
                eta += truth[j] * x[i, j];
            }
            y[i] = r.NextDouble() < 1 / (1 + Math.Exp(-eta)) ? 1 : 0;
        }
        y[0] = 0; y[1] = 1;
        return (x, y);
    }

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

    // ── ParseNewick (F52) ──────────────────────────────────────────────────────────────────
    [Test]
    public void ParseNewick_WhitespaceInsideNumber_ThrowsFormatException()
    {
        var r = new Random(1801);
        string[] gaps = { " ", "\t", "\r", "\n", "\r\n" };
        int cases = 0;
        for (int k = 0; k < 600; k++)
        {
            var tokens = B13HeavyData.NewickTokens(r);
            var numbers = Enumerable.Range(1, tokens.Count - 1).Where(i => tokens[i - 1] == ":" && tokens[i].Length > 1).ToList();
            if (numbers.Count == 0) continue;
            int at = numbers[r.Next(numbers.Count)], cut = r.Next(1, tokens[at].Length);
            tokens[at] = tokens[at].Insert(cut, gaps[r.Next(gaps.Length)]);
            string broken = string.Concat(tokens);
            Assert.Throws<FormatException>(() => PhylogeneticAnalyzer.ParseNewick(broken), broken);
            cases++;
        }
        Assert.That(cases, Is.GreaterThan(300));
    }

    [Test, CancelAfter(120_000)]
    public void ParseNewick_ArbitraryInput_TreeOrDocumentedException()
    {
        var r = new Random(1802);
        const string alphabet = "((()),,,::;'\"AB 12.e+-\t\r\n[]_";
        int parsed = 0;
        for (int k = 0; k < 5000; k++)
        {
            string s = B13HeavyData.Rna(r, 0, 30, alphabet);
            try
            {
                Assert.That(PhylogeneticAnalyzer.ParseNewick(s), Is.Not.Null);
                parsed++;
            }
            catch (FormatException) { }
            catch (ArgumentException) { Assert.That(string.IsNullOrWhiteSpace(s), Is.True, $"ArgumentException is for empty input only: '{s}'"); }
        }
        Assert.That(parsed, Is.GreaterThan(0));
        Assert.Throws<ArgumentException>(() => PhylogeneticAnalyzer.ParseNewick(null!));
    }

    // ── Ridge logistic regression (F53) ────────────────────────────────────────────────────
    [Test]
    public void RidgeLogistic_InvalidArguments_ThrowDocumentedExceptions()
    {
        var (x, y) = B13HeavyData.LogisticData(new Random(1803), 12, 3);
        Assert.Throws<ArgumentNullException>(() => StatisticsHelper.FitLogisticRegressionIrls(null!, y, 0.1));
        Assert.Throws<ArgumentNullException>(() => StatisticsHelper.FitLogisticRegressionIrls(x, null!, 0.1));
        Assert.Throws<ArgumentException>(() => StatisticsHelper.FitLogisticRegressionIrls(x, y[..5], 0.1));
        Assert.Throws<ArgumentException>(() => StatisticsHelper.FitLogisticRegressionIrls(new double[0, 3], Array.Empty<double>(), 0.1));
        foreach (double lambda in new[] { -1e-12, -1.0, double.NaN, double.PositiveInfinity, double.NegativeInfinity })
            Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.FitLogisticRegressionIrls(x, y, lambda), $"{lambda}");
        foreach (int column in new[] { -2, 3, int.MaxValue, int.MinValue })
            Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.FitLogisticRegressionIrls(x, y, 0.1, column), $"{column}");
        Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.FitLogisticRegressionIrls(x, y, 0.1, 0, 0));

        var constant = new double[,] { { 1, 1 }, { 1, 1 }, { 1, 1 }, { 1, 1 } };
        var labels = new double[] { 0, 1, 0, 1 };
        Assert.Throws<InvalidOperationException>(() => StatisticsHelper.FitLogisticRegressionIrls(constant, labels, 0.0), "rank-deficient");
        // With a penalty the collinear penalised columns have the unique optimum the documentation states.
        var fit = StatisticsHelper.FitLogisticRegressionIrls(constant, labels, 0.1, -1);
        Assert.That(fit.Coefficients, Is.EqualTo(new[] { 0.0, 0.0 }).Within(1e-12));
    }

    [Test, CancelAfter(120_000)]
    public void RidgeLogistic_SeparableOrDegenerateData_FiniteCoefficients()
    {
        var r = new Random(1804);
        for (int k = 0; k < 200; k++)
        {
            int n = r.Next(1, 30), p = r.Next(1, 6);
            double lambda = Math.Pow(10, r.Next(-6, 7)), scale = Math.Pow(10, r.Next(-3, 4));
            var x = new double[n, p];
            var y = new double[n];
            for (int i = 0; i < n; i++)
            {
                y[i] = k % 3 == 0 ? 1 : i % 2;                                   // one class only / both classes
                x[i, 0] = 1;
                for (int j = 1; j < p; j++) x[i, j] = j == 1 ? scale * (2 * y[i] - 1) : j == 2 ? x[i, 1] : 0; // separable, collinear, zero
            }
            // all columns penalised ⇒ strictly concave, finite optimum for any data
            var fit = StatisticsHelper.FitLogisticRegressionIrls(x, y, lambda, -1);
            Assert.That(fit.Coefficients.All(double.IsFinite), $"n {n} p {p} lambda {lambda} scale {scale}");
            Assert.That(double.IsFinite(fit.Deviance) && fit.Deviance >= 0);
        }
    }
    // ── Branch lengths (F56) ───────────────────────────────────────────────────────────────
    [Test]
    public void ParseNewick_NonNumericBranchLength_AlwaysThrowsFormatException()
    {
        var r = new Random(1803);
        string[] bad = { "", "1.2.3", "e", "1e", "1e+", "-", "+", ".", "+-1", "--2", "abc", "x1", ":1" };
        int cases = 0;
        for (int k = 0; k < 800; k++)
        {
            var tokens = B13HeavyData.NewickTokens(r);
            var numbers = Enumerable.Range(1, tokens.Count - 1).Where(i => tokens[i - 1] == ":").ToList();
            if (numbers.Count == 0) continue;
            tokens[numbers[r.Next(numbers.Count)]] = bad[r.Next(bad.Length)];
            string broken = B13HeavyData.SpaceTokens(r, tokens);
            var ex = Assert.Throws<FormatException>(() => PhylogeneticAnalyzer.ParseNewick(broken), broken);
            Assert.That(ex!.Message, Does.Contain("branch length"), broken);
            cases++;
        }
        Assert.That(cases, Is.GreaterThan(400));
    }

    // ── PredictDroshaDicerCleavage: any junction (F54) ─────────────────────────────────────
    [Test, CancelAfter(180_000)]
    public void Cleavage_RandomBasalJunction_NullOrPairedJunctionResult_NeverThrows()
    {
        var r = new Random(1804);
        int predicted = 0;
        for (int k = 0; k < 120; k++)
        {
            string s = k % 4 == 0 ? B13HeavyData.Rna(r, 0, 90, Junk) : B13HeavyData.HairpinWithFlanks(r);
            var dicer = (DicerCountingRule)r.Next(2);
            var drosha = (DroshaCountingRule)r.Next(2);
            string fold = RnaSecondaryStructure.CalculateMfeStructure(s).DotBracket;
            var pairs = RnaSecondaryStructure.ParseDotBracket(fold).ToDictionary(p => p.Item1, p => p.Item2);
            int[] junctions = { int.MinValue, -1, 0, r.Next(12), r.Next(Math.Max(1, s.Length)), s.Length - 1, s.Length, int.MaxValue };
            foreach (int j in junctions)
            {
                DroshaDicerCleavage? cut = null;
                Assert.DoesNotThrow(() => cut = PredictDroshaDicerCleavage(s, j, fold, dicer, drosha), $"{s} @{j}");
                if (cut is not { } c) continue;
                predicted++;
                Assert.That(pairs.ContainsKey(j), Is.True, "the junction is the 5' base of a pair");
                Assert.That(c.BasalJunction, Is.EqualTo(j));
                Assert.That(0 <= c.MatureStart && c.MatureStart <= c.MatureEnd && c.MatureEnd < c.StarStart
                    && c.StarStart <= c.StarEnd && c.StarEnd < s.Length, Is.True, $"{s} @{j}");
                Assert.That(c.MatureSequence, Is.EqualTo(c.Sequence.Substring(c.MatureStart, c.MatureEnd - c.MatureStart + 1)));
                Assert.That(c.StarSequence, Is.EqualTo(c.Sequence.Substring(c.StarStart, c.StarEnd - c.StarStart + 1)));
            }
        }
        Assert.That(predicted, Is.GreaterThan(30));
    }
}
