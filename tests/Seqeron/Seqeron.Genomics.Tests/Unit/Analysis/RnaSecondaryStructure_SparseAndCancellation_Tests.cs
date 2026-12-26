// RNA-MFE-001 / RNA-PARTITION-001 / RNA-ACCESS-001 / RNA-PKPREDICT-001 — audit round 2, WP-J, R1: inputs with no or few
//   pairable positions. The DP engines skip, EXACTLY, every multiloop split / outside term whose operand table is infinite
//   (MFE, pseudoknot layer) or zero (partition function, windowed partition), and the folders return the open chain without
//   allocating the n×n tables when no two bases can pair at a hairpin-admissible distance.
// Evidence: docs/Evidence/RNA-MFE-001-Evidence.md, RNA-PARTITION-001-Evidence.md (audit round 2 WP-J).
// Locks: (1) the "Cases" table = the outputs of the engine BEFORE the skip (same inputs, same arguments, Release build; the C# values were
//        also compared bit for bit on 1,183 + 2 x 1,826 further (sequence, call) pairs of random / sparse / N-interrupted / DNA /
//        lower-case / homopolymer inputs: 0 differences, so the tolerances below are only guards against libm differences between platforms);
//        (2) ViennaRNA 2.7.2 (Python RNA, NNDB-precision parameter file, md.dangles = 2): fc.mfe() energy and structure for every case,
//        fc.pf() ensemble free energy and RNA.pfl_fold_up(seq, 8, 40, 20) (sum over all y, u) for the cases without NNDB-only terms that
//        ViennaRNA lacks (random sequences differ from pf() by 0.07-0.3 kcal/mol because of those terms, see RNA-PARTITION-001 Evidence).

using System.Diagnostics;
using static Seqeron.Genomics.Analysis.RnaSecondaryStructure;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class RnaSecondaryStructure_SparseInputs_Tests
{
    private const double Tol = 1e-9;

    // (name, sequence, MFE, MFE dot-bracket, ln Z, ensemble G, P(MFE), diversity, sum of pair probabilities, sum of unpaired probabilities,
    //  region-unpaired P(end = min(n-1, 30), length 10), sum of windowed unpaired P (W 40, L 20, u 8), sum of WindowMfe energies (windows 10..25, step 3),
    //  pseudoknot (single) energy, dot-bracket, pseudoknot-recursive energy, dot-bracket; NaN / "" where n > 80)
    private static readonly (string Name, string Seq, double Mfe, string Db, double LogZ, double G, double PMfe, double Div, double SumB,
        double SumU, double Region, double WinSum, double WmSum, double PkE, string PkDb, double PkrE, string PkrDb)[] Cases =
    {
        ("rnd45", "CGGGUUUUGGUGCCCACGGGCCUAGUGUCUUGCCUGCCAAAACCC", -17.7, ".((((((((((......((((..((...)).))))))))))))))", 30.726465249624404, -18.937358891022313, 0.13430337657188546, 7.816303851457379, 15.24234199979284, 14.515316000414332, 0.22819924679851822, 100.39259729360373, -315.3799999999998, -17.7, ".((((((((((......((((..((...)).))))))))))))))", -17.7, ".((((((((((......((((..((...)).))))))))))))))"),
        ("rnd70", "UUGCCGGACCUGGAAAAGGUACAGUUUGCGAACGGUACACCGAUUUGCAAUGGGAGUUGGGUUGCUCACA", -18.22, "..((.(.((((.....)))).).))((((((((((....))).)))))))((.((((......)))).))", 33.00034009135653, -20.338795196868595, 0.03213490720598529, 15.301532443680133, 20.37183562201747, 29.256328755965086, 0.00024306754299900074, 135.94268492056966, -455.21999999999997, -18.22, "..((.(.((((.....)))).).))((((((((((....))).)))))))((.((((......)))).))", -18.22, "..((.(.((((.....)))).).))((((((((((....))).)))))))((.((((......)))).))"),
        ("rnd95", "UUCCCGAAGUAGGCGCCUCAUAUGGCUGGAGGUUAACCAGGGCGCACCAUCCGCCUAGGAUGGGACGGCGAAGUCCUAAGUCCGGAUCGAAGGUG", -30.63, ".(((.((..(((((((((....(((((...)))))....)))))).((((((.....))))))(((......))))))..)).))).........", 52.208367542760186, -32.177101571542984, 0.08125025218597078, 23.560554571141374, 26.020989340189512, 42.958021319621004, 0.0009628066175089234, 257.4326035157465, -1002.3999999999991, double.NaN, "", double.NaN, ""),
        ("rnd120", "UUGGUCGACGCUUUUUUCUCGAAAUGCAAGGCGACCACCCACAUACUCGCAAGGAUUGGCUCUUAUCGCGUGAGAAUAUGGUGUGCUUAGCCUACUCCUAACUUCGAAGUUUGAGUUACU", -26.46, ".........((.((((....)))).)).((((...((((((.((.(((((...(((........)))..))))).)).))).)))....))))((((..((((....)))).))))....", 46.52523840724105, -28.674471015473188, 0.02751429924003265, 31.636334652529044, 32.896601198426374, 54.206797603147365, 0.00018312190806213415, 352.29764109290585, -262.47999999999973, double.NaN, "", double.NaN, ""),
        ("dna80", "ACGTACGAACTGAGGCAGCTCGCAGCTGCCTCTTAGGAGTTTTCAAGTGCTAGCGCACCTGAGGCCTCGTGATGACGTAC", -34.25, "..(((((....(((((((((...)))))))))(((.(((.(((((.((((....)))).))))).))).)))...)))))", 56.63451494375497, -34.905028170201405, 0.3454857175227468, 4.719886267506956, 28.300882745179113, 23.398234509641764, 2.97191527057048E-08, 195.19180748020216, -703.8699999999999, -34.25, "..(((((....(((((((((...)))))))))(((.(((.(((((.((((....)))).))))).))).)))...)))))", -34.25, "..(((((....(((((((((...)))))))))(((.(((.(((((.((((....)))).))))).))).)))...)))))"),
        ("lower80", "uuaaggugcugcuucgccugcccggucaacgacuuuagaugaugcccuacacucucccggcgcaacuuaggucauaggcc", -20.35, "...(((((......)))))....((((...(((((.((.((.((((............)))))).)).)))))...))))", 34.457548020862525, -21.23690271804648, 0.23715821632388528, 6.358703916997874, 21.935887750616335, 36.12822449876733, 3.144798774070308E-06, 257.128971479072, -242.90999999999988, -20.35, "...(((((......)))))....((((...(((((.((.((.((((............)))))).)).)))))...))))", -20.35, "...(((((......)))))....((((...(((((.((.((.((((............)))))).)).)))))...))))"),
        ("gc60", "GCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGC", -74.46, "((((((((((((((((((((((((((((....))))))))))))))))))))))))))))", 120.87875527149583, -74.50008819040302, 0.9370258959776921, 3.9384893042219797, 27.93245742909383, 4.1350851418124135, 1.4354675352636082E-14, 27.695770586335197, -2752.4200000000005, -74.46, "((((((((((((((((((((((((((((....))))))))))))))))))))))))))))", -74.46, "((((((((((((((((((((((((((((....))))))))))))))))))))))))))))"),
        ("polyA60", "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA", 0, "............................................................", 0, 0, 1, 0, 0, 60, 1, 452, 0, 0, "............................................................", 0, "............................................................"),
        ("polyU60", "UUUUUUUUUUUUUUUUUUUUUUUUUUUUUUUUUUUUUUUUUUUUUUUUUUUUUUUUUUUU", 0, "............................................................", 0, 0, 1, 0, 0, 60, 1, 452, 0, 0, "............................................................", 0, "............................................................"),
        ("polyG60", "GGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGG", 0, "............................................................", 0, 0, 1, 0, 0, 60, 1, 452, 0, 0, "............................................................", 0, "............................................................"),
        ("polyC60", "CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC", 0, "............................................................", 0, 0, 1, 0, 0, 60, 1, 452, 0, 0, "............................................................", 0, "............................................................"),
        ("allN60", "NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN", 0, "............................................................", 0, 0, 1, 0, 0, 60, 1, 452, 0, 0, "............................................................", 0, "............................................................"),
        ("alln60", "nnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnn", 0, "............................................................", 0, 0, 1, 0, 0, 60, 1, 452, 0, 0, "............................................................", 0, "............................................................"),
        ("gu60", "GUGUGUGUGUGUGUGUGUGUGUGUGUGUGUGUGUGUGUGUGUGUGUGUGUGUGUGUGUGU", 0, "............................................................", 0.089935094452198, -0.05542886715744441, 0.9139905064005759, 0.26950324851181534, 0.1348109825046417, 59.73037803499072, 0.9663622647305579, 446.8032761078905, 0, 0, "............................................................", 0, "............................................................"),
        ("au60", "AUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAU", -26.99, "((((((((((((((((((((((((((((....))))))))))))))))))))))))))))", 44.84892218236537, -27.641322499774578, 0.3475692311674558, 28.81818669027895, 27.02759455450309, 5.944810890993781, 8.711528400351004E-07, 45.79348044213856, -401.4499999999996, -26.99, "((((((((((((((((((((((((((((....))))))))))))))))))))))))))))", -26.99, "((((((((((((((((((((((((((((....))))))))))))))))))))))))))))"),
        ("sparseHp", "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAGGGAAACCCAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA", -2.62, "........................................(((...)))........................................", 4.423826946581227, -2.7264964543947388, 0.8413110130887035, 1.1195191110524576, 2.8159092789763243, 83.36818144204736, 1, 604.535072414292, -127.62000000000008, double.NaN, "", double.NaN, ""),
        ("sparseFar", "GGGGAAAACCCCAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA", -6.98, "((((....))))............................................................", 11.35733580223966, -6.9997620092502615, 0.9684441283917569, 0.24705502335960752, 3.9680972159032373, 64.06380556819352, 1, 502.3998010343496, -99.70000000000003, -6.98, "((((....))))............................................................", -6.98, "((((....))))............................................................"),
        ("sparseRnd", "GCUUACCUUCCGACCAUGGUGCUGGAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAGGUUUUAUAUCUUAUAGAAUUUU", -6.55, ".......(((((.(......).)))))................................................(((((((((((...)))))))))))", 13.636254222222389, -8.404306777155252, 0.049357204266572585, 8.979823612694876, 15.421392569074175, 69.15721486185167, 0.09477804127848298, 516.2526785651555, -128.01000000000005, double.NaN, "", double.NaN, ""),
        ("nBroken", "GGGGGNNNNCCCCCNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNGGGAAACCC", -9.86, "(((((....)))))..............................(((...)))", 16.79171464849086, -10.349082594132597, 0.45223559078951414, 3.1200200174698276, 7.250742302434763, 38.498515395130475, 1, 310.3250028328085, -118.83999999999999, -9.86, "(((((....)))))..............................(((...)))", -9.86, "(((((....)))))..............................(((...)))"),
        ("mixN", "GNANNGGCCACNUANNNNUGCUNNNNCUUNUGNNUCNGUNNNGNNUUANNGAGUNNNGNCANNNNNNNNUNUGNNNCNAUCCUNCUNUAN", 0, "..........................................................................................", 1.4524636876085752, -0.8951835463325069, 0.23399309148969522, 2.62270866032329, 2.751832266002396, 84.49633546799521, 0.3573692958816019, 634.8384383791664, 0, double.NaN, "", double.NaN, ""),
        ("sparse300", "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAGGCGAAAGCCAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAACCGGUUUCCGGAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAGGGAAGGGAAACCCUUCCCAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA", -23.96, "............................................................(((....)))......................................................................((((...))))............................................................((((((((...))))))))......................................................................", 38.97534321504659, -24.02131375567618, 0.9053048758087281, 0.2600499498559656, 14.898760064675638, 270.2024798706487, 0.99999998601988, 2062.035497319046, -818.9900000000002, double.NaN, "", double.NaN, ""),
        ("gcA", "AAAAAAAAAAAAAAAAAAAAAAAAAGGCGCCCCGCCCGCUUUAAAAAAAAAAAAAAAAAAAAAAAAACCCCCGCGGGCCGCAAAAAAAAAAAAAAAAAAAAAAAAA", -12.9, "..........................(((....((((((.................................))))))))).........................", 21.922142672814267, -13.511071972730532, 0.37102580962124754, 8.602914536482636, 8.9221457822782, 88.15570843544361, 0.015915999513862755, 604.8961074183877, -337.69999999999993, double.NaN, "", double.NaN, ""),
    };

    // (name, ViennaRNA fc.mfe() energy, fc.pf() ensemble G or NaN, pfl_fold_up sum or NaN)
    private static readonly (string Name, double Mfe, double G, double WinSum)[] Vienna =
    {
        ("rnd45", -17.7, double.NaN, double.NaN),
        ("rnd70", -18.22, double.NaN, double.NaN),
        ("rnd95", -30.63, double.NaN, double.NaN),
        ("rnd120", -26.46, double.NaN, double.NaN),
        ("dna80", -34.25, double.NaN, double.NaN),
        ("lower80", -20.35, double.NaN, double.NaN),
        ("gc60", -74.46, -74.5001, 27.6958),
        ("polyA60", 0.0, 0.0, 452.0),
        ("polyU60", 0.0, 0.0, 452.0),
        ("polyG60", 0.0, 0.0, 452.0),
        ("polyC60", 0.0, 0.0, 452.0),
        ("allN60", 0.0, 0.0, 452.0),
        ("alln60", 0.0, 0.0, 452.0),
        ("gu60", 0.0, -0.0554, 446.8033),
        ("au60", -26.99, -27.6413, 45.7935),
        ("sparseHp", -2.62, -2.7236, 604.5271),
        ("sparseFar", -6.98, -6.9984, 502.4367),
        ("sparseRnd", -6.55, double.NaN, double.NaN),
        ("nBroken", -9.86, -10.355, 310.3746),
        ("mixN", 0.0, double.NaN, double.NaN),
        ("sparse300", -23.96, -24.0152, 2062.0578),
        ("gcA", -12.9, double.NaN, double.NaN),
    };

    private static IEnumerable<TestCaseData> CaseData =>
        Cases.Select(c => new TestCaseData(c).SetName($"Sparse_{c.Name}"));

    private static double Sum(IEnumerable<double> xs)
    {
        double t = 0;
        foreach (var x in xs)
            t += x;
        return t;
    }

    [TestCaseSource(nameof(CaseData))]
    public void Engines_EqualTheValuesLockedBeforeTheExactSkip(
        (string Name, string Seq, double Mfe, string Db, double LogZ, double G, double PMfe, double Div, double SumB,
            double SumU, double Region, double WinSum, double WmSum, double PkE, string PkDb, double PkrE, string PkrDb) c)
    {
        string seq = c.Seq;
        int n = seq.Length;

        var mfe = CalculateMfeStructure(seq);
        Assert.That(mfe.FreeEnergy, Is.EqualTo(c.Mfe).Within(1e-12), "MFE");
        Assert.That(mfe.DotBracket, Is.EqualTo(c.Db), "MFE structure");
        Assert.That(CalculateMinimumFreeEnergy(seq), Is.EqualTo(c.Mfe).Within(1e-12), "scalar MFE");

        var pf = CalculatePartitionFunction(seq);
        Assert.That(pf.LogPartitionFunction, Is.EqualTo(c.LogZ).Within(Tol), "ln Z");
        Assert.That(pf.EnsembleFreeEnergy, Is.EqualTo(c.G).Within(Tol), "G");
        Assert.That(pf.MfeProbability, Is.EqualTo(c.PMfe).Within(Tol), "P(MFE)");
        Assert.That(pf.EnsembleDiversity, Is.EqualTo(c.Div).Within(Tol), "diversity");
        Assert.That(Sum(pf.BasePairProbabilities.Values), Is.EqualTo(c.SumB).Within(Tol), "sum P(i,j)");
        Assert.That(Sum(pf.UnpairedProbabilities), Is.EqualTo(c.SumU).Within(Tol), "sum unpaired");

        Assert.That(CalculateRegionUnpairedProbability(seq, Math.Min(n - 1, 30), 10), Is.EqualTo(c.Region).Within(Tol), "region");

        double win = 0;
        foreach (var row in CalculateWindowedUnpairedProbabilities(seq, 40, 20, 8))
            foreach (double v in row)
                if (!double.IsNaN(v)) win += v;
        Assert.That(win, Is.EqualTo(c.WinSum).Within(Tol), "windowed unpaired");

        double wm = 0;
        foreach (var w in CalculateWindowMfe(seq, 10, 25, 3)) wm += w.FreeEnergy;
        Assert.That(wm, Is.EqualTo(c.WmSum).Within(1e-9), "window MFE");

        if (n <= 80)
        {
            var pk = PredictStructurePseudoknot(seq);
            Assert.That(pk.FreeEnergy, Is.EqualTo(c.PkE).Within(1e-12), "pk energy");
            Assert.That(pk.DotBracket, Is.EqualTo(c.PkDb), "pk structure");
            var pkr = PredictStructurePseudoknotRecursive(seq);
            Assert.That(pkr.FreeEnergy, Is.EqualTo(c.PkrE).Within(1e-12), "pkr energy");
            Assert.That(pkr.DotBracket, Is.EqualTo(c.PkrDb), "pkr structure");
        }
    }

    private static IEnumerable<TestCaseData> ViennaData =>
        Vienna.Select(v => new TestCaseData(v, Cases.First(c => c.Name == v.Name)).SetName($"Vienna_{v.Name}"));

    [TestCaseSource(nameof(ViennaData))]
    public void Engines_MatchViennaRna(
        (string Name, double Mfe, double G, double WinSum) v,
        (string Name, string Seq, double Mfe, string Db, double LogZ, double G, double PMfe, double Div, double SumB,
            double SumU, double Region, double WinSum, double WmSum, double PkE, string PkDb, double PkrE, string PkrDb) c)
    {
        var mfe = CalculateMfeStructure(c.Seq);
        Assert.That(mfe.FreeEnergy, Is.EqualTo(v.Mfe).Within(0.005), "MFE vs fc.mfe()");
        if (!double.IsNaN(v.G))
        {
            Assert.That(CalculatePartitionFunction(c.Seq).EnsembleFreeEnergy, Is.EqualTo(v.G).Within(0.02), "G vs fc.pf()");
            double win = 0;
            foreach (var row in CalculateWindowedUnpairedProbabilities(c.Seq, 40, 20, 8))
                foreach (double p in row)
                    if (!double.IsNaN(p)) win += p;
            Assert.That(win, Is.EqualTo(v.WinSum).Within(0.06), "windowed unpaired vs pfl_fold_up");
        }
    }

    // ---- No pairable position: nothing is allocated or iterated, and the answer is the open chain.

    private static readonly string[] PairlessSequences =
    {
        new string('N', 200), new string('n', 200), new string('A', 200), new string('U', 150), new string('G', 150), new string('C', 150),
        "GGGGGGGGGGGGGGGGGGGGAAAAAAAAAAAAAAAAAAAAGGGGGGGGGGGGGGGGGGGG", // G cannot pair with G
        "GCGC", // pairable bases, but every pair is closer than the hairpin minimum (j - i >= 4)

    };

    [TestCaseSource(nameof(PairlessSequences))]
    public void Pairless_IsTheOpenChain(string seq)
    {
        int n = seq.Length;
        string dots = new('.', n);
        Assert.That(CalculateMinimumFreeEnergy(seq), Is.EqualTo(0.0));
        var mfe = CalculateMfeStructure(seq);
        Assert.That(mfe.FreeEnergy, Is.EqualTo(0.0));
        Assert.That(mfe.DotBracket, Is.EqualTo(dots));
        Assert.That(mfe.BasePairs, Is.Empty);

        var pf = CalculatePartitionFunction(seq);
        Assert.That(pf.PartitionFunction, Is.EqualTo(1.0));
        Assert.That(pf.LogPartitionFunction, Is.EqualTo(0.0));
        Assert.That(pf.EnsembleFreeEnergy, Is.EqualTo(0.0));
        Assert.That(pf.BasePairProbabilities, Is.Empty);
        Assert.That(pf.UnpairedProbabilities, Has.All.EqualTo(1.0));
        Assert.That(pf.MfeProbability, Is.EqualTo(1.0));
        Assert.That(pf.EnsembleDiversity, Is.EqualTo(0.0));
        Assert.That(pf.CentroidStructure, Is.EqualTo(dots));

        Assert.That(CalculateRegionUnpairedProbability(seq, n - 1, Math.Min(n, 14)), Is.EqualTo(1.0));
        Assert.That(CalculateRegionOpeningEnergy(seq, n - 1, Math.Min(n, 14)), Is.EqualTo(0.0));

        foreach (var row in CalculateWindowedUnpairedProbabilities(seq, Math.Min(n, 80), Math.Min(n, 40), Math.Min(n, 14)))
            foreach (double p in row)
                if (!double.IsNaN(p)) Assert.That(p, Is.EqualTo(1.0).Within(1e-12));

        foreach (var w in CalculateWindowMfe(seq, Math.Min(n, 10), Math.Min(n, 40), 7))
            Assert.That(w.FreeEnergy, Is.EqualTo(0.0));

        var pk = PredictStructurePseudoknot(seq);
        Assert.That(pk.FreeEnergy, Is.EqualTo(0.0));
        Assert.That(pk.DotBracket, Is.EqualTo(dots));
        Assert.That(pk.HasPseudoknot, Is.False);
        Assert.That(PredictStructurePseudoknotRecursive(seq).DotBracket, Is.EqualTo(dots));
    }

    // Before the skip: all-N n = 5000 took 17.9 s and 512 MB, poly-A n = 5000 26.0 s (Release); poly-A n = 1500 partition function 10.7 s.
    // After: milliseconds and no table. The generous bounds only catch a return of the O(n^3) / O(n^2)-memory behaviour.
    [Test]
    public void Pairless_LongSequences_AreFast()
    {
        var sw = Stopwatch.StartNew();
        Assert.That(CalculateMinimumFreeEnergy(new string('N', 5000)), Is.EqualTo(0.0));
        Assert.That(CalculateMfeStructure(new string('A', 5000)).DotBracket, Is.EqualTo(new string('.', 5000)));
        Assert.That(CalculatePartitionFunction(new string('A', 3000)).PartitionFunction, Is.EqualTo(1.0));
        Assert.That(PredictStructurePseudoknotRecursive(new string('U', 3000)).FreeEnergy, Is.EqualTo(0.0));
        Assert.That(CalculateRegionUnpairedProbability(new string('N', 4000), 3999, 14), Is.EqualTo(1.0));
        Assert.That(sw.Elapsed.TotalSeconds, Is.LessThan(10.0), "all five calls took " + sw.Elapsed.TotalSeconds + " s");
    }

    // ONE pairable stem far from the sequence ends, 150 non-pairing bases on each side: ViennaRNA fc.mfe() = -6.78 for
    // .....((((....)))) at 145..161 (the isolated GGGGAAAACCCC folds to -5.28; the flanking A bases add the d2 exterior mismatch).
    [Test]
    public void SingleDistantHairpin_IsFoundAmongNonPairingBases()
    {
        string seq = new string('A', 150) + "GGGGAAAACCCC" + new string('A', 150);
        var mfe = CalculateMfeStructure(seq);
        Assert.That(mfe.DotBracket, Is.EqualTo(new string('.', 150) + "((((....))))" + new string('.', 150)));
        Assert.That(mfe.FreeEnergy, Is.EqualTo(-6.78).Within(0.005));
        Assert.That(CalculateMinimumFreeEnergy(seq), Is.EqualTo(mfe.FreeEnergy).Within(1e-12));
        Assert.That(CalculateMinimumFreeEnergy("GGGGAAAACCCC"), Is.EqualTo(-5.28).Within(0.005));
    }
}

// RNA-MFE-001 / RNA-PARTITION-001 / RNA-ACCESS-001 / RNA-PKPREDICT-001 — audit round 2, WP-J, R2: optional trailing
//   CancellationToken on the long entry points, polled once per DP span / row (cost far below 1 %): the default token changes
//   no result, a token cancelled before the call throws OperationCanceledException from every entry point, and a token cancelled
//   from another thread during the run stops it promptly (< 2 s after the cancel, against runs of 2-20 s).
[TestFixture]
public class RnaSecondaryStructure_Cancellation_Tests
{
    private const double T37 = 310.15;
    private static string Rna(int n, int seed) => GenerateRandomRna(n, new Random(seed));

    // Random 250-pair sets with many crossings: the exact colouring does not finish within 4 s for seeds 2, 4, 5, 7 (m = 250).
    private static IReadOnlyList<BasePair> HardCrossingSet(int m, int seed)
    {
        var r = new Random(seed);
        var pos = Enumerable.Range(0, 4 * m).OrderBy(_ => r.Next()).Take(2 * m).ToArray();
        var bps = new List<BasePair>();
        for (int i = 0; i < m; i++)
            bps.Add(new BasePair(Math.Min(pos[2 * i], pos[2 * i + 1]), Math.Max(pos[2 * i], pos[2 * i + 1]), 'A', 'U', BasePairType.WatsonCrick));
        return bps;
    }

    private static IEnumerable<TestCaseData> EntryPoints()
    {
        string s200 = Rna(200, 11);
        var layers = HardCrossingSet(250, 2);
        var list = new (string Name, Action<CancellationToken> Run)[]
        {
            ("CalculateMinimumFreeEnergy", ct => CalculateMinimumFreeEnergy(s200, 3, T37, ct)),
            ("CalculateMfeStructure", ct => CalculateMfeStructure(s200, 3, T37, ct)),
            ("PredictStructureMfe", ct => PredictStructureMfe(s200, 3, T37, ct)),
            ("CalculatePartitionFunction", ct => CalculatePartitionFunction(s200, 3, T37, ct)),
            ("CalculateUnpairedProbabilities", ct => CalculateUnpairedProbabilities(s200, 3, T37, ct)),
            ("CalculateRegionUnpairedProbability", ct => CalculateRegionUnpairedProbability(s200, 100, 14, 3, T37, ct)),
            ("CalculateRegionOpeningEnergy", ct => CalculateRegionOpeningEnergy(s200, 100, 14, 3, T37, ct)),
            ("CalculateWindowedPartition", ct => CalculateWindowedPartition(s200, 80, 40, 14, 3, T37, ct)),
            ("CalculateWindowedUnpairedProbabilities", ct => CalculateWindowedUnpairedProbabilities(s200, 80, 40, 14, 3, T37, ct)),
            ("CalculateWindowMfe", ct => CalculateWindowMfe(s200, 10, 40, 1, 3, T37, ct).ToList()),
            ("PredictStructurePseudoknot", ct => PredictStructurePseudoknot(s200, 3, T37, true, ct)),
            ("PredictStructurePseudoknotRecursive", ct => PredictStructurePseudoknotRecursive(s200, 3, T37, true, ct)),
            ("MinimumPseudoknotLayers", ct => MinimumPseudoknotLayers(layers, ct)),
            ("AssignMinimumPseudoknotLayers", ct => AssignMinimumPseudoknotLayers(layers, ct)),
        };
        return list.Select(e => new TestCaseData(e.Run).SetName("Cancelled_" + e.Name));
    }

    [TestCaseSource(nameof(EntryPoints))]
    public void TokenCancelledBeforeTheCall_Throws(Action<CancellationToken> run)
    {
        using var cts = new CancellationTokenSource();
        cts.Cancel();
        Assert.Throws<OperationCanceledException>(() => run(cts.Token));
    }

    // The default token (and an un-cancelled one) leaves every result unchanged.
    [Test]
    public void DefaultAndUncancelledToken_GiveTheSameResults()
    {
        string seq = Rna(90, 3);
        using var cts = new CancellationTokenSource();
        var t = cts.Token;

        Assert.That(CalculateMinimumFreeEnergy(seq, 3, T37, t), Is.EqualTo(CalculateMinimumFreeEnergy(seq)));
        var m1 = CalculateMfeStructure(seq, 3, T37, t);
        var m2 = CalculateMfeStructure(seq);
        Assert.That((m1.FreeEnergy, m1.DotBracket), Is.EqualTo((m2.FreeEnergy, m2.DotBracket)));
        Assert.That(m1.BasePairs, Is.EqualTo(m2.BasePairs));
        var a = CalculatePartitionFunction(seq, 3, T37, t);
        var b = CalculatePartitionFunction(seq);
        Assert.That(a.LogPartitionFunction, Is.EqualTo(b.LogPartitionFunction));
        Assert.That(a.BasePairProbabilities, Is.EqualTo(b.BasePairProbabilities));
        Assert.That(CalculateRegionUnpairedProbability(seq, 60, 12, 3, T37, t), Is.EqualTo(CalculateRegionUnpairedProbability(seq, 60, 12)));
        Assert.That(CalculateWindowedUnpairedProbabilities(seq, 40, 20, 8, 3, T37, t), Is.EqualTo(CalculateWindowedUnpairedProbabilities(seq, 40, 20, 8)));
        Assert.That(CalculateWindowMfe(seq, 10, 30, 2, 3, T37, t).Select(w => w.FreeEnergy),
            Is.EqualTo(CalculateWindowMfe(seq, 10, 30, 2).Select(w => w.FreeEnergy)));
        var k1 = PredictStructurePseudoknot(seq, 3, T37, true, t);
        var k2 = PredictStructurePseudoknot(seq);
        Assert.That((k1.FreeEnergy, k1.DotBracket, k1.HasPseudoknot), Is.EqualTo((k2.FreeEnergy, k2.DotBracket, k2.HasPseudoknot)));
        var r1 = PredictStructurePseudoknotRecursive(seq, 3, T37, true, t);
        var r2 = PredictStructurePseudoknotRecursive(seq);
        Assert.That((r1.FreeEnergy, r1.DotBracket, r1.HasPseudoknot), Is.EqualTo((r2.FreeEnergy, r2.DotBracket, r2.HasPseudoknot)));
        var pairs = HardCrossingSet(12, 1);
        Assert.That(MinimumPseudoknotLayers(pairs, t), Is.EqualTo(MinimumPseudoknotLayers(pairs)));
    }

    // Cancels from another thread after delayMs; the call must throw and stop within 2 s of the cancel. The thread is a
    // dedicated one and the time is counted from the moment it cancels: CancellationTokenSource.CancelAfter runs on the
    // thread pool, which the tests running beside this one can keep busy, so its cancel can arrive seconds late.
    private static void AssertCancelsPromptly(Action<CancellationToken> run, int delayMs)
    {
        using var cts = new CancellationTokenSource();
        var sw = Stopwatch.StartNew();
        double cancelledAtMs = double.NaN;
        var canceller = new Thread(() =>
        {
            Thread.Sleep(delayMs);
            Volatile.Write(ref cancelledAtMs, sw.Elapsed.TotalMilliseconds);
            cts.Cancel();
        }) { IsBackground = true };
        canceller.Start();
        try
        {
            Assert.Catch<OperationCanceledException>(() => run(cts.Token), "the run finished before the token was cancelled; enlarge the input");
            double afterMs = sw.Elapsed.TotalMilliseconds - Volatile.Read(ref cancelledAtMs);
            Assert.That(afterMs, Is.LessThan(2000.0), "stopped " + afterMs + " ms after the cancel");
        }
        finally
        {
            canceller.Join(); // the source is disposed only after the cancel
        }
    }

    // n = 1500: MFE 4 s, the partition function more than 20 s (Release).
    [Test] public void MidRun_Mfe() { string s = Rna(1500, 1); AssertCancelsPromptly(ct => CalculateMinimumFreeEnergy(s, 3, T37, ct), 150); }
    [Test] public void MidRun_MfeStructure() { string s = Rna(1500, 2); AssertCancelsPromptly(ct => CalculateMfeStructure(s, 3, T37, ct), 150); }

    // Cancels in the MFE pass (80 ms), the inside fill and the outside recursion (later delays) of n = 1000 (about 6 s in total).
    [TestCase(80)]
    [TestCase(1500)]
    [TestCase(3500)]
    public void MidRun_PartitionFunction(int delayMs) { string s = Rna(1000, 3); AssertCancelsPromptly(ct => CalculatePartitionFunction(s, 3, T37, ct), delayMs); }

    [Test] public void MidRun_Region() { string s = Rna(1000, 4); AssertCancelsPromptly(ct => CalculateRegionUnpairedProbability(s, 900, 14, 3, T37, ct), 100); }

    // n = 20000, W = 80, L = 40, u = 14: about 1.6 s.
    [Test] public void MidRun_WindowedPartition() { string s = Rna(20000, 5); AssertCancelsPromptly(ct => CalculateWindowedUnpairedProbabilities(s, 80, 40, 14, 3, T37, ct), 100); }

    // n = 6000, windows 10..80: about 0.6 s; the iterator observes the token while it is enumerated.
    [Test] public void MidRun_WindowMfe() { string s = Rna(6000, 6); AssertCancelsPromptly(ct => { foreach (var _ in CalculateWindowMfe(s, 10, 80, 1, 3, T37, ct)) { } }, 30); }

    // n = 250: the O(n^4) knot search takes seconds.
    [Test] public void MidRun_Pseudoknot() { string s = Rna(250, 7); AssertCancelsPromptly(ct => PredictStructurePseudoknot(s, 3, T37, true, ct), 100); }
    [Test] public void MidRun_PseudoknotRecursive() { string s = Rna(250, 8); AssertCancelsPromptly(ct => PredictStructurePseudoknotRecursive(s, 3, T37, true, ct), 100); }

    // Exact colouring is exponential in the worst case: random 250-pair sets with seeds 2, 4, 5, 7 do not finish within 4 s.
    [TestCase(2)]
    [TestCase(5)]
    public void MidRun_MinimumPseudoknotLayers(int seed) { var set = HardCrossingSet(250, seed); AssertCancelsPromptly(ct => MinimumPseudoknotLayers(set, ct), 150); }
}
