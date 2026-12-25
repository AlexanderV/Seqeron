// RNA-STRUCT-001 / RNA-ENERGY-001 — Turner 1999 and parameter-file energy models
// Evidence: docs/Evidence/RNA-STRUCT-001-Evidence.md (section "Turner 1999 energy model")
// TestSpec: tests/TestSpecs/RNA-STRUCT-001.md (T99-001 … T99-010)
// Sources: Mathews, Sabina, Zuker, Turner (1999) J Mol Biol 288:911; Xia et al. (1998) Biochemistry 37:14719;
//          NNDB Turner 1999 pages and tables (rna.urmc.rochester.edu/NNDB/turner_1999/);
//          ViennaRNA 2.8.0 (oracle; tools/review/oracles/B12/gen_turner1999_oracle.py).

using System.IO.Compression;
using System.Text.Json;
using Seqeron.Genomics.Tests.Helpers;
using static Seqeron.Genomics.Analysis.RnaSecondaryStructure;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class RnaSecondaryStructure_Turner1999_Tests
{
    private static readonly RnaEnergyParameters T99 = RnaEnergyParameters.Turner1999;

    private static string SyntheticText()
    {
        using var reader = new StreamReader(new GZipStream(
            typeof(RnaSecondaryStructure_Turner1999_Tests).Assembly.GetManifestResourceStream(
                typeof(RnaSecondaryStructure_Turner1999_Tests).Assembly.GetManifestResourceNames()
                    .Single(n => n.EndsWith("turner1999_synthetic.par.gz", StringComparison.Ordinal)))!,
            CompressionMode.Decompress));
        return reader.ReadToEnd();
    }

    private static List<JsonElement> Oracle(string model, string kind) =>
        OracleData.ReadRows("turner1999_oracle.jsonl")
            .Where(r => r.GetProperty("model").GetString() == model && r.GetProperty("kind").GetString() == kind)
            .ToList();

    private static RnaEnergyParameters Model(string name) =>
        name == "nndb" ? T99 : RnaEnergyParameters.ParseViennaRnaParameterFile(SyntheticText(), "synthetic");

    // T99-001: MFE equals ViennaRNA 2.8.0 (-d2, noLP off, 37 °C) loaded with the same parameter file. A different
    // structure is accepted only as an equal-energy alternative (both structures evaluate to the MFE).
    // The "mfe_other" rows hold N / IUPAC and lower-case input (those bases never pair).
    [TestCase("nndb", "mfe", 2400)]
    [TestCase("synthetic", "mfe", 800)]
    [TestCase("nndb", "mfe_other", 300)]
    [TestCase("synthetic", "mfe_other", 300)]
    public void Mfe_EqualsViennaRnaWithTheSameParameters(string model, string kind, int expectedRows)
    {
        var parameters = Model(model);
        var rows = Oracle(model, kind);
        Assert.That(rows, Has.Count.EqualTo(expectedRows));
        var failures = new System.Collections.Concurrent.ConcurrentBag<string>();

        Parallel.ForEach(rows, row =>
        {
            string seq = row.GetProperty("seq").GetString()!;
            string db = row.GetProperty("db").GetString()!;
            double e = row.GetProperty("e").GetDouble();
            var mine = CalculateMfeStructure(seq, parameters);
            if (Math.Abs(mine.FreeEnergy - e) > 0.005)
                failures.Add($"{seq}: {mine.FreeEnergy} {mine.DotBracket} != {e} {db}");
            else if (mine.DotBracket != db
                     && (Math.Abs(CalculateFreeEnergy(seq, mine.DotBracket, parameters) - e) > 0.005
                         || Math.Abs(CalculateFreeEnergy(seq, db, parameters) - e) > 0.005))
                failures.Add($"{seq}: {mine.DotBracket} is not an equal-energy alternative of {db}");
        });

        Assert.That(failures, Is.Empty);
    }

    // T99-002: evaluation of given structures (Boltzmann samples and every listed special hairpin).
    [TestCase("nndb")]
    [TestCase("synthetic")]
    public void FreeEnergy_EqualsViennaRnaEvalStructure(string model)
    {
        var parameters = Model(model);
        var rows = Oracle(model, "eval");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(600));
        var failures = rows
            .Select(r => (Seq: r.GetProperty("seq").GetString()!, Db: r.GetProperty("db").GetString()!, E: r.GetProperty("e").GetDouble()))
            .Where(r => Math.Abs(CalculateFreeEnergy(r.Seq, r.Db, parameters) - r.E) > 0.005)
            .Select(r => $"{r.Seq} {r.Db}: {CalculateFreeEnergy(r.Seq, r.Db, parameters)} != {r.E}")
            .ToList();

        Assert.That(failures, Is.Empty);
    }

    // T99-003: NNDB Turner 1999 hairpin examples. The built-in set carries the published 1999 model at the
    // 0.1 kcal/mol precision of the NNDB tables (AU end penalty 0.45 → 0.5), so totals differ from the page's
    // 2-decimal arithmetic by ≤ 0.1. The ViennaRNA 2.x rules have no all-C penalty (6·0.3 + 1.6 in example 4).
    [TestCase("CACAAAAAAAUGUG", "((((......))))", -1.3)]   // NNDB −1.4: 6-nt loop
    [TestCase("CACAGGAAAUGUG", "((((.....))))", -1.9)]     // NNDB −2.0: GA first mismatch
    [TestCase("CACCGAAAGGUG", "((((....))))", -7.2)]       // NNDB −7.2: tetraloop bonus CGAAAG
    [TestCase("CACACCCCCCUGUG", "((((......))))", -1.2)]   // NNDB +2.1 with the all-C penalty 3.4
    public void NndbHairpinExamples(string seq, string db, double expected) =>
        Assert.That(CalculateFreeEnergy(seq, db, T99), Is.EqualTo(expected).Within(1e-9));

    // T99-004: NNDB bulge and internal-loop duplex examples, as the sum of their loop terms (a duplex total is
    // this sum plus the intermolecular initiation 4.09, which a single strand does not have).
    // Loops are given as (i, j, p, q) of the sequence 5'-top AAAA bottom-3'.
    [TestCase("GCCCGAAAACGGC", -5.3, new[] { 0, 12, 1, 11, 1, 11, 2, 10, 2, 10, 4, 9 })]     // bulge C: NNDB −1.2 − 4.09
    [TestCase("GAACAGAAAACUC", 1.3, new[] { 0, 12, 1, 11, 1, 11, 5, 10 })]                   // 3-nt bulge: NNDB +5.4 − 4.09
    [TestCase("CAGACGAAAACGGAUG", -5.6, new[] { 0, 15, 1, 14, 1, 14, 4, 11, 4, 11, 5, 10 })] // 2×2: NNDB −1.5 − 4.09
    [TestCase("CAGCGAAAACGGAAAGUG", 0.2, new[] { 0, 17, 1, 16, 1, 16, 3, 10, 3, 10, 4, 9 })] // 1×5: NNDB +4.2 − 4.09
    [TestCase("CAGACGAAAACGGAGUG", -2.6, new[] { 0, 16, 1, 15, 1, 15, 4, 11, 4, 11, 5, 10 })] // 2×3: NNDB +1.5 − 4.09
    public void NndbBulgeAndInternalLoopExamples(string seq, double expected, int[] loops)
    {
        double sum = 0;
        for (int k = 0; k < loops.Length; k += 4)
            sum += CalculateLoopEnergy(seq, T99, loops[k], loops[k + 1], loops[k + 2], loops[k + 3]);
        Assert.That(sum, Is.EqualTo(expected).Within(1e-9));
    }

    // T99-005: the 2004 parameter overloads are the existing 2004 functions.
    [Test]
    public void Turner2004Overloads_EqualTheDefaultFunctions()
    {
        var p = RnaEnergyParameters.Turner2004;
        var rng = new Random(2004);
        for (int k = 0; k < 100; k++)
        {
            string seq = new(Enumerable.Range(0, rng.Next(1, 80)).Select(_ => "ACGU"[rng.Next(4)]).ToArray());
            var expected = CalculateMfeStructure(seq);
            var actual = CalculateMfeStructure(seq, p);
            Assert.Multiple(() =>
            {
                Assert.That(actual.DotBracket, Is.EqualTo(expected.DotBracket));
                Assert.That(actual.FreeEnergy, Is.EqualTo(expected.FreeEnergy));
                Assert.That(CalculateMinimumFreeEnergy(seq, p), Is.EqualTo(CalculateMinimumFreeEnergy(seq)));
                Assert.That(CalculateFreeEnergy(seq, expected.DotBracket, p),
                    Is.EqualTo(CalculateFreeEnergy(seq, expected.DotBracket)));
            });
        }
    }

    // T99-006: every parameter entry point selects the same model.
    [Test]
    public void EntryPoints_AgreeUnderTurner1999()
    {
        const string seq = "GGGAGCUCAACCGUUGCGGUUAGCUAGGGAAACCCUAGCAUCGGAUCCGAUACGGCC";
        var mfe = CalculateMfeStructure(seq, T99);
        var evaluator = new LoopEvaluator(seq, T99);
        var window = CalculateWindowMfe(seq, T99, minWindow: seq.Length, maxWindow: seq.Length, step: 1).Single();
        Assert.Multiple(() =>
        {
            Assert.That(CalculateMinimumFreeEnergy(seq, T99), Is.EqualTo(mfe.FreeEnergy));
            Assert.That(PredictStructureMfe(seq, T99).MinimumFreeEnergy, Is.EqualTo(mfe.FreeEnergy));
            Assert.That(window.FreeEnergy, Is.EqualTo(mfe.FreeEnergy));
            Assert.That(window.Structure.DotBracket, Is.EqualTo(mfe.DotBracket));
            Assert.That(evaluator.Energy(1, seq.Length - 2), Is.EqualTo(CalculateLoopEnergy(seq, T99, 1, seq.Length - 2)));
        });
    }

    // T99-007: minLoopSize above the sequence length leaves only the open chain (request 3b), for the new overloads.
    [Test]
    public void HugeMinLoopSize_IsTheOpenChain_ForParameterOverloads()
    {
        const string seq = "GGGAAACCC";
        Assert.Multiple(() =>
        {
            Assert.That(CalculateMinimumFreeEnergy(seq, T99, int.MaxValue), Is.Zero);
            Assert.That(CalculateMfeStructure(seq, T99, int.MaxValue).DotBracket, Is.EqualTo("........."));
            Assert.That(PredictStructureMfe(seq, T99, int.MaxValue).BasePairs, Is.Empty);
            Assert.That(CalculateWindowMfe(seq, T99, 9, 9, 1, int.MaxValue).Single().FreeEnergy, Is.Zero);
        });
    }

    // T99-008: ΔG(T) = ΔH − T·ΔS is linear in T for a parameter-file model (no truncation to whole dcal/mol).
    [Test]
    public void FreeEnergy_IsLinearInTemperature()
    {
        const string seq = "GCGCUUCGGCGC";
        const string db = "((((....))))";
        double low = CalculateFreeEnergy(seq, db, T99, 309.15);
        double mid = CalculateFreeEnergy(seq, db, T99);
        double high = CalculateFreeEnergy(seq, db, T99, 311.15);
        Assert.That(high - mid, Is.EqualTo(mid - low).Within(1e-9));
    }

    // T99-009: the file reader accepts ViennaRNA's symbolic DEF (= −50) and the 2.8 "internal" section names.
    [Test]
    public void Parser_AcceptsViennaRnaSymbolsAndSectionSpellings()
    {
        string text = SyntheticText();
        var reference = RnaEnergyParameters.ParseViennaRnaParameterFile(text);
        var renamed = RnaEnergyParameters.ParseViennaRnaParameterFile(text.Replace("interior", "internal"));
        const string seq = "GGGAGCUCAACCGUUGCGGUUAGCUAGGGAAACCCUAGC";
        Assert.That(CalculateMinimumFreeEnergy(seq, renamed), Is.EqualTo(CalculateMinimumFreeEnergy(seq, reference)));

        // The NINIO slope written as DEF reads as -50.
        string WithNinio(string m) => System.Text.RegularExpressions.Regex.Replace(text, @"(# NINIO\n(?:/\*.*?\*/\n)?)\s*-?\d+", "${1}" + m);
        var def = RnaEnergyParameters.ParseViennaRnaParameterFile(WithNinio("DEF"));
        var minus50 = RnaEnergyParameters.ParseViennaRnaParameterFile(WithNinio("-50"));
        const string loop = "GGAGGGAAACCAAACC"; // 1x3 internal loop: the asymmetry term applies
        const string db = "((.((....))...))";
        Assert.That(WithNinio("DEF"), Is.Not.EqualTo(text));
        Assert.That(CalculateFreeEnergy(loop, db, def), Is.EqualTo(CalculateFreeEnergy(loop, db, minus50)));
        Assert.That(CalculateFreeEnergy(loop, db, def), Is.Not.EqualTo(CalculateFreeEnergy(loop, db, reference)));
    }

    // T99-011: a special hairpin listed twice takes its first entry, as ViennaRNA does.
    [Test]
    public void Parser_DuplicateSpecialHairpin_FirstEntryWins()
    {
        var duplicated = RnaEnergyParameters.ParseViennaRnaParameterFile(
            SyntheticText().Replace("# Tetraloops\n", "# Tetraloops\nGGGGAC -900 0\nGGGGAC 900 0\n"));
        var first = RnaEnergyParameters.ParseViennaRnaParameterFile(
            SyntheticText().Replace("# Tetraloops\n", "# Tetraloops\nGGGGAC -900 0\n"));
        Assert.That(CalculateLoopEnergy("GGGGAC", duplicated, 0, 5), Is.EqualTo(-9.0));
        Assert.That(CalculateLoopEnergy("GGGGAC", first, 0, 5), Is.EqualTo(-9.0));
    }

    // T99-010: malformed files and null arguments are rejected.
    // ViennaRNA 2.7.2 distributes rna_turner2004.par without lxc on the Misc line, and dna_mathews2004.par with a
    // comment line before the first section that ends in "/*"; its reader accepts both.
    [Test]
    public void Parser_AcceptsTheShapesOfViennaRnaDistributedFiles()
    {
        string text = SyntheticText();
        var reference = RnaEnergyParameters.ParseViennaRnaParameterFile(text);
        var noLxc = System.Text.RegularExpressions.Regex.Replace(text, @"(# Misc\s*\n(?:\s*-?\d+){4})[^\n]*", "$1");
        Assert.That(noLxc, Is.Not.EqualTo(text));
        var commented = text.Replace("# stack\n", "/* stacking enthalpies not symmetric in SOURCE!!! /*\n\n# stack\n");
        Assert.That(commented, Is.Not.EqualTo(text));

        const string seq = "GGGGAAAACCCCAUAUGGGAAACCCAUAUAGCGCAAUUGCGC";
        double expected = CalculateMinimumFreeEnergy(seq, reference);
        Assert.Multiple(() =>
        {
            Assert.That(CalculateMinimumFreeEnergy(seq,
                RnaEnergyParameters.ParseViennaRnaParameterFile(noLxc)), Is.EqualTo(expected));
            Assert.That(CalculateMinimumFreeEnergy(seq,
                RnaEnergyParameters.ParseViennaRnaParameterFile(commented)), Is.EqualTo(expected));
        });
    }

    [Test]
    public void Parser_RejectsMalformedFiles()
    {
        string text = SyntheticText();
        Assert.Multiple(() =>
        {
            Assert.That(() => RnaEnergyParameters.ParseViennaRnaParameterFile(null!), NUnit.Framework.Throws.ArgumentNullException);
            Assert.That(() => RnaEnergyParameters.ParseViennaRnaParameterFile("# stack\n"), NUnit.Framework.Throws.TypeOf<FormatException>());
            Assert.That(() => RnaEnergyParameters.ParseViennaRnaParameterFile(text.Replace("# dangle5\n", "# dangle9\n")),
                NUnit.Framework.Throws.TypeOf<FormatException>());
            Assert.That(() => RnaEnergyParameters.ParseViennaRnaParameterFile(text.Replace("# NINIO\n", "# NINIO\nabc ")),
                NUnit.Framework.Throws.TypeOf<FormatException>());
            Assert.That(() => RnaEnergyParameters.ParseViennaRnaParameterFile(text.Replace("#END", "")),
                NUnit.Framework.Throws.TypeOf<FormatException>(), "a truncated file has no #END");
            Assert.That(() => RnaEnergyParameters.ParseViennaRnaParameterFile(text + "\n# NINIO\n1 2 3\n"),
                NUnit.Framework.Throws.Nothing, "content after #END is ignored");
            Assert.That(() => RnaEnergyParameters.ParseViennaRnaParameterFile("## RNAfold parameter file v2.0\n# stack\n/* /* "),
                NUnit.Framework.Throws.TypeOf<FormatException>(), "unterminated comment");
            Assert.That(() => CalculateMfeStructure("GGGAAACCC", (RnaEnergyParameters)null!), NUnit.Framework.Throws.ArgumentNullException);
        });
    }
}
