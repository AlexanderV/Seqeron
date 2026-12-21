// ANNOT-CODING-001 - built-in clean-room CPAT model (CpatModel.BuiltIn("human"), ToModelText / ParseModel), B11 F66
// Evidence: docs/Evidence/ANNOT-CODING-001-Evidence.md (F66), Data/cpat_human_model.LICENSE.md
// TestSpec: tests/TestSpecs/ANNOT-CODING-001.md (8.4)
// Oracle: the model was trained from GENCODE v50 (open access) by CpatModel.Train; the expected values come from independent runs of
// CPAT 3.0.5 (`make_hexamer_tab`, `make_logitModel` -> R glm, `cpat` CLI) on the same files and from a Python TG-ROC over R predict() output.
// CPAT's own prebuilt (GPL) tables are not used anywhere in the library or the tests.

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.Linq;
using Seqeron.Genomics.Annotation;
using static Seqeron.Genomics.Annotation.GenomeAnnotator;

[TestFixture]
public class GenomeAnnotator_CpatBuiltInModel_Tests
{
    private const string OracleResource = "Seqeron.Genomics.Tests.TestData.Cpat.builtin_human_oracle.tsv";

    private static IEnumerable<string[]> OracleRows()
    {
        using Stream stream = typeof(GenomeAnnotator_CpatBuiltInModel_Tests).Assembly.GetManifestResourceStream(OracleResource)!;
        using var reader = new StreamReader(stream);
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0 && line[0] != '#') yield return line.Split('\t');
    }

    [Test]
    public void BuiltIn_Human_CoefficientsAndCutoff_MatchIndependentFit()
    {
        // R make_logitModel glm on the same GENCODE training set (ours.logit.RData): coefficients to 1e-12 relative; our fit differs in the 13th digit.
        var m = CpatModel.BuiltIn("human");
        Assert.That(m.Intercept, Is.EqualTo(-5.9732411696001435).Within(1e-9));
        Assert.That(m.MrnaLengthCoefficient, Is.EqualTo(-9.8895674905738508e-05).Within(1e-12));
        Assert.That(m.OrfLengthCoefficient, Is.EqualTo(6.9053886414320760e-03).Within(1e-11));
        Assert.That(m.FickettCoefficient, Is.EqualTo(2.2724326252589400).Within(1e-9));
        Assert.That(m.HexamerCoefficient, Is.EqualTo(5.2847195471891011).Within(1e-9));
        // TG-ROC (argmin |Se - Sp| over the training probabilities) recomputed in Python from R predict(): 0.389663335297573; Se 0.94855626, Sp 0.94857303.
        Assert.That(m.CodingProbabilityCutoff, Is.EqualTo(0.389663335297573).Within(1e-12));
    }

    [Test]
    public void BuiltIn_Human_Tables_HaveAllHexamersAndSumToOne()
    {
        var m = CpatModel.BuiltIn("human");
        Assert.That(m.CodingHexamerFrequencies, Has.Count.EqualTo(4096));
        Assert.That(m.NoncodingHexamerFrequencies, Has.Count.EqualTo(4096));
        Assert.That(m.CodingHexamerFrequencies.Values.Sum(), Is.EqualTo(1.0).Within(1e-9));
        Assert.That(m.NoncodingHexamerFrequencies.Values.Sum(), Is.EqualTo(1.0).Within(1e-9));
        // spot values of make_hexamer_tab on the training set (byte-identical to the shipped rows)
        Assert.That(m.CodingHexamerFrequencies["AAAAAA"], Is.EqualTo(0.000650489895396842).Within(1e-18));
        Assert.That(m.NoncodingHexamerFrequencies["AAAAAA"], Is.EqualTo(0.002125382865136333).Within(1e-18));
        Assert.That(m.NoncodingHexamerFrequencies["AAAAAC"], Is.EqualTo(0.0005363771104411492).Within(1e-18));
    }

    [Test]
    public void BuiltIn_Human_MatchesCpatCliOnHeldOutTranscripts()
    {
        var model = CpatModel.BuiltIn("human");
        int checkedRows = 0, noOrf = 0;
        foreach (var f in OracleRows())
        {
            var (candidates, best) = PredictCodingProbabilityWithBest(f[1], model);
            if (f[2] == "NA")
            {
                Assert.That(best, Is.EqualTo(-1), f[0]);
                noOrf++;
                continue;
            }

            var c = candidates[best];
            Assert.That(c.Strand.ToString(), Is.EqualTo(f[2]), f[0]);
            Assert.That(c.Frame, Is.EqualTo(int.Parse(f[3], CultureInfo.InvariantCulture)), f[0]);
            Assert.That(c.Start, Is.EqualTo(int.Parse(f[4], CultureInfo.InvariantCulture)), f[0]);
            Assert.That(c.End, Is.EqualTo(int.Parse(f[5], CultureInfo.InvariantCulture)), f[0]);
            Assert.That(c.OrfLength, Is.EqualTo(int.Parse(f[6], CultureInfo.InvariantCulture)), f[0]);
            Assert.That(c.FickettScore, Is.EqualTo(double.Parse(f[7], CultureInfo.InvariantCulture)).Within(1e-12), f[0]);
            Assert.That(c.HexamerScore, Is.EqualTo(double.Parse(f[8], CultureInfo.InvariantCulture)).Within(1e-12), f[0]);
            Assert.That(c.CodingProbability, Is.EqualTo(double.Parse(f[9], CultureInfo.InvariantCulture)).Within(1e-11), f[0]);
            Assert.That(c.IsCoding, Is.EqualTo(c.CodingProbability >= model.CodingProbabilityCutoff), f[0]);
            checkedRows++;
        }

        Assert.That(checkedRows, Is.EqualTo(8));
        Assert.That(noOrf, Is.EqualTo(1));
    }

    [TestCase("human")]
    [TestCase("HUMAN")]
    [TestCase(" Human ")]
    public void BuiltIn_NameIsCaseInsensitiveAndTrimmed(string name) =>
        Assert.That(CpatModel.BuiltIn(name).CodingProbabilityCutoff, Is.EqualTo(0.389663335297573).Within(1e-12));

    [Test]
    public void BuiltIn_UnknownName_ThrowsAndListsNames()
    {
        var ex = Assert.Throws<ArgumentException>(() => CpatModel.BuiltIn("mouse"))!;
        Assert.That(ex.Message, Does.Contain("human"));
        Assert.Throws<ArgumentNullException>(() => CpatModel.BuiltIn(null!));
        Assert.That(CpatModel.BuiltInNames, Is.EqualTo(new[] { "human" }));
    }

    [Test]
    public void ToModelText_ParseModel_RoundTripsExactly()
    {
        var m = CpatModel.BuiltIn("human");
        var back = CpatModel.ParseModel(m.ToModelText());
        Assert.That(back.Intercept, Is.EqualTo(m.Intercept));
        Assert.That(back.MrnaLengthCoefficient, Is.EqualTo(m.MrnaLengthCoefficient));
        Assert.That(back.OrfLengthCoefficient, Is.EqualTo(m.OrfLengthCoefficient));
        Assert.That(back.FickettCoefficient, Is.EqualTo(m.FickettCoefficient));
        Assert.That(back.HexamerCoefficient, Is.EqualTo(m.HexamerCoefficient));
        Assert.That(back.CodingProbabilityCutoff, Is.EqualTo(m.CodingProbabilityCutoff));
        Assert.That(back.ToHexamerTable(), Is.EqualTo(m.ToHexamerTable()));
    }

    [Test]
    public void ParseModel_SmallModel_ReadsCommentsAndSections()
    {
        var m = CpatModel.ParseModel(new[]
        {
            "# comment", "@coefficients", "intercept\t-1.5", "mrna_length\t0.001", "orf_length\t0.01", "fickett\t2", "hexamer\t3", "cutoff\t0.4", "",
            "@hexamers", "hexamer\tcoding\tnoncoding", "AAAAAA\t0.25\t0.125",
        });
        Assert.That(m.Intercept, Is.EqualTo(-1.5));
        Assert.That(m.MrnaLengthCoefficient, Is.EqualTo(0.001));
        Assert.That(m.CodingProbabilityCutoff, Is.EqualTo(0.4));
        Assert.That(m.CodingHexamerFrequencies["AAAAAA"], Is.EqualTo(0.25));
        Assert.That(m.NoncodingHexamerFrequencies["AAAAAA"], Is.EqualTo(0.125));
    }

    [Test]
    public void ParseModel_MalformedInput_Throws()
    {
        const string coef = "intercept\t1";
        Assert.Throws<ArgumentNullException>(() => CpatModel.ParseModel(null!));
        Assert.Throws<FormatException>(() => CpatModel.ParseModel(new[] { "@unknown" }));
        Assert.Throws<FormatException>(() => CpatModel.ParseModel(new[] { coef }));                                  // row before a section
        Assert.Throws<FormatException>(() => CpatModel.ParseModel(new[] { "@coefficients", coef, coef }));           // duplicate
        Assert.Throws<FormatException>(() => CpatModel.ParseModel(new[] { "@coefficients", "bogus\t1" }));          // unknown name
        Assert.Throws<FormatException>(() => CpatModel.ParseModel(new[] { "@coefficients", "intercept 1" }));        // not tab separated
        Assert.Throws<FormatException>(() => CpatModel.ParseModel(new[] { "@coefficients", coef, "@hexamers", "AAAAAA\t1\t1" })); // missing coefficients
        Assert.Throws<FormatException>(() => CpatModel.ParseModel(new[]
        {
            "@coefficients", "intercept\t1", "mrna_length\t1", "orf_length\t1", "fickett\t1", "hexamer\t1", "cutoff\t0.5",
        }));                                                                                                         // no hexamer rows
    }
}
