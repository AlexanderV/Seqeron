// ANNOT-CODING-001 - built-in clean-room CPAT models (CpatModel.BuiltIn("human" | "mouse" | "fly"), ToModelText / ParseModel), B11 F66 / F68
// Evidence: docs/Evidence/ANNOT-CODING-001-Evidence.md (F66, F68, F76), Data/cpat_{human,mouse,fly,zebrafish}_model.LICENSE.md
// TestSpec: tests/TestSpecs/ANNOT-CODING-001.md (8.4)
// Oracle: the model was trained from GENCODE v50 (open access) by CpatModel.Train; the expected values come from independent runs of
// CPAT 3.0.5 (`make_hexamer_tab`, `make_logitModel` -> R glm, `cpat` CLI) on the same files and from a Python TG-ROC over R predict() output.
// CPAT's own prebuilt (GPL) tables are not used anywhere in the library or the tests.
// Mouse (GENCODE vM39) and fly (Ensembl 116 / FlyBase BDGP6.54) are the same pipeline (F68); their expected coefficients come from R make_logitModel
// (`make_logitModel -t TAG,TAA,TGA`: the 3.0.5 default stop list "TAG, TAA, TGA" keeps the blanks and only TAG stops an ORF) on the same training sets.
// Zebrafish (Ensembl 116 GRCz11 + NCBI RefSeq RS_2024_08 GRCz11, F76) is checked the same way (R coefficients, make_hexamer_tab rows, 8 held-out transcripts + 1 without ORF).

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

    private static IEnumerable<string[]> OracleRows(string organism = "human")
    {
        string resource = organism == "human" ? OracleResource : $"Seqeron.Genomics.Tests.TestData.Cpat.builtin_{organism}_oracle.tsv";
        using Stream stream = typeof(GenomeAnnotator_CpatBuiltInModel_Tests).Assembly.GetManifestResourceStream(resource)!;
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
        var ex = Assert.Throws<ArgumentException>(() => CpatModel.BuiltIn("rat"))!;
        Assert.That(ex.Message, Does.Contain("human").And.Contain("mouse").And.Contain("fly").And.Contain("zebrafish"));
        Assert.Throws<ArgumentNullException>(() => CpatModel.BuiltIn(null!));
        Assert.That(CpatModel.BuiltInNames, Is.EqualTo(new[] { "human", "mouse", "fly", "zebrafish" }));
    }

    // ---- F68: mouse (GENCODE vM39) and fly (Ensembl 116 / FlyBase BDGP6.54), same pipeline ----

    [TestCase("mouse", -5.5412853150904349, 5.4875384546521818e-06, 0.0071690260412843329, 1.3659693967873037, 7.3370430333580323, 0.41002215504584344)]
    [TestCase("fly", -2.6568480635585838, -0.0018623116555986276, 0.0093461722709527427, -0.249621095050645, 6.7447980389206679, 0.3626090619543476)]
    [TestCase("zebrafish", -4.0512126142936138, -0.00023011151694846439, 0.0050473423839660202, 0.24110733660284084, 7.3075921185347994, 0.4250005915444752)]
    public void BuiltIn_MouseFly_CoefficientsAndCutoff_MatchIndependentFit(string name, double b0, double b1, double b2, double b3, double b4, double cutoff)
    {
        // R make_logitModel glm on the same training set (coefficients agree to ~1e-12 relative); cutoff = TG-ROC recomputed in Python from R predict():
        // mouse Se 0.95360974, Sp 0.95369395; fly Se 0.96043521, Sp 0.96063777; zebrafish Se 0.94582153, Sp 0.94573367 (F76, deviance 2315.75429862).
        // Zebrafish: our fit differs from R's in the 10th digit (IRLS stopping rule), so its cutoff is compared to 1e-10.
        var m = CpatModel.BuiltIn(name);
        Assert.That(m.Intercept, Is.EqualTo(b0).Within(1e-9));
        Assert.That(m.MrnaLengthCoefficient, Is.EqualTo(b1).Within(1e-11));
        Assert.That(m.OrfLengthCoefficient, Is.EqualTo(b2).Within(1e-11));
        Assert.That(m.FickettCoefficient, Is.EqualTo(b3).Within(1e-9));
        Assert.That(m.HexamerCoefficient, Is.EqualTo(b4).Within(1e-9));
        Assert.That(m.CodingProbabilityCutoff, Is.EqualTo(cutoff).Within(name == "zebrafish" ? 1e-10 : 1e-12));
    }

    [TestCase("mouse", 0.0004825221921954026, 0.0018971386154207697, 0.0005079314569409394)]
    [TestCase("fly", 0.000479256681198271, 0.0024754804245953337, 0.000964195745316521)]
    [TestCase("zebrafish", 0.0006386037448911701, 0.002482360828634314, 0.0008847422182900346)]
    public void BuiltIn_MouseFly_Tables_HaveAllHexamersAndSumToOne(string name, double codingAaaaaa, double noncodingAaaaaa, double noncodingAaaaac)
    {
        var m = CpatModel.BuiltIn(name);
        Assert.That(m.CodingHexamerFrequencies, Has.Count.EqualTo(4096));
        Assert.That(m.NoncodingHexamerFrequencies, Has.Count.EqualTo(4096));
        Assert.That(m.CodingHexamerFrequencies.Values.Sum(), Is.EqualTo(1.0).Within(1e-9));
        Assert.That(m.NoncodingHexamerFrequencies.Values.Sum(), Is.EqualTo(1.0).Within(1e-9));
        // spot values of make_hexamer_tab on the training set (byte-identical to the shipped rows)
        Assert.That(m.CodingHexamerFrequencies["AAAAAA"], Is.EqualTo(codingAaaaaa).Within(1e-18));
        Assert.That(m.NoncodingHexamerFrequencies["AAAAAA"], Is.EqualTo(noncodingAaaaaa).Within(1e-18));
        Assert.That(m.NoncodingHexamerFrequencies["AAAAAC"], Is.EqualTo(noncodingAaaaac).Within(1e-18));
    }

    [TestCase("mouse")]
    [TestCase("fly")]
    [TestCase("zebrafish")]
    public void BuiltIn_MouseFly_MatchesCpatCliOnHeldOutTranscripts(string name)
    {
        var model = CpatModel.BuiltIn(name);
        int checkedRows = 0, noOrf = 0;
        foreach (var f in OracleRows(name))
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
            Assert.That(c.CodingProbability, Is.EqualTo(double.Parse(f[9], CultureInfo.InvariantCulture)).Within(name == "zebrafish" ? 1e-10 : 1e-11), f[0]);   // zebrafish: our IRLS and R glm coefficients differ in the 10th digit
            Assert.That(c.IsCoding, Is.EqualTo(c.CodingProbability >= model.CodingProbabilityCutoff), f[0]);
            checkedRows++;
        }

        Assert.That(checkedRows, Is.EqualTo(8));
        Assert.That(noOrf, Is.EqualTo(1));
    }

    [TestCase("mouse")]
    [TestCase("fly")]
    [TestCase("zebrafish")]
    public void BuiltIn_MouseFly_NameIsCaseInsensitive_AndRoundTrips(string name)
    {
        var m = CpatModel.BuiltIn(name.ToUpperInvariant());
        var back = CpatModel.ParseModel(m.ToModelText());
        Assert.That(back.CodingProbabilityCutoff, Is.EqualTo(CpatModel.BuiltIn(name).CodingProbabilityCutoff));
        Assert.That(back.ToHexamerTable(), Is.EqualTo(m.ToHexamerTable()));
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
