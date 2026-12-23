// PROTMOTIF-HMM-001 — Plan7ProfileHmm.Parse / ParseAll against the HMMER3 ASCII format: header lines, thresholds, E-value calibration,
// COMPO, model length and multi-profile files. Sources: HMMER User's Guide v3.4 "HMMER profile HMM files" ("GA <f> <f>"; "All three lines
// or none of them must be present"; "A profile file consists of one or more profiles") and read_asc30hmm in hmmer-3.4 src/p7_hmmfile.c.
// Every malformed variant below was run through the real hmmsearch 3.4.

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
[Category("PROTMOTIF-HMM-001")]
public class Plan7ProfileHmm_ParseCalibration_Tests
{
    private static string ReadEmbedded(string fileName)
    {
        var asm = typeof(Plan7ProfileHmm).Assembly;
        string resourceName = $"Seqeron.Genomics.Analysis.Resources.{fileName}";
        using var stream = asm.GetManifestResourceStream(resourceName)
            ?? throw new InvalidOperationException($"Missing embedded resource: {resourceName}");
        using var reader = new System.IO.StreamReader(stream);
        return reader.ReadToEnd();
    }

    private const string Sh3 = "PF00018_SH3_1.hmm";

    // hmmsearch 3.4 --max stops on each of these ("bad file format", "unrecognized" format tag, or a failed malloc for the two oversized LENG values).
    // Before the B14 review Parse accepted the one-number GA line and the incomplete STATS block (as an uncalibrated model).
    [TestCase("GA    22.9 22.9;", "GA    22.9;", "GA", TestName = "Parse_SingleGaValue_Throws")]
    [TestCase("STATS LOCAL FORWARD   -4.5735  0.71923\n", "", "STATS", TestName = "Parse_MissingStatsLine_Throws")]
    [TestCase("STATS LOCAL VITERBI", "STATS GLOBAL VITERBI", "STATS", TestName = "Parse_GlobalStatsLine_Throws")]
    [TestCase("STATS LOCAL VITERBI", "STATS LOCAL GUMBEL", "STATS", TestName = "Parse_UnknownStatsDistribution_Throws")]
    [TestCase("LENG  48", "LENG  47", "closing '//'", TestName = "Parse_LengthBelowNodeCount_Throws")]
    [TestCase("NAME  SH3_1\n", "", "NAME", TestName = "Parse_MissingName_Throws")]
    [TestCase("HMMER3/f", "HMMER3/g", "HMMER3/a", TestName = "Parse_UnknownFormatRevision_Throws")]
    [TestCase("LENG  48", "LENG  49", "Truncated", TestName = "Parse_LengthAboveNodeCount_Throws")]
    [TestCase("LENG  48", "LENG  2147483647", "Truncated", TestName = "Parse_HugeLength_ThrowsWithoutAllocating")]
    [TestCase("LENG  48", "LENG  99999999999", "LENG", TestName = "Parse_OverflowingLength_Throws")]
    public void Parse_FormatViolation_ThrowsFormatException(string original, string replacement, string expectedInMessage)
    {
        string text = ReadEmbedded(Sh3).Replace("\r\n", "\n");
        Assert.That(text, Does.Contain(original));

        var ex = Assert.Throws<FormatException>(() => Plan7ProfileHmm.Parse(text.Replace(original, replacement)));

        Assert.That(ex!.Message, Does.Contain(expectedInMessage));
    }

    // "lambda values must be positive"; parameters are negative natural-log probabilities, so a negative field would be P > 1.
    // Deliberately stricter than hmmsearch 3.4, which runs these three files.
    [TestCase("STATS LOCAL MSV       -8.1284  0.71923", "STATS LOCAL MSV       -8.1284  -0.71923")]
    [TestCase("  COMPO   2.60270", "  COMPO   -2.60270")]
    [TestCase("  COMPO   2.60270", "  COMPO   nan")]
    public void Parse_ImpossibleValue_ThrowsFormatException(string original, string replacement)
    {
        string text = ReadEmbedded(Sh3);
        Assert.That(text, Does.Contain(original));
        Assert.Throws<FormatException>(() => Plan7ProfileHmm.Parse(text.Replace(original, replacement)));
    }

    [Test]
    public void Parse_CutoffLines_ReadsSequenceAndDomainValues()
    {
        var hmm = Plan7ProfileHmm.Parse(ReadEmbedded("PF00400_WD40.hmm")); // GA 27 12.1; TC 27 12.1; NC 26.9 12;
        Assert.Multiple(() =>
        {
            Assert.That(hmm.GatheringThreshold, Is.EqualTo(27.0));
            Assert.That(hmm.GatheringCutoff, Is.EqualTo(new Plan7ProfileHmm.BitCutoff(27, 12.1)));
            Assert.That(hmm.TrustedCutoff, Is.EqualTo(new Plan7ProfileHmm.BitCutoff(27, 12.1)));
            Assert.That(hmm.NoiseCutoff, Is.EqualTo(new Plan7ProfileHmm.BitCutoff(26.9, 12)));
        });
    }

    // Header lines of `hmmconvert --outfmt 3/a PF00018_SH3_1.hmm` (HMMER 3.4): one lambda, one mu for MSV and Viterbi, one tau.
    [Test]
    public void Parse_Format3a_ReadsItsStatsLines()
    {
        string text = ReadEmbedded(Sh3).Replace("\r\n", "\n").Replace("HMMER3/f", "HMMER3/a")
            .Replace("STATS LOCAL MSV       -8.1284  0.71923\n", "STATS LOCAL     VLAMBDA 0.719230\n")
            .Replace("STATS LOCAL VITERBI   -8.2932  0.71923\n", "STATS LOCAL         VMU -8.128400\n")
            .Replace("STATS LOCAL FORWARD   -4.5735  0.71923\n", "STATS LOCAL        FTAU -4.573500\n");

        Assert.That(Plan7ProfileHmm.Parse(text).Statistics,
            Is.EqualTo(new Plan7ProfileHmm.ScoreStatistics(-8.1284, 0.71923, -8.1284, 0.71923, -4.5735, 0.71923)));
    }

    // p7_hmm_SetComposition is what hmmbuild stored on the COMPO line, so recomputing it must give the bias filter the same composition
    // (within 1e-3 nats: the file has 5 decimals). Before the B14 review a missing COMPO line used to mean a uniform composition.
    [TestCase("PF00018_SH3_1.hmm")]
    [TestCase("PF00595_PDZ.hmm")]
    [TestCase("PF00400_WD40.hmm")]
    public void Parse_WithoutCompoLine_UsesTheModelComposition(string resource)
    {
        string text = ReadEmbedded(resource);
        string without = string.Join('\n', text.Split('\n').Where(l => !l.TrimStart().StartsWith("COMPO", StringComparison.Ordinal)));
        const string protein = "MSSSSSGGGGGGSSSSSAADDDDWDDLLWWKKPPPPPPPPPWWDDGGSSVVLLIIEEKKRRDDTTSSGGHHTTWWAACCDDEEFFGG";

        Assert.That(Plan7ProfileHmm.Parse(without).BiasFilterScore(protein),
            Is.EqualTo(Plan7ProfileHmm.Parse(text).BiasFilterScore(protein)).Within(1e-3));
    }

    [Test]
    public void ParseAll_ConcatenatedProfiles_ReturnsThemInOrder()
    {
        string file = ReadEmbedded("PF00018_SH3_1.hmm") + "\n" + ReadEmbedded("PF00400_WD40.hmm") + ReadEmbedded("PF00595_PDZ.hmm");
        using var reader = new StringReader(file);

        var all = Plan7ProfileHmm.ParseAll(reader).ToList();

        Assert.That(all.Select(h => (h.Name, h.Accession, h.Length)), // hmmstat 3.4 on the same file
            Is.EqualTo(new[] { ("SH3_1", "PF00018.35", 48), ("WD40", "PF00400.39", 39), ("PDZ", "PF00595.30", 81) }));
        Assert.That(Plan7ProfileHmm.Parse(file).Name, Is.EqualTo("SH3_1"), "Parse returns the first profile");
        Assert.That(Plan7ProfileHmm.ParseAll(new StringReader("\n")), Is.Empty);
        Assert.Throws<ArgumentNullException>(() => Plan7ProfileHmm.ParseAll(null!));
    }

    // Sanity counterpart: the unmodified profile DOES carry all three STATS lines → calibrated.
    [Test]
    public void Parse_AllThreeStatsLines_ModelIsCalibrated()
    {
        var hmm = Plan7ProfileHmm.Parse(ReadEmbedded("PF00018_SH3_1.hmm"));
        Assert.That(hmm.Statistics, Is.Not.Null, "all three STATS lines present → calibrated");
    }

    // A profile row with too few numeric fields is rejected with a message reporting how many were
    // actually found: Math.Max(0, toks.Length - skipFirst). Truncate the COMPO line (skipFirst=1,
    // count=20) to 5 numbers → "found only 5". A mutant that ADDs skipFirst would report 7.
    [Test]
    public void Parse_TruncatedCompoRow_ReportsCorrectFieldCount()
    {
        var lines = new List<string>(ReadEmbedded("PF00018_SH3_1.hmm").Split('\n'));
        int idx = lines.FindIndex(l => l.TrimStart().StartsWith("COMPO"));
        Assert.That(idx, Is.GreaterThanOrEqualTo(0), "PF00018 has a COMPO line");
        var toks = lines[idx].Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
        lines[idx] = string.Join("  ", toks[0], toks[1], toks[2], toks[3], toks[4], toks[5]); // COMPO + 5
        var text = string.Join("\n", lines);

        var ex = Assert.Throws<FormatException>(() => Plan7ProfileHmm.Parse(text));
        Assert.That(ex!.Message, Does.Contain("found only 5"),
            "5 numeric fields after the COMPO token must be reported as 'found only 5'");
    }
}
