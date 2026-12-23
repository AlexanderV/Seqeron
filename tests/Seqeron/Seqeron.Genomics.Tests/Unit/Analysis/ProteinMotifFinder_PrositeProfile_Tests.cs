// PROTMOTIF-PROSITE-001 — PROSITE generalized profiles
// Oracles, run as programs: pfscan 2.3 (pftools 3.2.12) and ps_scan.pl 1.91
//         (tools/review/oracles/B14/prosite_profile_pfscan_oracle.py, prosite_profile_ps_scan_oracle.py).
using System.Globalization;
using Seqeron.Genomics.Tests.Helpers;
using static Seqeron.Genomics.Analysis.ProteinMotifFinder;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

/// <summary>
/// Tests of <see cref="PrositeProfile"/>, <see cref="LoadPrositeProfiles"/> and <c>FindPrositeProfileMatches</c>.
/// </summary>
[TestFixture]
public class ProteinMotifFinder_PrositeProfile_Tests
{
    private const string SyntaxExamples = "prosite_profile_syntax_examples";
    private const string Synthetic = "prosite_profile_synthetic";

    private static IReadOnlyList<PrositeProfileEntry> Load(string file) =>
        LoadPrositeProfiles(ReadPrositeEntries(new StringReader(OracleData.ReadAllText(file + ".dat"))));

    private static List<(string Name, string Sequence)> ReadSequences(string file) =>
        OracleData.ReadAllText(file).Split('>', StringSplitOptions.RemoveEmptyEntries).Select(record =>
        {
            string[] lines = record.Split('\n');
            return (lines[0].Split(' ')[0], string.Concat(lines.Skip(1)));
        }).ToList();

    private static string Number(double value) => value.ToString("F3", CultureInfo.InvariantCulture);

    #region pfscan

    [TestCase(SyntaxExamples, SyntaxExamples + ".fa", "-C0", 4)]
    [TestCase(SyntaxExamples, SyntaxExamples + ".fa", "-C-1", 4)]
    [TestCase(SyntaxExamples, SyntaxExamples + ".fa", "-C-1 -r", 4)]
    [TestCase(SyntaxExamples, SyntaxExamples + ".fa", "-C-1 -u", 3)]
    [TestCase(Synthetic, "prosite_profile_sequences.fa", "-C0", 131)]
    [TestCase(Synthetic, "prosite_profile_sequences.fa", "-C-1", 191)]
    [TestCase(Synthetic, "prosite_profile_sequences.fa", "-C-1 -r", 190)]
    [TestCase(Synthetic, "prosite_profile_sequences.fa", "-C-1 -u", 83)]
    public void FindMatches_EqualsPfscan(string profiles, string sequences, string pfscanOptions, int matchCount)
    {
        string[] words = pfscanOptions.Split(' ');
        var options = new PrositeProfileScanOptions(
            Level: int.Parse(words[0][2..], CultureInfo.InvariantCulture),
            UseRawScores: words.Contains("-r"),
            BestOnly: words.Contains("-u"));
        var loaded = Load(profiles);

        var actual =
            from s in ReadSequences(sequences)
            from p in loaded
            from m in p.Profile.FindMatches(s.Sequence, options)
            select Format(pfscanOptions, p, s.Name, m);

        string[] expected = Oracle(profiles, pfscanOptions);
        Assert.Multiple(() =>
        {
            Assert.That(expected, Has.Length.EqualTo(matchCount));
            Assert.That(actual, Is.EquivalentTo(expected));
        });
    }

    // pfscan stops with "Illegal alignment" on some pairs without a sensible match; those are not in the oracle.
    [TestCase(SyntaxExamples, SyntaxExamples + ".fa", 8)]
    [TestCase(Synthetic, "prosite_profile_sequences.fa", 1030)]
    public void FindBestMatch_EqualsPfscanA(string profiles, string sequences, int pairCount)
    {
        var loaded = Load(profiles);
        var actual = (
            from s in ReadSequences(sequences)
            from p in loaded
            let m = p.Profile.FindBestMatch(s.Sequence)
            where m is not null
            select Format("-a", p, s.Name, m)).ToHashSet();

        string[] expected = Oracle(profiles, "-a");
        Assert.Multiple(() =>
        {
            Assert.That(expected, Has.Length.EqualTo(pairCount));
            Assert.That(expected.Where(line => !actual.Contains(line)), Is.Empty);
        });
    }

    private static string[] Oracle(string profiles, string options) =>
        OracleData.ReadLines(profiles + "_pfscan_oracle.tsv").Where(line => line.StartsWith(options + "\t", StringComparison.Ordinal)).ToArray();

    // pfscan prints X (N in DNA) for characters outside the alphabet.
    private static string Format(string options, PrositeProfileEntry profile, string sequence, PrositeProfileMatch match)
    {
        string alphabet = profile.Profile.Alphabet;
        char unknown = alphabet == "ACGT" ? 'N' : 'X';
        string alignment = string.Concat(match.Alignment.Select(c =>
        {
            if (c == '-' || alphabet.Contains(char.ToUpperInvariant(c)))
                return c;
            return char.IsUpper(c) ? unknown : char.ToLowerInvariant(unknown);
        }));
        return string.Create(CultureInfo.InvariantCulture,
            $"{options}\t{profile.Entry.Accession}\t{sequence}\t{match.RawScore}\t{(match.NormalizedScore is { } n ? Number(n) : "")}\t{match.Level?.ToString(CultureInfo.InvariantCulture) ?? "NA"}\t{match.Start + 1}\t{match.End + 1}\t{match.ProfileStart}\t{match.ProfileEnd - profile.Profile.Length - 1}\t{alignment}");
    }

    // The linker scores of the promoter profile, tabulated in Section 4.1 of the syntax document: distance between the
    // hexamers and score. Every residue on a weight-matrix position is the same, only the linker length differs.
    [TestCase(15, 1)]
    [TestCase(16, 6)]
    [TestCase(17, 14)]
    [TestCase(18, 6)]
    [TestCase(19, 1)]
    [TestCase(20, 1)]
    [TestCase(21, 1)]
    public void FindBestMatch_PromoterLinker_ScoresAsTabulated(int distance, int expectedLinkerScore)
    {
        PrositeProfile promoter = Load(SyntaxExamples)[0].Profile;
        const string upstream = "AAAAAATTCTTGACAT";   // positions 1-16; the scores are read from the /M: lines
        const string downstream = "TATGGTATAATGCG";   // positions 32-45
        const int matrixScore = 11 + 8 + 8 + 7 + 8 + 7 + 8 + 9 + 8 + 17 + 18 + 17 + 14 + 11 + 9 + 9
            + 10 + 5 + 8 + 8 + 7 + 17 + 20 + 9 + 12 + 11 + 20 + 6 + 7 + 6;

        var match = promoter.FindBestMatch(upstream + new string('C', distance - 6) + downstream)!;

        Assert.That(match.RawScore, Is.EqualTo(matrixScore + expectedLinkerScore));
    }

    #endregion

    #region Cut-offs and normalization

    private const string OneResidueProfile = """
        /GENERAL_SPEC: ALPHABET='ACDE'; LENGTH=1;
        /DISJOINT: DEFINITION=PROTECT; N1=1; N2=1;
        {0}
        /M: SY='A'; M=100,-9999,-9999,-9999;
        """;

    private static PrositeProfile OneResidue(string blocks) => PrositeProfile.Parse(OneResidueProfile.Replace("{0}", blocks));

    // pfscan -l -C.. -a on ">s CCACC": printed normalized score. Without PRIORITY the position of the block counts.
    [TestCase("/NORMALIZATION: MODE=1; FUNCTION=LINEAR; R1=0.0; R2=0.01; /NORMALIZATION: MODE=2; FUNCTION=LINEAR; R1=0.0; R2=0.02;", "1.000")]
    [TestCase("/NORMALIZATION: MODE=1; FUNCTION=LINEAR; R1=0.0; R2=0.01; PRIORITY=2; /NORMALIZATION: MODE=2; FUNCTION=LINEAR; R1=0.0; R2=0.02; PRIORITY=1;", "2.000")]
    [TestCase("/NORMALIZATION: MODE=2; FUNCTION=LINEAR; R1=0.0; R2=0.02; /NORMALIZATION: MODE=1; FUNCTION=LINEAR; R1=0.0; R2=0.01;", "2.000")]
    [TestCase("/NORMALIZATION: MODE=2; FUNCTION=LINEAR; R1=0.0; R2=0.02; PRIORITY=2; /NORMALIZATION: MODE=1; FUNCTION=LINEAR; R1=0.0; R2=0.01; PRIORITY=2;", "1.000")]
    public void FindBestMatch_SeveralNormalizations_PriorityDecides(string normalizations, string expected)
    {
        var profile = OneResidue(normalizations + "/CUT_OFF: LEVEL=0; SCORE=50; N_SCORE=1.0,2.0; MODE=1,2; TEXT='!';");

        Assert.Multiple(() =>
        {
            Assert.That(Number(profile.FindBestMatch("CCACC")!.NormalizedScore!.Value), Is.EqualTo(expected));
            Assert.That(Number(profile.FindBestMatch("CCACC", new(NormalizationMode: 1))!.NormalizedScore!.Value), Is.EqualTo("1.000"));
            Assert.That(Number(profile.FindBestMatch("CCACC", new(NormalizationMode: 2))!.NormalizedScore!.Value), Is.EqualTo("2.000"));
            Assert.That(() => profile.FindBestMatch("CCACC", new(NormalizationMode: 3)), NUnit.Framework.Throws.ArgumentException);
        });
    }

    // pfscan: with R1=0, R2=0.009 and N_SCORE=9.0 the raw score 1000 is labelled L=0 (single precision 9.0 >= 9.0) but not
    // selected (9.0f / 0.009f > 1000).
    [Test]
    public void FindMatches_ScoreAtCutOff_FollowsSinglePrecisionOfPfscan()
    {
        var profile = PrositeProfile.Parse("""
            /GENERAL_SPEC: ALPHABET='ACDE'; LENGTH=1; /DISJOINT: DEFINITION=PROTECT; N1=1; N2=1;
            /NORMALIZATION: MODE=1; FUNCTION=LINEAR; R1=0.0000000; R2=0.0090000; TEXT='x';
            /CUT_OFF: LEVEL=0; SCORE=1000; N_SCORE=9.0; MODE=1; TEXT='!';
            /M: M=1000,1001,-9999,-9999;
            """);

        Assert.Multiple(() =>
        {
            Assert.That(profile.FindBestMatch("A")!.Level, Is.Zero);
            Assert.That(profile.FindMatches("A"), Is.Empty);
            Assert.That(profile.FindMatches("C").Single().RawScore, Is.EqualTo(1001));
            Assert.That(profile.FindMatches("A", new(UseRawScores: true)).Single().NormalizedScore, Is.Null);
        });
    }

    // pfscan -C: "Cut-off level -3 is not defined. Using nearest level -1", "Cut-off level 5 is not defined. Using nearest level 1".
    [TestCase(-3, 3)]
    [TestCase(-1, 3)]
    [TestCase(0, 2)]
    [TestCase(1, 1)]
    [TestCase(5, 1)]
    public void FindMatches_MissingLevel_UsesTheNearest(int level, int expectedMatches)
    {
        var profile = PrositeProfile.Parse("""
            /GENERAL_SPEC: ALPHABET='ACDE'; /DISJOINT: DEFINITION=PROTECT; N1=1; N2=1;
            /CUT_OFF: LEVEL=0; SCORE=50; TEXT='!'; /CUT_OFF: LEVEL=-1; SCORE=20; TEXT='?'; /CUT_OFF: LEVEL=1; SCORE=120; TEXT='!!';
            /M: M=30,60,120,-9999;
            """);

        Assert.Multiple(() =>
        {
            Assert.That(profile.FindMatches("ACDE", new(Level: level)), Has.Count.EqualTo(expectedMatches));
            Assert.That(profile.FindMatches("ACDE", new(Level: -1)).Select(m => m.LevelText), Is.EqualTo(new[] { "?", "!", "!!" }));
        });
    }

    [Test]
    public void FindMatches_RawCutOff_ReplacesTheLevel()
    {
        PrositeProfile sh3 = Load(SyntaxExamples)[1].Profile;
        string sequence = ReadSequences(SyntaxExamples + ".fa")[0].Sequence;

        Assert.Multiple(() =>
        {
            Assert.That(sh3.FindMatches(sequence, new(RawCutOff: 186)), Has.Count.EqualTo(1));
            Assert.That(sh3.FindMatches(sequence, new(RawCutOff: 187)), Is.Empty);
        });
    }

    #endregion

    #region Search edge cases

    [TestCase("")]
    [TestCase(null)]
    public void FindMatches_NoSequence_ReturnsNothing(string? sequence)
    {
        PrositeProfile profile = Load(Synthetic)[0].Profile;

        Assert.Multiple(() =>
        {
            Assert.That(profile.FindMatches(sequence!), Is.Empty);
            Assert.That(profile.FindBestMatch(sequence!), Is.Null);
        });
    }

    [Test]
    public void FindBestMatch_NoPossibleAlignment_IsNull()
    {
        PrositeProfile global = Load(Synthetic).Single(p => p.Entry.Id == "SYN_GLOBAL").Profile;

        Assert.That(global.FindBestMatch("ACD"), Is.Null, "a global profile of 12 positions with 2 deletable ones");
    }

    // Unicode upper-casing maps U+017F to S and lower-casing U+212A to k; neither character is a residue code.
    [TestCase("S", 20)]
    [TestCase("s", 20)]
    [TestCase("\u017F", 3)]
    [TestCase("1", 3)]
    public void FindBestMatch_LongS_ScoresAsUnknownNotAsSerine(string sequence, int expectedScore)
    {
        var profile = PrositeProfile.Parse("""
            /GENERAL_SPEC: ALPHABET='AS'; LENGTH=1; /DISJOINT: DEFINITION=PROTECT; N1=1; N2=1; /CUT_OFF: LEVEL=0; SCORE=10;
            /M: SY='S'; M0=3; M=-99,20;
            """);

        var match = profile.FindBestMatch(sequence)!;
        Assert.Multiple(() =>
        {
            Assert.That(match.RawScore, Is.EqualTo(expectedScore));
            Assert.That(match.Alignment, Is.EqualTo(sequence == "s" ? "S" : sequence));
            Assert.That(profile.FindMatches(sequence), Has.Count.EqualTo(expectedScore == 20 ? 1 : 0));
        });
    }

    // The protected area is deleted, so the match bars no residue; the search must still end.
    [Test]
    public void FindMatches_MatchWithoutProtectedResidue_Terminates()
    {
        var profile = PrositeProfile.Parse("""
            /GENERAL_SPEC: ALPHABET='AC'; /DISJOINT: DEFINITION=PROTECT; N1=2; N2=2; /CUT_OFF: LEVEL=0; SCORE=10;
            /M: M=20,-99; /I: MD=0; DM=0; /M: M=-99,-99; /I: MD=0; DM=0; /M: M=20,-99;
            """);

        var match = profile.FindMatches("CAAC").Single();

        Assert.That((match.Start, match.End, match.RawScore, match.Alignment), Is.EqualTo((1, 2, 40, "A-A")));
    }

    // The circular profile (15 positions) runs through three copies as one match.
    [Test]
    public void FindMatches_CircularProfile_JoinsTandemRepeats()
    {
        PrositeProfile circular = Load(Synthetic).Single(p => p.Entry.Id == "SYN_CIRCULAR").Profile;
        string copy = ReadConsensus(circular);

        var match = circular.FindMatches("GG" + copy + copy + copy + "GG").Single();

        Assert.Multiple(() =>
        {
            Assert.That(circular.IsCircular, Is.True);
            Assert.That((match.Start, match.End, match.ProfileStart, match.ProfileEnd), Is.EqualTo((2, 46, 1, 15)));
            Assert.That(match.RawScore, Is.EqualTo(3 * circular.FindMatches(copy).Single().RawScore));
        });
    }

    // 63 random artificial profiles (linear and circular) on which a repeated search for the globally best alignment differs
    // from pfsearch 2.3; prosite_profile_pfsearch_random_oracle.py writes them and the matches of pfsearch (-r -C, -u).
    [Test]
    public void FindMatches_RandomProfiles_EqualPfsearch()
    {
        var profiles = ProteinMotifFinder.LoadPrositeProfiles(ProteinMotifFinder.ReadPrositeEntries(
            new StringReader(OracleData.ReadAllText("prosite_profile_random.dat")))).ToDictionary(p => p.Entry.Accession, p => p.Profile);
        var sequences = OracleData.ReadAllText("prosite_profile_random.fa").ReplaceLineEndings("\n")
            .Split('>', StringSplitOptions.RemoveEmptyEntries)
            .Select(r => r.Split('\n'))
            .ToDictionary(l => l[0], l => string.Concat(l.Skip(1)));
        var cases = OracleData.ReadLines("prosite_profile_random_pfsearch_oracle.tsv")
            .Select(l => l.Split('\t'))
            .GroupBy(f => (Accession: f[0], RawCutOff: f[1], Unique: f[2]))
            .ToList();

        Assert.That(cases, Has.Count.EqualTo(63));
        Assert.Multiple(() =>
        {
            foreach (var expected in cases)
            {
                PrositeProfile profile = profiles[expected.Key.Accession];
                var options = new PrositeProfileScanOptions(
                    RawCutOff: int.Parse(expected.Key.RawCutOff, CultureInfo.InvariantCulture), BestOnly: expected.Key.Unique == "u");

                var actual = profile.FindMatches(sequences[expected.Key.Accession], options).Select(m => string.Create(
                    CultureInfo.InvariantCulture,
                    $"{m.RawScore}\t{m.Start + 1}\t{m.End + 1}\t{m.ProfileStart}\t{m.ProfileEnd - profile.Length - 1}\t{m.Alignment}"));

                Assert.That(actual, Is.EquivalentTo(expected.Select(f => string.Join('\t', f[3..]))), expected.Key.Accession);
            }
        });
    }

    // pfsearch -x writes a letter outside the alphabet as N below 20 letters and as X else (same profile and sequence).
    [TestCase("ACD", "ANNANNN")]
    [TestCase("ACDEFGHIKLMNPQRSTVWY", "AXWAXWX")]
    public void FindMatches_LetterOutsideAlphabet_IsWrittenAsPfsearchDoes(string alphabet, string alignment)
    {
        string scores = string.Join(",", Enumerable.Repeat("5", alphabet.Length));
        var profile = PrositeProfile.Parse(
            $"/GENERAL_SPEC: ALPHABET='{alphabet}'; /DISJOINT: DEFINITION=PROTECT; N1=1; N2=7; /CUT_OFF: LEVEL=0; SCORE=1;\n" +
            "/DEFAULT: M0=4;\n" + string.Concat(Enumerable.Repeat($"/M: M={scores};", 7)));

        Assert.That(profile.FindMatches("ABWabwz").Single().Alignment, Is.EqualTo(alignment));
    }

    // A .prf entry needs only its MA lines; ID and AC are taken when present.
    [Test]
    public void ReadPrositeProfile_SingleEntry_ReadsProfileAndRejectsOthers()
    {
        const string matrix = "MA   /GENERAL_SPEC: ALPHABET='A'; /DISJOINT: DEFINITION=UNIQUE; /CUT_OFF: LEVEL=0; SCORE=1;\nMA   /M: M=2;\n";

        var bare = ProteinMotifFinder.ReadPrositeProfile(matrix);
        var named = ProteinMotifFinder.ReadPrositeProfile("CC   header\n//\nID   X; MATRIX.\nAC   SYN1;\n" + matrix + "//\n");

        Assert.Multiple(() =>
        {
            Assert.That((bare.Entry.Id, bare.Entry.Accession, bare.Profile.Length), Is.EqualTo(("", "", 1)));
            Assert.That((named.Entry.Id, named.Entry.Accession, named.Entry.Type),
                Is.EqualTo(("X", "SYN1", ProteinMotifFinder.PrositeEntryType.Profile)));
            Assert.Throws<ArgumentNullException>(() => ProteinMotifFinder.ReadPrositeProfile(null!));
            Assert.Throws<FormatException>(() => ProteinMotifFinder.ReadPrositeProfile(""));
            Assert.Throws<FormatException>(() => ProteinMotifFinder.ReadPrositeProfile(matrix + "//\n" + matrix));
            Assert.Throws<FormatException>(() => ProteinMotifFinder.ReadPrositeProfile("ID   X; PATTERN.\n" + matrix));
            Assert.Throws<FormatException>(() => ProteinMotifFinder.ReadPrositeProfile("ID   X; MATRIX.\nAC   SYN1;\n"));
        });
    }

    private static string ReadConsensus(PrositeProfile profile)
    {
        string matrix = Load(Synthetic).Single(p => p.Profile.Alphabet == profile.Alphabet && p.Profile.IsCircular).Entry.Matrix;
        return string.Concat(matrix.Split("/M: SY='").Skip(1).Select(m => m[0]));
    }

    #endregion

    #region Parser

    [Test]
    public void Parse_SyntaxExamples_ReadsHeader()
    {
        PrositeProfile promoter = Load(SyntaxExamples)[0].Profile;
        PrositeProfile sh3 = Load(SyntaxExamples)[1].Profile;

        Assert.Multiple(() =>
        {
            Assert.That((promoter.Alphabet, promoter.Length, promoter.IsCircular), Is.EqualTo(("ACGT", 45, false)));
            Assert.That(promoter.Normalizations.Select(n => (n.Mode, n.Priority, n.Text)),
                Is.EqualTo(new[] { (1, 1, "Homology Score"), (2, 2, "Log KBk2") }));
            Assert.That(promoter.Normalizations[1].Normalize(237, 100), Is.EqualTo(4.53).Within(0.005));
            Assert.That(promoter.CutOffs.Single().NormalizedScores, Is.EqualTo(new Dictionary<int, double> { [1] = 45.0 }));
            Assert.That(sh3.Length, Is.EqualTo(53));
            Assert.That(sh3.Normalizations[0].Function, Is.EqualTo(PrositeProfileNormalizationFunction.GleZScore));
            Assert.That(sh3.Normalizations[0].Coefficients, Is.EqualTo(new[] { 44.55, -0.0035, 0.7386, 1.001, 0.208 }));
        });
    }

    private const string Header = "/GENERAL_SPEC: ALPHABET='AC'; /DISJOINT: DEFINITION=UNIQUE; /CUT_OFF: SCORE=1;";

    [TestCase("", "GENERAL_SPEC")]
    [TestCase("/DISJOINT: DEFINITION=UNIQUE; /CUT_OFF: SCORE=1; /M: M=1;", "GENERAL_SPEC")]
    [TestCase("/GENERAL_SPEC: LENGTH=1;", "ALPHABET")]
    [TestCase("/GENERAL_SPEC: ALPHABET='ACA';", "repeats")]
    [TestCase("/GENERAL_SPEC: ALPHABET='AC'; /CUT_OFF: SCORE=1; /M: M=1;", "DISJOINT")]
    [TestCase("/GENERAL_SPEC: ALPHABET='AC'; /DISJOINT: DEFINITION=UNIQUE; /M: M=1;", "level 0")]
    [TestCase("/GENERAL_SPEC: ALPHABET='AC'; /DISJOINT: DEFINITION=PROTECT; N1=1; N2=2; /CUT_OFF: SCORE=1; /M: M=1;", "N1 <= N2")]
    [TestCase("/GENERAL_SPEC: ALPHABET='AC'; LENGTH=2; /DISJOINT: DEFINITION=UNIQUE; /CUT_OFF: SCORE=1; /M: M=1;", "LENGTH=2")]
    [TestCase("/GENERAL_SPEC: ALPHABET='AC'; TOPOLOGY=ROUND;", "TOPOLOGY")]
    [TestCase(Header, "no match position")]
    [TestCase(Header + "/M: M=1,2,3;", "3 values")]
    [TestCase(Header + "/M: M=1.5;", "not an integer")]
    [TestCase(Header + "/M: M=99999999;", "supported range")]
    [TestCase(Header + "/M: Q=1;", "unknown parameter Q")]
    [TestCase(Header + "/I: BB=1;", "unknown parameter BB")]
    [TestCase(Header + "/M: M=1", "parameter=value")]
    [TestCase(Header + "M: M=1;", "parameter=value")]
    [TestCase("M: M=1;", "data block")]
    [TestCase(Header + "/X: M=1;", "unknown data block")]
    [TestCase(Header + "/M: SY=A; M=1;", "quoted")]
    [TestCase(Header + "/CUT_OFF: SCORE=2; /M: M=1;", "same LEVEL")]
    [TestCase(Header + "/CUT_OFF: LEVEL=1; SCORE=2; N_SCORE=1.0; /M: M=1;", "N_SCORE and MODE")]
    [TestCase(Header + "/NORMALIZATION: FUNCTION=LINEAR; R1=1.0; /M: M=1;", "R2")]
    [TestCase(Header + "/NORMALIZATION: FUNCTION=CUBIC; R1=1.0; /M: M=1;", "CUBIC")]
    [TestCase("/GENERAL_SPEC: ALPHABET='AC'; /DISJOINT: DEFINITION=NONE;", "NONE")]
    public void Parse_Malformed_Throws(string matrix, string expectedMessage) =>
        Assert.That(() => PrositeProfile.Parse(matrix), NUnit.Framework.Throws.TypeOf<FormatException>().With.Message.Contains(expectedMessage));

    [Test]
    public void Parse_Null_Throws() => Assert.That(() => PrositeProfile.Parse(null!), NUnit.Framework.Throws.ArgumentNullException);

    // Section 3.2.6: adjacent /I: blocks imply a default match position, adjacent /M: blocks a default insert position.
    [Test]
    public void Parse_AdjacentInsertBlocks_ImplyDefaultMatchPosition()
    {
        var profile = PrositeProfile.Parse(Header + "/DEFAULT: M=7; /I: B0=0; /I: E0=0; /M: M=1; /M: M=2;");

        Assert.Multiple(() =>
        {
            Assert.That(profile.Length, Is.EqualTo(3));
            Assert.That(profile.FindBestMatch("AAA")!.RawScore, Is.EqualTo(10));
        });
    }

    #endregion

    #region Scan of a PROSITE data file

    [TestCase("", 0, true, 134)]
    [TestCase("-l -1", -1, true, 173)]
    [TestCase("--nopp", 0, false, 131)]
    [TestCase("-l -1 --nopp", -1, false, 191)]
    public void FindPrositeProfileMatches_EqualsPsScan(string psScanOptions, int level, bool postProcess, int matchCount)
    {
        var profiles = Load(Synthetic);

        var actual =
            from s in ReadSequences("prosite_profile_sequences.fa")
            from h in FindPrositeProfileMatches(s.Sequence, profiles, level, postProcess)
            select string.Create(CultureInfo.InvariantCulture,
                $"{psScanOptions}\t{s.Name}\t{h.Accession}\t{h.Match.Start + 1}\t{h.Match.End + 1}\t{Number(h.Match.NormalizedScore!.Value)}\t{h.Level}\t{h.LevelTag}");

        string[] expected = OracleData.ReadLines("prosite_profile_synthetic_ps_scan_oracle.tsv")
            .Where(line => line.StartsWith(psScanOptions + "\t", StringComparison.Ordinal)).ToArray();
        Assert.Multiple(() =>
        {
            Assert.That(expected, Has.Length.EqualTo(matchCount));
            Assert.That(actual, Is.EquivalentTo(expected));
        });
    }

    [Test]
    public void FindPrositeProfileMatches_FromEntries_AppliesSelection()
    {
        var entries = ReadPrositeEntries(new StringReader(OracleData.ReadAllText("prosite_excerpt.dat"))).ToList();
        const string protein = "MKWCWRGDNWXW";   // ps_scan.pl -l -1: SYN00001 3-5, score 9.500, level 0

        var hit = FindPrositeProfileMatches(protein, entries).Single();

        Assert.Multiple(() =>
        {
            Assert.That((hit.Accession, hit.Id, hit.Level, hit.LevelTag, hit.Match.Start, hit.Match.End), Is.EqualTo(("SYN00001", "SYN_PROFILE", 0, "", 2, 4)));
            Assert.That(hit.Match.NormalizedScore, Is.EqualTo(9.5).Within(1e-6));
            Assert.That(FindPrositeProfileMatches(protein, entries, new(SkipFrequentMotifs: true)), Is.Empty);
            Assert.That(() => FindPrositeProfileMatches(protein, entries, new(Accessions: ["PS00016"])),
                NUnit.Framework.Throws.ArgumentException.With.Message.Contains("not a profile"));
            Assert.That(() => FindPrositeProfileMatches(protein, entries, new(Accessions: ["PS99999"])),
                NUnit.Framework.Throws.ArgumentException.With.Message.Contains("not found"));
        });
    }

    [Test]
    public void LoadPrositeProfiles_MalformedProfile_NamesTheEntry()
    {
        var entries = ReadPrositeEntries(new StringReader("ID   BAD; MATRIX.\nAC   T00001;\nMA   /M: M=1;\n//\n"));

        Assert.That(() => LoadPrositeProfiles(entries), NUnit.Framework.Throws.TypeOf<FormatException>().With.Message.Contains("T00001"));
    }

    #endregion
}
