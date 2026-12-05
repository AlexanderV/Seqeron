// B09 WP97 F388 (answer to B10-to-B09-requests item 1), second half: the sites of Seqeron.Genomics.Alignment outside the dynamic-programming
// aligners of SequenceAligner_NonAsciiFold_WP97_Tests (ApproximateMatcher, CodonAligner, PairwiseAligner, ParasailAligner, the format writers /
// readers, the coordinate bridge, MUMmer / MAFFT / MUSCLE / SPOA ports). char.ToUpperInvariant / ToLowerInvariant on a sequence character was
// replaced by SequenceCase.ToUpperAscii / ToLowerAscii: U+017F 'ſ' upper-cases to 'S' and U+212A KELVIN SIGN lower-cases to 'k' under the invariant
// culture (and U+00xx Latin-1 letters change case, which the byte-oriented C programs MUMmer / MAFFT / MUSCLE never do). Every test states the old
// (folded) result in its comment; the MAFFT / MUSCLE sites behind an ASCII-letter filter cannot see a non-ASCII character at all and are pinned
// through the filter itself.

using System.Reflection;
using System.Text.Json.Nodes;
using Seqeron.Genomics.Infrastructure;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class Alignment_NonAsciiFold_WP97_Tests
{
    private const char LongS = '\u017F';
    private const char Kelvin = '\u212A';

    // The ports keep their C functions private / internal inside nested engine classes: found by type and method name.
    private static MethodInfo Private(Type owner, string typeName, string name)
    {
        var type = new[] { owner }.Concat(owner.Assembly.GetTypes()).First(t => t.Name == typeName);
        return type.GetMethod(name, BindingFlags.NonPublic | BindingFlags.Public | BindingFlags.Static | BindingFlags.Instance)
            ?? throw new MissingMethodException(type.FullName, name);
    }

    // ---------------------------------------------------------------- SequenceAligner.cs: statistics, format, MSA helpers ----

    // SequenceAligner.cs CalculateStatisticsCore: the column S / 'ſ' is a mismatch (old fold: identity).
    [Test]
    public void CalculateStatistics_LongSColumn_IsAMismatch()
    {
        var folded = new AlignmentResult("ACGTA" + LongS + "ACGT", "ACGTASACGT", 0, AlignmentType.Global, 0, 0, 9, 9);
        var identical = folded with { AlignedSequence1 = "ACGTASACGT" };
        var ascii = folded with { AlignedSequence1 = "acgtasacgt" };

        Assert.Multiple(() =>
        {
            Assert.That(SequenceAligner.CalculateStatistics(folded).Matches, Is.EqualTo(9));
            Assert.That(SequenceAligner.CalculateStatistics(folded).Mismatches, Is.EqualTo(1));
            Assert.That(SequenceAligner.CalculateStatistics(identical).Matches, Is.EqualTo(10));
            Assert.That(SequenceAligner.CalculateStatistics(ascii).Matches, Is.EqualTo(10), "ASCII case still folded");
            Assert.That(SequenceAligner.CalculateStatistics(folded, SubstitutionMatrix.Blosum62).Matches, Is.EqualTo(9));
        });
    }

    // SequenceAligner.cs FormatAlignmentCore: the mark of the 'ſ' / S column is a mismatch '.', not the identity '|'.
    [Test]
    public void FormatAlignment_LongSColumn_IsNotMarkedAsIdentity()
    {
        var folded = new AlignmentResult("ACS" + LongS + "T", "ACSST", 0, AlignmentType.Global, 0, 0, 4, 4);
        string text = SequenceAligner.FormatAlignment(folded, 60);
        string marks = text.Split('\n')[1];

        Assert.That(marks.Trim(), Is.EqualTo("|||.|"), "old fold: ||||| ");
    }

    // SequenceAligner.cs PrepareMatrixMsa / AlignWithMatrix: 'ſ' is not in the BLOSUM62 alphabet (old fold: scored as S).
    [Test]
    public void MatrixAligners_LongS_IsOutsideTheMatrixAlphabet()
    {
        var scoring = MatrixScoring.Emboss(SubstitutionMatrix.Blosum62, 10, 0.5);

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => SequenceAligner.PrepareMatrixMsa(new[] { "ACD" + LongS, "ACDS" }, scoring));
            Assert.DoesNotThrow(() => SequenceAligner.PrepareMatrixMsa(new[] { "acds", "ACDS" }, scoring));
            Assert.Throws<ArgumentException>(() => SequenceAligner.GlobalAlign("ACD" + LongS, "ACDS", scoring));
        });
    }

    // SequenceAligner.MultipleAffine.cs:91 MatrixSumOfPairsScore: rows are upper-cased ASCII-only, the matrix lookup then refuses 'ſ' (old fold: scored as S).
    [Test]
    public void MatrixSumOfPairsScore_LongSRow_IsOutsideTheMatrixAlphabet()
    {
        var scoring = MatrixScoring.Emboss(SubstitutionMatrix.Blosum62, 10, 0.5);

        Assert.Multiple(() =>
        {
            Assert.That(SequenceAligner.MatrixSumOfPairsScore(new[] { "ACDS", "acds" }, scoring), Is.EqualTo(SequenceAligner.MatrixSumOfPairsScore(new[] { "ACDS", "ACDS" }, scoring)));
            Assert.Throws<ArgumentException>(() => SequenceAligner.MatrixSumOfPairsScore(new[] { "ACDS", "ACD" + LongS }, scoring));
        });
    }

    // ---------------------------------------------------------------- SubstitutionMatrix (Infrastructure; AlignmentTypes.cs 468/523/524/535/536/554) ----

    // The matrix lookups upper-cased with the invariant culture, so every matrix consumer saw 'ſ' as S.
    [Test]
    public void SubstitutionMatrix_LongS_IsOutsideTheAlphabet()
    {
        var m = SubstitutionMatrix.Blosum62;

        Assert.Multiple(() =>
        {
            Assert.That(m.Contains('s'), Is.True, "ASCII case is still folded");
            Assert.That(m.Contains(LongS), Is.False);
            Assert.That(m.TryGetValue('s', 'S', out decimal ss), Is.True);
            Assert.That(ss, Is.EqualTo(4m));
            Assert.That(m.TryGetValue(LongS, 'S', out _), Is.False);
            Assert.That(m.TryGetValue('S', LongS, out _), Is.False);
            Assert.That(m.TryGetScore(LongS, 'S', out _), Is.False);
            Assert.That(m.IsPositive(LongS, 'S'), Is.False);
            Assert.Throws<ArgumentException>(() => m.GetValue(LongS, 'S'));
        });
    }

    // ---------------------------------------------------------------- ApproximateMatcher (7 sites) ----

    // ApproximateMatcher.cs:86 IUPAC validation of the pattern: 'ſ' is no IUPAC code (old fold: S = G/C was accepted).
    [Test]
    public void FindWithMismatches_Iupac_LongSIsNotACode()
    {
        Assert.Multiple(() =>
        {
            Assert.DoesNotThrow(() => ApproximateMatcher.FindWithMismatches("ACGT", "s", 0, true).ToList());
            Assert.Throws<ArgumentException>(() => ApproximateMatcher.FindWithMismatches("ACGT", LongS.ToString(), 0, true).ToList());
        });
    }

    // ApproximateMatcher.cs:119 / 235 / 309 / 335 / 382 / 1178: the letter 'ſ' never equals S.
    [Test]
    public void ApproximateMatcher_LongS_IsNotS()
    {
        string text = "ACG" + LongS + "TT";
        Assert.Multiple(() =>
        {
            Assert.That(ApproximateMatcher.FindWithMismatches(text, "CGS", 0).Count(), Is.EqualTo(0), "FindWithMismatches (old: 1)");
            Assert.That(ApproximateMatcher.FindWithMismatches(text, "cgs", 0).Count(), Is.EqualTo(0));
            Assert.That(ApproximateMatcher.FindWithMismatches("ACGSTT", "cgs", 0).Count(), Is.EqualTo(1), "ASCII case still folded");
            Assert.That(ApproximateMatcher.FindWithEdits(text, "CGS", 0).Count(), Is.EqualTo(0), "FindWithEdits (old: 1)");
            Assert.That(ApproximateMatcher.FindEditEndPositions(text, "CGS", 0).Count(), Is.EqualTo(0), "FindEditEndPositions (old: 1)");
            Assert.That(ApproximateMatcher.FindEditEndPositions(text, "CGS", 0, new EditCosts(1, 1, 1)).Count(), Is.EqualTo(0), "weighted (old: 1)");
            Assert.That(ApproximateMatcher.FindBestMatch(text, "CGS")!.Value.Distance, Is.EqualTo(1), "FindBestMatch (old: 0)");
            Assert.That(ApproximateMatcher.FindBestMatch("ACGSTT", "cgs")!.Value.Distance, Is.EqualTo(0));
        });
    }

    // ---------------------------------------------------------------- CodonAligner ----

    // CodonAligner.cs Frames: the codon "ſCG" is invalid (Bio.Seq.translate raises); the old fold turned it into the IUPAC codon SCG -> X.
    [Test]
    public void CodonAligner_LongSInCodon_IsInvalid()
    {
        var aligner = new CodonAligner();

        Assert.Multiple(() =>
        {
            Assert.DoesNotThrow(() => aligner.Score("M", "ATG" + "SCG"));
            Assert.DoesNotThrow(() => aligner.Score("M", "atg" + "scg"));
            Assert.Throws<ArgumentException>(() => aligner.Score("M", "ATG" + LongS + "CG"));
        });
    }

    // ---------------------------------------------------------------- 2-bit style encoders (the fold cannot change a result) ----

    // Ksw2Aligner.cs EncodeNucleotides / SequenceAssembler.Bowtie2Heuristic.cs Bowtie2ReadSeed: ACGT in either case, every other letter 4 (the old
    // fold could only turn 'ſ' into S, which is 4 as well); pinned so that a future fold of U+212A / dotless i into ACGT is caught.
    [Test]
    public void NucleotideEncoders_NonAsciiLookAlikes_AreWildcards()
    {
        Assert.Multiple(() =>
        {
            Assert.That(Ksw2Aligner.EncodeNucleotides("acgtACGT" + LongS + Kelvin + "\u0131"), Is.EqualTo(new byte[] { 0, 1, 2, 3, 0, 1, 2, 3, 4, 4, 4 }));
            Assert.That(SequenceAssembler.Bowtie2ReadSeed("r", "ACGT" + LongS), Is.EqualTo(SequenceAssembler.Bowtie2ReadSeed("r", "ACGTN")));
            Assert.That(SequenceAssembler.Bowtie2ReadSeed("r", "acgt"), Is.EqualTo(SequenceAssembler.Bowtie2ReadSeed("r", "ACGT")));
        });
    }

    // ---------------------------------------------------------------- PairwiseAligner (10 sites) ----

    private static PairwiseAligner Aligner(PairwiseAlignerMode mode, char? wildcard)
    {
        var aligner = new PairwiseAligner { Mode = mode, MatchScore = 1, MismatchScore = -1, Wildcard = wildcard };
        aligner.SetGapScore("open_gap_score", -2);
        aligner.SetGapScore("extend_gap_score", -2);
        return aligner;
    }

    // PairwiseAligner.Align.cs / .Wsb.cs: sequences are upper-cased ASCII-only, the wildcard letter too; 'ſ' is neither S nor the wildcard S.
    [Test]
    public void PairwiseAligner_LongS_IsAnOrdinaryMismatch()
    {
        string a = "ACGTAC" + LongS + "ACGTAC";
        string b = "ACGTACSACGTAC";
        foreach (var mode in new[] { PairwiseAlignerMode.Global, PairwiseAlignerMode.Local })
        {
            var aligner = Aligner(mode, null);
            double identity = aligner.Score(b, b);
            double mismatch = aligner.Score("ACGTAC#ACGTAC", b);
            Assert.That(aligner.Score(a, b), Is.EqualTo(mismatch), $"{mode}: old fold scored an identity");
            Assert.That(aligner.Score(a, b), Is.LessThan(identity), mode.ToString());
            Assert.That(aligner.Score(b.ToLowerInvariant(), b), Is.EqualTo(identity), $"{mode}: ASCII case still folded");
            Assert.Throws<ArgumentException>(() => aligner.Align(a, b), $"{mode} Align: the coordinate bridge refuses non-ASCII sequence data");
        }
    }

    // PairwiseAligner.Align.cs:48/55/159, .Wsb.cs:68: the wildcard letter is folded ASCII-only: wildcard 'ſ' is not the wildcard S (it is refused as non-ASCII).
    [Test]
    public void PairwiseAligner_WildcardLongS_DoesNotMatchS()
    {
        var withS = Aligner(PairwiseAlignerMode.Global, 's');
        var withLongS = Aligner(PairwiseAlignerMode.Global, LongS);

        Assert.Multiple(() =>
        {
            Assert.That(withS.Score("ACGT", "ASGT"), Is.EqualTo(3.0), "wildcard s (any case) scores 0 against everything");
            Assert.Throws<ArgumentException>(() => withLongS.Score("ACGT", "ASGT"), "old fold: the wildcard 'ſ' became the wildcard S");
        });
    }

    // ---------------------------------------------------------------- ParasailAligner ----

    // ParasailAligner.cs:95 / 107 / 120: matrix letters and queries are upper-cased ASCII-only; 'ſ' is not in the S alphabet.
    [Test]
    public void ParasailMatrix_LongS_IsNotInTheAlphabet()
    {
        var matrix = ParasailMatrix.Create("acgs", 2, -1);

        Assert.Multiple(() =>
        {
            Assert.That(matrix.Alphabet, Is.EqualTo("ACGS"));
            Assert.That(matrix.Code('s'), Is.EqualTo(matrix.Code('S')));
            Assert.Throws<ArgumentException>(() => matrix.Code(LongS), "old fold: 'ſ' -> S");
            Assert.That(ParasailMatrix.From(SubstitutionMatrix.Blosum62).Alphabet, Does.Not.Contain(LongS));
        });
    }

    // ---------------------------------------------------------------- formats ----

    private static BioAlignment A2mAlignment(string row, string state) => new()
    {
        Records = [new BioAlignmentRecord { Id = "s1", Row = row }],
        ColumnAnnotations = new JsonObject { ["state"] = state },
    };

    // AlignmentFormats.cs:121/123 FormatA2m: match columns are upper-cased, insert columns lower-cased, ASCII-only (old fold: 'ſ' -> S, Kelvin -> k).
    [Test]
    public void A2mWriter_NonAsciiLetters_AreKept()
    {
        string matchCols = AlignmentFormats.Format(A2mAlignment("AC" + LongS + "a", "DDDD"), AlignmentFileFormat.A2m);
        string insertCols = AlignmentFormats.Format(A2mAlignment("ac" + Kelvin + "A", "IIII"), AlignmentFileFormat.A2m);

        Assert.Multiple(() =>
        {
            Assert.That(matchCols, Is.EqualTo(">s1\nAC" + LongS + "A\n"));
            Assert.That(insertCols, Is.EqualTo(">s1\nac" + Kelvin + "a\n"));
        });
    }

    // AlignmentFormats.Read.cs:170 ParseA2m: the printed row is upper-cased ASCII-only ('ſ' is a lower-case insert letter: it stays; old fold 'S').
    [Test]
    public void A2mReader_LongS_IsNotFoldedToS()
    {
        var parsed = AlignmentFormats.Parse(">s1\nAC" + LongS + "t\n", AlignmentFileFormat.A2m);

        Assert.That(parsed[0].Records[0].Row, Is.EqualTo("AC" + LongS + "T"));
    }

    // ---------------------------------------------------------------- coordinate bridge and writers ----

    // Built by hand: the bridge from an AlignmentResult refuses non-ASCII sequence data ("non-ASCII sequence data", as Biopython's bytes), the writers
    // of the coordinate formats do not look at the letters before they compare them.
    private static BioCoordAlignment Coord(string target, string query) => new()
    {
        Sequences =
        [
            new BioCoordSequence { Id = "t", Length = target.Length, Parts = new SortedDictionary<long, string> { [0] = target } },
            new BioCoordSequence { Id = "q", Length = query.Length, Parts = new SortedDictionary<long, string> { [0] = query } },
        ],
        Coordinates = [[0, target.Length], [0, query.Length]],
    };

    // AlignmentResultCoordinates.cs:241 Operations: the extended CIGAR separates '=' and 'X': 'ſ' against S is X (old fold: =).
    [Test]
    public void ExtendedCigar_LongSColumn_IsAMismatch()
    {
        var result = new AlignmentResult("ACS" + LongS + "T", "ACSST", 0, AlignmentType.Global, 0, 0, 4, 4);

        Assert.That(result.ToCigar(extended: true), Is.EqualTo("3=1X1="), "old fold: 5=");
    }

    // AlignmentOperations.cs:688 FromAlignmentsWithSameReference: references that differ by 'ſ' / S are different references.
    [Test]
    public void FromAlignmentsWithSameReference_LongSReference_IsADifferentReference()
    {
        var a = Coord("ACSGT", "ACSGT");
        var b = Coord("AC" + LongS + "GT", "ACSGT");
        var c = Coord("acsgt", "ACSGT");

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => AlignmentOperations.FromAlignmentsWithSameReference(new[] { a, b }));
            Assert.DoesNotThrow(() => AlignmentOperations.FromAlignmentsWithSameReference(new[] { a, c }));
        });
    }

    // AlignmentOperations.Format.cs:366 FormatUnicode: a non-ASCII row uses the matrix lookup of the letters; 'ſ' against S is not a BLOSUM62 pair
    // (old fold: S/S = 4 > 0 -> ':').
    [Test]
    public void AlignmentFormat_Unicode_LongSIsNotLookedUpAsS()
    {
        var alignment = Coord("AC" + LongS + "GT", "ACSGT");
        string text = AlignmentOperations.Format(alignment, SubstitutionMatrix.Blosum62);

        Assert.That(text.Split('\n')[1], Is.EqualTo("||.||"), "old fold: ||:|| (S/S = 4 > 0)");
    }

    private static string[] Psl(string target, string query, CoordinateWriteOptions options)
    {
        var alignment = Coord(target, query);
        return AlignmentCoordinateFormats.Format(alignment, CoordinateAlignmentFormat.Psl, options with { Header = false }).Split('\t');
    }

    // AlignmentCoordinateFormats.Psl.cs:141: PSL counts matches / misMatches with an ASCII-only case fold ('ſ' vs S is a mismatch; old fold: match).
    [Test]
    public void Psl_LongSAgainstS_IsAMismatch()
    {
        var plain = Psl("ACSGT", "ACSGT", new CoordinateWriteOptions());
        var longS = Psl("AC" + LongS + "GT", "ACSGT", new CoordinateWriteOptions());
        var lower = Psl("acsgt", "ACSGT", new CoordinateWriteOptions());

        Assert.Multiple(() =>
        {
            Assert.That(plain.Take(2).ToArray(), Is.EqualTo(new[] { "5", "0" }));
            Assert.That(longS.Take(2).ToArray(), Is.EqualTo(new[] { "4", "1" }));
            Assert.That(lower.Take(2).ToArray(), Is.EqualTo(new[] { "5", "0" }));
        });
    }

    // AlignmentCoordinateFormats.Psl.cs:122-123 (soft-mask): Mask "lower" compares upper-cased ASCII letters; 'ſ' against S is a mismatch (old fold:
    // a repMatch). Mask "upper" compares lower-cased: Kelvin against K is a mismatch (old fold: repMatch).
    [Test]
    public void Psl_Mask_LongSAndKelvin_AreMismatches()
    {
        var lower = Psl("AC" + LongS + "GT", "ACSGT", new CoordinateWriteOptions { Mask = "lower" });
        var upper = Psl("AC" + Kelvin + "GT", "ACKGT", new CoordinateWriteOptions { Mask = "upper" });

        Assert.Multiple(() =>
        {
            Assert.That(lower.Take(3).ToArray(), Is.EqualTo(new[] { "4", "1", "0" }), "matches, misMatches, repMatches");
            Assert.That(upper.Take(3).ToArray(), Is.EqualTo(new[] { "0", "1", "4" }), "upper-case letters are the masked ones: ACGT are repMatches, Kelvin / K is the mismatch (old fold: 5 repMatches)");
        });
    }

    // AlignmentCoordinateFormats.Psl.cs:73: the wildcard is folded ASCII-only: wildcard "ſ" does not turn S into N-count (old fold: 'S').
    [Test]
    public void Psl_WildcardLongS_DoesNotCountS()
    {
        var withS = Psl("ACSGT", "ACSGT", new CoordinateWriteOptions { Wildcard = "s" });
        var withLongS = Psl("ACSGT", "ACSGT", new CoordinateWriteOptions { Wildcard = LongS.ToString() });

        Assert.Multiple(() =>
        {
            Assert.That(withS.Skip(3).First(), Is.EqualTo("1"), "nCount of S");
            Assert.That(withLongS.Skip(3).First(), Is.EqualTo("0"), "old fold: 1");
        });
    }

    // ---------------------------------------------------------------- MUMmer (byte oriented C programs) ----

    // MummerSequence.cs:8 Complement (tigrinc.cc, C tolower): bytes above 0x7F are kept; the invariant fold lower-cased Latin-1 capitals (0xC0 -> 0xE0).
    [Test]
    public void MummerComplement_HighBytes_AreKept()
    {
        Assert.Multiple(() =>
        {
            Assert.That(MummerSequence.Complement(0xC0), Is.EqualTo((byte)0xC0));
            Assert.That(MummerSequence.Complement(0xC9), Is.EqualTo((byte)0xC9));
            Assert.That(MummerSequence.Complement((byte)'A'), Is.EqualTo((byte)'t'));
            Assert.That(MummerSequence.Complement((byte)'a'), Is.EqualTo((byte)'t'));
            Assert.That(MummerSequence.Complement((byte)'S'), Is.EqualTo((byte)'s'));
        });
    }

    // MummerShowSnps.cs:49 / 295-377, MummerShowTiling.cs:748, MummerShowAligns.cs:265 (show-snps, show-tiling, show-aligns: C tolower / toupper on bytes):
    // the FASTA reader of the programs lower-cases and turns every letter outside ACGT into x (a non-ASCII letter included), so a Latin-1 or other
    // non-ASCII letter never reaches those sites; the fold is ASCII-only there as in C and is pinned through the reader.
    [Test]
    public void MummerFastaReader_DropsNonAsciiLetters_BeforeTheFoldSites()
    {
        var records = NucmerPostnuc.ReadFasta(">R\nAC\u00E9G" + LongS + "T\u00C0a\n", out _);

        Assert.That(records.Single().Sequence, Is.EqualTo("acxgxtxa"), "lower-cased, every non-ACGT letter (any non-ASCII one included) is the ambiguity letter x");
    }

    // ---------------------------------------------------------------- MAFFT / MUSCLE / SPOA / CONTRAFOLD ports ----

    // MafftProgramIo.cs:307/312/352 SetMarkClustal / AllIn: the conservation mark of a column of 'ſ' is blank (old fold: '*' as for S).
    [Test]
    public void MafftClustal_LongSColumn_IsNotConserved()
    {
        string[] names = ["a", "b"];
        string S(string row2) => MafftProgramIo.Clustal(null, names, new[] { "ACSGT", row2 }, 6, nucleotide: false);

        string identical = S("ACSGT");
        string longS = S("AC" + LongS + "GT");
        string lower = S("acsgt");

        Assert.Multiple(() =>
        {
            Assert.That(identical, Does.Contain("*****"));
            Assert.That(lower, Does.Contain("*****"), "ASCII case still folded");
            Assert.That(longS, Does.Not.Contain("*****"));
            Assert.That(longS, Does.Contain("** **").Or.Contain("**  *").Or.Contain("*  **").Or.Contain("** *"), "old fold: all five columns '*'");
        });
    }

    // SequenceAligner.Mafft.cs:593/595 ReplaceUnusual: letters outside the usual alphabet are n / X; a character above U+00FF is refused.
    [Test]
    public void MafftReplaceUnusual_NonAscii_IsNotFolded()
    {
        var replaceUnusual = Private(typeof(SequenceAligner), "MafftEngine", "ReplaceUnusual");
        string Run(string s, bool nucleotide) => (string)replaceUnusual.Invoke(null, new object[] { s, nucleotide })!;

        Assert.Multiple(() =>
        {
            Assert.That(Run("ACgt\u00C0", true), Is.EqualTo("acgtn"));
            Assert.That(Run("ARNd\u00C0", false), Is.EqualTo("ARNDX"));
            Assert.That(Assert.Throws<TargetInvocationException>(() => Run("ACG" + LongS, true))!.InnerException, Is.TypeOf<ArgumentException>());
            Assert.That(Assert.Throws<TargetInvocationException>(() => Run("ACG" + Kelvin, false))!.InnerException, Is.TypeOf<ArgumentException>());
        });
    }

    // SequenceAligner.Muscle.cs:274 CleanSequence: only ASCII letters are accepted; 'ſ' / Kelvin are refused (never folded to S / k).
    [Test]
    public void MuscleCleanSequence_NonAscii_IsRefused()
    {
        var clean = Private(typeof(SequenceAligner), "MuscleEngine", "CleanSequence");
        string Run(string s) => (string)clean.Invoke(null, new object[] { s })!;

        Assert.Multiple(() =>
        {
            Assert.That(Run("ac-gt."), Is.EqualTo("ACGT"));
            Assert.That(Assert.Throws<TargetInvocationException>(() => Run("AC" + LongS))!.InnerException, Is.TypeOf<ArgumentException>());
            Assert.That(Assert.Throws<TargetInvocationException>(() => Run("AC" + Kelvin))!.InnerException, Is.TypeOf<ArgumentException>());
        });
    }

    // SpoaProgram.cs:426 ReverseAndComplement: the complement of S is S, of 'ſ' it is 'ſ' (unknown letters are kept as they are; old fold: 'S').
    [Test]
    public void SpoaReverseAndComplement_LongS_IsKeptAsIs()
    {
        var rc = Private(typeof(SpoaProgram), "SpoaProgram", "ReverseAndComplement");
        string Run(string s) => (string)rc.Invoke(null, new object[] { s })!;

        Assert.Multiple(() =>
        {
            Assert.That(Run("ACGS"), Is.EqualTo("SCGT"));
            Assert.That(Run("acgs"), Is.EqualTo("sCGT"), "letters without a complement are kept as they are");
            Assert.That(Run("AC" + LongS), Is.EqualTo(LongS + "GT"), "old fold: S (no complement either, so the same result)");
        });
    }

    // ContrafoldProgram.cs:86/99/314: the sequence filter refuses anything above U+007F before the fold; the symbol coding is ACGU only.
    [Test]
    public void Contrafold_NonAscii_IsRefusedBeforeTheFold()
    {
        var filter = Private(typeof(ContrafoldProgram), "ContrafoldProgram", "FilterSequence");
        string Run(string s) => (string)filter.Invoke(null, new object[] { s })!;

        Assert.Multiple(() =>
        {
            Assert.That(Run("AcGt"), Is.EqualTo("AcGu"));
            Assert.That(Assert.Throws<TargetInvocationException>(() => Run("ACG" + LongS))!.InnerException, Is.TypeOf<ArgumentException>());
        });
    }

    // SequenceAligner.MafftCore.cs:53 OnlyAlpha (io.c onlyAlpha_lower / _upper): only ASCII letters stay, folded ASCII-only.
    [Test]
    public void MafftOnlyAlpha_NonAsciiLetters_AreDropped()
    {
        var run = Private(typeof(SequenceAligner), "MafftRun", "OnlyAlpha");
        string Run(string s, bool lower) => (string)run.Invoke(null, new object[] { s, lower })!;

        Assert.Multiple(() =>
        {
            Assert.That(Run("AcG" + LongS + Kelvin + "t", true), Is.EqualTo("acgt"));
            Assert.That(Run("AcG" + LongS + Kelvin + "t", false), Is.EqualTo("ACGT"));
        });
    }
}
