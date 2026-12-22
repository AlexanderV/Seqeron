// B04 reopened R7-WP1 (B04 for B06; QUEUE R16 and the F66 regression of CountKmersParallel): string/char.ToUpperInvariant
// applied to sequence / k-mer characters in KmerAnalyzer were replaced by the canonical ASCII-only
// Seqeron.Genomics.Infrastructure.SequenceCase.ToUpperAscii. Under the invariant culture (Unicode simple case mapping,
// UnicodeData.txt: 017F;LATIN SMALL LETTER LONG S;...;0053) U+017F 'ſ' upper-cases to 'S', so a non-ASCII letter silently
// became the ASCII sequence symbol S. Nucleotide/IUPAC alphabets are ASCII (IUPAC-IUB 1970, NC-IUB 1985); a non-ASCII
// character is an unknown symbol, exactly like the ASCII placeholder '#'. Precedent: SequenceComplexity_NonAsciiFold_R6WP1_Tests
// (F66), B10 SequenceAssembler_NonAsciiFold_R2WP2_Tests (F273).
// Expected values: independent Python brute force from the definitions over exact code points (B04.md F71,
// scratchpad r7wp1/oracle.py): spaced words("SAſA", "11") = {SA:1, Aſ:1, ſA:1} (old fold {SA:2, AS:1});
// clumps("SAſAS", k 1, L 5, t 3) = {} (old {S}); clump windows("SſSASS", k 1, L 3, t 2) = S @ runs [0,0], [2,3] (old [0,3]);
// positions("SſS", "S") = [0, 2] (old [0,1,2]); positions("SAS", "ſ") = [] (old [0,2]).

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class KmerAnalyzer_NonAsciiFold_R7WP1_Tests
{
    private const char LongS = '\u017F';   // U+017F, invariant upper-case 'S'
    private const char Kelvin = '\u212A';  // U+212A, invariant lower-case 'k' (upper-case fold keeps it)

    // :345 CountKmersParallel: its parallel path (>= 2 ranges of ParallelMinWindowsPerRange windows) must equal CountKmers
    // (XML doc: "exactly (same keys and counts) for every input and option"). CountKmersCore folds ASCII-only since F66.
    [Test]
    public void CountKmersParallel_NonAsciiInput_EqualsCountKmers()
    {
        var chars = string.Concat(Enumerable.Repeat("ACGT", 35000)).ToCharArray();
        chars[70000] = LongS;
        chars[100000] = Kelvin;
        string seq = new string(chars);
        Assert.That(seq.Length - 3 + 1, Is.GreaterThanOrEqualTo(2 * KmerAnalyzer.ParallelMinWindowsPerRange),
            "input must reach the parallel path with 2 ranges");

        var serial = KmerAnalyzer.CountKmers(seq, 3);
        var parallel = KmerAnalyzer.CountKmersParallel(seq, 3, maxDegreeOfParallelism: 2);

        Assert.Multiple(() =>
        {
            Assert.That(parallel, Is.EquivalentTo(serial));
            // Oracle: the three windows covering 'ſ' keep it; no window reads 'S'.
            Assert.That(parallel["GT" + LongS], Is.EqualTo(1));
            Assert.That(parallel["T" + LongS + "C"], Is.EqualTo(1));
            Assert.That(parallel[LongS + "CG"], Is.EqualTo(1));
            Assert.That(parallel.Keys.Any(key => key.Contains('S')), Is.False);
            Assert.That(parallel["T" + Kelvin + "C"], Is.EqualTo(1));
        });
    }

    // :2200 CountSpacedWords: 'ſ' is a distinct match-position symbol, like '#'.
    [Test]
    public void CountSpacedWords_LongSIsDistinctSymbol()
    {
        var expected = new Dictionary<string, int> { ["SA"] = 1, ["A" + LongS] = 1, [LongS + "A"] = 1 };
        Assert.Multiple(() =>
        {
            Assert.That(KmerAnalyzer.CountSpacedWords("SA" + LongS + "A", "11"), Is.EquivalentTo(expected));
            Assert.That(KmerAnalyzer.CountSpacedWords("SA#A", "11"),
                Is.EquivalentTo(new Dictionary<string, int> { ["SA"] = 1, ["A#"] = 1, ["#A"] = 1 }));
            Assert.That(KmerAnalyzer.CountSpacedWords("A" + LongS + "GS", "101"),
                Is.EquivalentTo(new Dictionary<string, int> { ["AG"] = 1, [LongS + "S"] = 1 }));
            Assert.That(KmerAnalyzer.CountSpacedWords("sAsA", "11"),
                Is.EquivalentTo(new Dictionary<string, int> { ["SA"] = 2, ["AS"] = 1 }), "ASCII case still folds");
        });
    }

    // :2426 SpacedRead (spaced-faithful AcgtOnly path of SpacedWordDistance): only ASCII letters are read, so 'ſ' is deleted
    // like '#' (no visible defect before the fix either; the call now uses the canonical ASCII fold).
    [Test]
    public void SpacedWordDistance_AcgtOnly_LongSIsDeletedLikePlaceholder()
    {
        string[] patterns = ["1101"];
        var acgt = new KmerCountingOptions(AcgtOnly: true);
        double withLongS = KmerAnalyzer.SpacedWordDistance("ACG" + LongS + "TTGCA", "ACGTTGGA", patterns, KmerDistanceMetric.Euclidean, acgt);
        double withHash = KmerAnalyzer.SpacedWordDistance("ACG#TTGCA", "ACGTTGGA", patterns, KmerDistanceMetric.Euclidean, acgt);
        double deleted = KmerAnalyzer.SpacedWordDistance("ACGTTGCA", "ACGTTGGA", patterns, KmerDistanceMetric.Euclidean, acgt);
        Assert.Multiple(() =>
        {
            Assert.That(withLongS, Is.EqualTo(withHash));
            Assert.That(withLongS, Is.EqualTo(deleted));
        });
    }

    // :2786 FindClumps: "SAſAS", k 1, L 5, t 3 -> S occurs twice, no clump (old fold "SASAS": S x3 -> clump S).
    [Test]
    public void FindClumps_LongSIsDistinctSymbol()
    {
        Assert.Multiple(() =>
        {
            Assert.That(KmerAnalyzer.FindClumps("SA" + LongS + "AS", 1, 5, 3), Is.Empty);
            Assert.That(KmerAnalyzer.FindClumps("SA#AS", 1, 5, 3), Is.Empty);
            Assert.That(KmerAnalyzer.FindClumps("SAsAS", 1, 5, 3), Is.EqualTo(new[] { "S" }), "ASCII case still folds");
        });
    }

    // :2829 FindClumpWindows: "SſSASS", k 1, L 3, t 2 -> S qualifies in windows 0, 2, 3 -> runs [0,0], [2,3]
    // (old fold "SSSASS": windows 0..3, one run [0,3]).
    [Test]
    public void FindClumpWindows_LongSIsDistinctSymbol()
    {
        var clumps = KmerAnalyzer.FindClumpWindows("S" + LongS + "SASS", 1, 3, 2);
        var hash = KmerAnalyzer.FindClumpWindows("S#SASS", 1, 3, 2);
        Assert.Multiple(() =>
        {
            Assert.That(clumps.Select(c => c.Kmer), Is.EqualTo(new[] { "S" }));
            Assert.That(clumps[0].WindowRuns, Is.EqualTo(new[] { new ClumpWindowRun(0, 0), new ClumpWindowRun(2, 3) }));
            Assert.That(hash.Select(c => c.Kmer), Is.EqualTo(new[] { "S" }));
            Assert.That(hash[0].WindowRuns, Is.EqualTo(clumps[0].WindowRuns));
        });
    }

    // :2945/:2946 FindKmerPositions: text and k-mer fold ASCII-only.
    [Test]
    public void FindKmerPositions_LongSIsDistinctSymbol()
    {
        Assert.Multiple(() =>
        {
            Assert.That(KmerAnalyzer.FindKmerPositions("S" + LongS + "S", "S"), Is.EqualTo(new[] { 0, 2 }), "text fold");
            Assert.That(KmerAnalyzer.FindKmerPositions("SAS", LongS.ToString()), Is.Empty, "k-mer fold");
            Assert.That(KmerAnalyzer.FindKmerPositions(LongS + "A" + LongS, LongS.ToString()), Is.EqualTo(new[] { 0, 2 }));
            Assert.That(KmerAnalyzer.FindKmerPositions("sAs", "S"), Is.EqualTo(new[] { 0, 2 }), "ASCII case still folds");
        });
    }
}
