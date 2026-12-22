using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ALIGN-MULTI-001 (B09 WP114f, row R15-14e): the PRSS / ssearch36 statistics of a library of SEVERAL sequences against the installed FASTA 36.3.8i
/// (scripts/alignment/generate_prss_library_oracle.py: <c>ssearch36 -T 1 -q [-n] ... query library</c> under <c>libfaketime</c> frozen at a microsecond reading, every row run twice and equal, valgrind on every ~100th row and on
/// every failing row). Sets: a <c>-z 1 / 4 / 5</c> libraries of 2 - 60 sequences (the length regression <c>fit_llen</c>, <c>proc_hist_r</c> / <c>proc_hist_ri</c>), b <c>-z 0 .. 5</c> (unscaled normal, censored fit <c>mle_cen</c>,
/// Altschul/Gish), c libraries of 10 - 83 sequences with <c>-k</c> around the library size, d libraries of 84 - 400 sequences, e <c>-z 20 .. 26</c>, <c>-z 31 .. 41</c>, the second flag and <c>-E</c> (the second estimate from the
/// shuffled best sequences), f <c>-z 10 .. 20</c> (shuffles inside the scan), g <c>-z 6 / 16 / 26 / 36</c> (MLE-2 with composition; protein and DNA), h nucleotide libraries (IUPAC, <c>U</c>, lower case; every flag),
/// i protein and nucleotide libraries with <c>-M</c>, <c>-Z</c>, <c>-E</c>, short and empty sequences, duplicates, <c>-v</c>, lower case, <c>-k</c> up to 5 000, j libraries of 1 900 to 90 000 sequences (reservoir sampling,
/// the buffer ring of the threaded reader, best-score pruning), k sequences cut into overlapping pieces (longer than 44 990 / 149 990 residues), l <c>-z 4</c> (<c>proc_hist_ri</c>) for protein and nucleotide libraries.
/// The block, the parameters line, every line of the list of the best scores and the <c>s-w opt</c> line of every alignment are compared as strings.
/// </summary>
[TestFixture]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class FastaShuffleStatistics_Library_Oracle_Tests
{
    private const int MinimumMeasuredRows = 320;

    private static List<JsonElement> Rows(string set)
    {
        string name = $"Seqeron.Genomics.Tests.TestData.Alignment.fasta_prss_library_{set}.jsonl";
        using var stream = TestDataResource.Open(name) ?? throw new InvalidOperationException(name + " not embedded");
        return FastaShuffleStatistics_LibraryOracle.Load([stream]);
    }

    private static readonly string[] Sets = ["a", "b", "c", "d", "e", "f", "g", "h", "i", "j", "k", "l"];

    public static IEnumerable<string> AllSets() => Sets;

    // the proof of a refused row (the program: no end, crash, fatal error or valgrind: use of uninitialised memory)
    private static bool HasProof(JsonElement r)
    {
        string vg = FastaShuffleStatistics_LibraryOracle.Str(r, "valgrind");
        return vg.StartsWith("exit", StringComparison.Ordinal) || vg.StartsWith("skipped: the run does not end", StringComparison.Ordinal);
    }

    [TestCaseSource(nameof(AllSets))]
    public void Corpus_HasAtLeast320MeasuredRows_AndEveryRefusedRowHasAProof(string set)
    {
        var rows = Rows(set);
        var refused = rows.Where(FastaShuffleStatistics_LibraryOracle.IsRefused).ToList();
        int measured = rows.Count - refused.Count;
        Assert.That(measured, Is.GreaterThanOrEqualTo(MinimumMeasuredRows), $"set {set}");
        Assert.That(refused.Where(r => !HasProof(r)).Select(FastaShuffleStatistics_LibraryOracle.Label), Is.Empty, "a refused row needs the program's own failure as proof");
        Assert.That(rows.Select(r => FastaShuffleStatistics_LibraryOracle.Str(r, "branch")).Distinct().Count(), Is.GreaterThanOrEqualTo(3), "a set exercises several statistics branches");
    }

    // measured rows: the port computes the lines of the program; a row the program answers with uninitialised memory (valgrind exit 99, deterministic output recorded) may be refused by the port
    private static void Compare(string set, int every)
    {
        var bad = new List<string>();
        int measured = 0, equal = 0, refusedWithProof = 0, index = 0;
        foreach (var r in Rows(set))
        {
            string label = FastaShuffleStatistics_LibraryOracle.Label(r);
            if (FastaShuffleStatistics_LibraryOracle.IsRefused(r))
            {
                try
                {
                    FastaShuffleStatistics_LibraryOracle.Run(r);
                    bad.Add($"{label}: the program fails on this row but the port computed it");
                }
                catch (NotSupportedException)
                {
                }

                continue;
            }

            if (index++ % every != 0)
                continue;
            measured++;
            try
            {
                string? mismatch = FastaShuffleStatistics_LibraryOracle.Mismatch(r, FastaShuffleStatistics_LibraryOracle.Run(r));
                if (mismatch is null)
                    equal++;
                else
                    bad.Add($"{label}: {mismatch[..Math.Min(mismatch.Length, 600)]}");
            }
            catch (NotSupportedException ex) when (FastaShuffleStatistics_LibraryOracle.Str(r, "valgrind").StartsWith("exit 99", StringComparison.Ordinal))
            {
                refusedWithProof++;
                _ = ex;
            }
            catch (NotSupportedException ex)
            {
                bad.Add($"{label}: refused without proof: {ex.Message[..Math.Min(ex.Message.Length, 200)]}");
            }
        }

        Assert.That(bad, Is.Empty, $"set {set}: measured {measured}, equal {equal}, refused with proof {refusedWithProof}");
        Assert.That(equal + refusedWithProof, Is.EqualTo(measured));
        Assert.That(equal, Is.GreaterThan(0));
    }

    [TestCaseSource(nameof(AllSets))]
    public void Library_EqualsSsearch36_OnEveryEighthMeasuredRow_AndEveryRefusedRow(string set) => Compare(set, 8);

    [TestCaseSource(nameof(AllSets))]
    [Explicit("All measured rows of the set (5 153 measured rows in the 12 sets, about 50 minutes in Release); run once per change of the port")]
    public void Library_EqualsSsearch36_OnEveryRow(string set) => Compare(set, 1);

    [TestCase("1-100", 1, 100)]
    [TestCase("100-300", 100, 300)]
    [TestCase("-300", 0, 300)]
    [TestCase("0-300", 0, 300)]
    [TestCase("100-0", 100, 500_000_000)]
    public void ParseRange_ReadsTheOptionAsTheProgramDoes(string text, int low, int high)
    {
        var (l, h) = FastaShuffleStatistics.ParseRange(text);
        Assert.That(l, Is.EqualTo(low));
        Assert.That(h, Is.EqualTo(high), "a high of 0 is the program's BIGNUM of 500 000 000");
    }
}
