using System.Reflection;
using System.Text.Json;
using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.Chromosome;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-COMPARE-001 (B10 R1-WP25, A13-6): Mash bottom-s sketch option of the assembly comparison. Oracle rows:
/// tools/review/oracles/B10/minhash_assembly_oracle.py (pip mmh3 = MurmurHash3_x64_128 as Mash hash.cpp, own canonical k-mers,
/// bottom-s sketch and CommandDistance merge; TestData/Assembly/minhash_assembly_oracle.jsonl).
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_AssemblyMinHash_Tests
{
    private static IEnumerable<JsonElement> Rows()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("minhash_assembly_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0)
                rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static List<(string Id, string Sequence)> Records(JsonElement e)
        => e.EnumerateArray().Select(x => (x[0].GetString()!, x[1].GetString()!)).ToList();

    private static readonly string[] CaseNames = Rows().Select(r => r.GetProperty("name").GetString()!).ToArray();

    [TestCaseSource(nameof(CaseNames))]
    public void Sketch_MatchesMmh3Oracle(string name)
    {
        var row = Rows().Single(r => r.GetProperty("name").GetString() == name);
        var r = CompareAssembliesMinHash(Records(row.GetProperty("a")), Records(row.GetProperty("b")), "A", "B",
            row.GetProperty("k").GetInt32(), row.GetProperty("s").GetInt32(), row.GetProperty("seed").GetUInt32());
        Assert.Multiple(() =>
        {
            Assert.That(r.Length1, Is.EqualTo(row.GetProperty("len1").GetInt64()));
            Assert.That(r.Length2, Is.EqualTo(row.GetProperty("len2").GetInt64()));
            Assert.That(r.SketchHashes1, Is.EqualTo(row.GetProperty("n1").GetInt32()));
            Assert.That(r.SketchHashes2, Is.EqualTo(row.GetProperty("n2").GetInt32()));
            Assert.That(r.SharedHashes, Is.EqualTo(row.GetProperty("shared").GetInt32()));
            Assert.That(r.Denominator, Is.EqualTo(row.GetProperty("denom").GetInt32()));
            Assert.That(r.JaccardEstimate, Is.EqualTo(row.GetProperty("jaccard").GetDouble()).Within(1e-12));
            Assert.That(r.MashDistance, Is.EqualTo(row.GetProperty("distance").GetDouble()).Within(1e-12));
            Assert.That(r.PValue, Is.InRange(0.0, 1.0));
        });
    }

    [Test]
    public void MurmurHash3_MatchesMmh3Vectors()
    {
        var vectors = Rows().First().GetProperty("vectors").EnumerateArray().ToList();
        Assert.That(vectors, Is.Not.Empty);
        foreach (var v in vectors)
        {
            var (h1, h2) = KmerAnalyzer.MurmurHash3X64_128(System.Text.Encoding.ASCII.GetBytes(v[0].GetString()!), v[1].GetUInt32());
            Assert.That((h1, h2), Is.EqualTo((v[2].GetUInt64(), v[3].GetUInt64())), v[0].GetString());
        }
    }

    [Test]
    public void IdenticalAssemblies_DistanceZeroAndSketchEstimateNearExact()
    {
        var rng = new Random(5);
        var g = new string(Enumerable.Range(0, 20000).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var r = CompareAssembliesMinHash([("c", g)], [("d", g)]);
        Assert.That(r.MashDistance, Is.Zero);
        Assert.That(r.JaccardEstimate, Is.EqualTo(1.0));
        Assert.That(r.SketchHashes1, Is.EqualTo(1000));
        Assert.That(r.KmerSize, Is.EqualTo(21));
        Assert.That(r.Seed, Is.EqualTo(42u));
    }

    [Test]
    public void SketchEstimate_TracksExactJaccard_WithinSamplingError()
    {
        var rng = new Random(6);
        var g = new string(Enumerable.Range(0, 30000).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var m = g.ToCharArray();
        for (int i = 0; i < m.Length; i += 50)
            m[i] = m[i] == 'A' ? 'C' : 'A';
        var exact = CompareAssemblies([("a", g)], [("b", new string(m))]);
        var sk = CompareAssembliesMinHash([("a", g)], [("b", new string(m))], sketchSize: 5000);
        // standard error of a bottom-s Jaccard estimate ~ sqrt(J(1-J)/s) = 0.007 -> 5 sigma
        Assert.That(sk.JaccardEstimate, Is.EqualTo(exact.JaccardIndex).Within(0.04));
        Assert.That(sk.MashDistance, Is.EqualTo(exact.MashDistance).Within(0.003));
    }

    [Test]
    public void StrandAndContigOrder_DoNotChangeTheSketch()
    {
        var rng = new Random(7);
        string a = new(Enumerable.Range(0, 2000).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string b = new(Enumerable.Range(0, 2500).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
        var x = CompareAssembliesMinHash([("1", a), ("2", b)], [("1", Rc(b)), ("2", a)], kmerSize: 15, sketchSize: 100);
        Assert.That(x.MashDistance, Is.Zero);
        Assert.That(x.SharedHashes, Is.EqualTo(x.Denominator));
    }

    [Test]
    public void DisjointAssemblies_DistanceOne()
    {
        var r = CompareAssembliesMinHash([("a", new string('A', 100))], [("b", new string('C', 100))], kmerSize: 11, sketchSize: 10);
        Assert.That(r.MashDistance, Is.EqualTo(1.0));
        Assert.That(r.SharedHashes, Is.Zero);
    }

    [Test]
    public void InputValidation()
    {
        Assert.Throws<ArgumentNullException>(() => CompareAssembliesMinHash(null!, []));
        Assert.Throws<ArgumentNullException>(() => CompareAssembliesMinHash([], null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => CompareAssembliesMinHash([], [], kmerSize: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => CompareAssembliesMinHash([], [], kmerSize: 33));
        Assert.Throws<ArgumentOutOfRangeException>(() => CompareAssembliesMinHash([], [], sketchSize: 0));
    }

    [Test]
    public void ExactComparisonRemainsDefault_SketchIsOptIn()
    {
        var exact = CompareAssemblies([("a", "ACGTACGTTGCAACGTAGCTAGCTAGGATCGATCGATGCATGCA")], [("b", "ACGTACGTTGCAACGTAGCTAGCTAGGATCGATCGATGCATGCA")], kmerSize: 5);
        Assert.That(exact.JaccardIndex, Is.EqualTo(1.0));
    }
}
