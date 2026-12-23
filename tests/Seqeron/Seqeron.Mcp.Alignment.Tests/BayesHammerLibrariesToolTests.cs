using System.IO.Compression;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>F2276: <c>correct_reads_bayes_hammer</c> with several libraries on the corpus of real spades.py 3.15.5 runs (corrected/*.cor.fastq of every library).</summary>
[TestFixture]
public class BayesHammerLibrariesToolTests
{
    private static List<JsonElement> Rows()
    {
        using var s = typeof(BayesHammerLibrariesToolTests).Assembly.GetManifestResourceStream("spades_hammer_libs_real.jsonl.gz")!;
        using var reader = new StreamReader(new GZipStream(s, CompressionMode.Decompress));
        var rows = new List<JsonElement>();
        while (reader.ReadLine() is { } line)
            if (line.Length > 0) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static BayesHammerLibraryInput Input(JsonElement lib)
    {
        var recs = lib.GetProperty("recs").EnumerateArray().Select(rec => rec.EnumerateArray().Select(x => (S: x[0].GetString()!, Q: x[1].GetString()!)).ToArray()).ToList();
        return lib.GetProperty("kind").GetString() == "pe"
            ? new BayesHammerLibraryInput(recs.Select(r => r[0].S).ToArray(), recs.Select(r => (string?)r[0].Q).ToArray(), recs.Select(r => r[1].S).ToArray(), recs.Select(r => (string?)r[1].Q).ToArray())
            : new BayesHammerLibraryInput(SingleReads: recs.Select(r => r[0].S).ToArray(), SingleQualities: recs.Select(r => (string?)r[0].Q).ToArray());
    }

    [Test]
    public void CorrectReadsBayesHammer_Libraries_MatchRealPairCountsAndCore_AndShareOneIndex()
    {
        var row = Rows()[0];
        var inputs = row.GetProperty("libs").EnumerateArray().Select(Input).ToArray();
        Assert.That(inputs, Has.Length.GreaterThanOrEqualTo(2));

        var dto = AlignmentTools.CorrectReadsBayesHammer(libraries: inputs, qualityOffset: 33);

        var core = SequenceAssembler.CorrectReadsBayesHammerLibraries(inputs.Select(l => new BayesHammerLibrary(
            l.LeftReads ?? [], l.LeftQualities, l.RightReads ?? [], l.RightQualities, l.SingleReads, l.SingleQualities)).ToList(), new BayesHammerOptions { QualityOffset = 33 });
        Assert.That(dto.Libraries, Has.Length.EqualTo(inputs.Length));
        Assert.That(dto.LeftReads, Is.Empty);
        Assert.That(dto.IndexedKmers, Is.EqualTo(core[0].Statistics.IndexedKmers));
        var corrected = row.GetProperty("corrected").EnumerateObject().ToList();
        for (int i = 0; i < inputs.Length; i++)
        {
            Assert.That(dto.Libraries![i].LeftReads, Is.EqualTo(core[i].LeftReads));
            Assert.That(dto.Libraries[i].RightReads, Is.EqualTo(core[i].RightReads));
            Assert.That(dto.Libraries[i].SingleReads, Is.EqualTo(core[i].SingleReads));
            string file = inputs[i].LeftReads is null ? $"l{i}_s." : $"l{i}_1.";
            int real = corrected.Single(p => p.Name.StartsWith(file, StringComparison.Ordinal)).Value.GetArrayLength();
            Assert.That(inputs[i].LeftReads is null ? dto.Libraries[i].SingleReads.Length : dto.Libraries[i].LeftReads.Length, Is.EqualTo(real), $"library {i}: real spades.py read count");
        }

        // one index over all libraries: the run of library 0 alone indexes fewer k-mers
        Assert.That(AlignmentTools.CorrectReadsBayesHammer(libraries: [inputs[0]], qualityOffset: 33).IndexedKmers, Is.LessThan(dto.IndexedKmers));
    }

    [Test]
    public void CorrectReadsBayesHammer_Libraries_InvalidArguments_Throw()
    {
        var lib = new BayesHammerLibraryInput(SingleReads: ["ACGT"]);
        Assert.Throws<ArgumentException>(() => AlignmentTools.CorrectReadsBayesHammer(["ACGT"], libraries: [lib]));
        Assert.Throws<ArgumentException>(() => AlignmentTools.CorrectReadsBayesHammer(libraries: []));
        Assert.Throws<ArgumentException>(() => AlignmentTools.CorrectReadsBayesHammer(libraries: [new BayesHammerLibraryInput(LeftReads: ["ACGT"])]));
    }
}
