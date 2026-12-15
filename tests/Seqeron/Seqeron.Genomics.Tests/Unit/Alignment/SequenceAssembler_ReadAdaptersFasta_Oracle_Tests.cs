using System.Reflection;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ASSEMBLY-TRIM-001 (R10-WP12, A22-10): <see cref="SequenceAssembler.ReadAdaptersFasta"/> against the real cutadapt 5.2
/// <c>read_adapters_fasta</c> (dnaio FastaReader) on 300 generated FASTA texts
/// (<c>tools/review/oracles/B10/adapters_fasta_oracle.py</c>).
/// </summary>
[TestFixture]
public class SequenceAssembler_ReadAdaptersFasta_Oracle_Tests
{
    [Test]
    public void ReadAdaptersFasta_EqualsCutadaptReadAdaptersFasta_OnGeneratedTexts()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(asm.GetManifestResourceNames().Single(n => n.EndsWith("adapters_fasta_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        int cases = 0, errors = 0, unnamed = 0, multi = 0;
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            using var doc = JsonDocument.Parse(line);
            var root = doc.RootElement;
            string text = root.GetProperty("text").GetString()!;
            if (root.TryGetProperty("error", out _))
            {
                Assert.Throws<ArgumentException>(() => SequenceAssembler.ReadAdaptersFasta(text), $"case {cases}: {text}");
                errors++;
            }
            else
            {
                var expected = root.GetProperty("records").EnumerateArray()
                    .Select(r => (Name: r[0].ValueKind == JsonValueKind.Null ? null : r[0].GetString(), Sequence: r[1].GetString()!)).ToList();
                var actual = SequenceAssembler.ReadAdaptersFasta(text);
                Assert.That(actual.Select(a => (a.Name, a.Sequence)), Is.EqualTo(expected), $"case {cases}: {text}");
                unnamed += expected.Count(e => e.Name is null);
                if (expected.Count > 1) multi++;
            }
            cases++;
        }
        Assert.That(cases, Is.EqualTo(300));
        Assert.That(errors, Is.GreaterThanOrEqualTo(3));
        Assert.That(unnamed, Is.GreaterThanOrEqualTo(10));
        Assert.That(multi, Is.GreaterThanOrEqualTo(50));
    }

    [Test]
    public void ReadAdaptersFasta_NullText_Throws_AndEmptyTextYieldsNoRecords()
    {
        Assert.Throws<ArgumentNullException>(() => SequenceAssembler.ReadAdaptersFasta(null!));
        Assert.That(SequenceAssembler.ReadAdaptersFasta(""), Is.Empty);
    }
}
