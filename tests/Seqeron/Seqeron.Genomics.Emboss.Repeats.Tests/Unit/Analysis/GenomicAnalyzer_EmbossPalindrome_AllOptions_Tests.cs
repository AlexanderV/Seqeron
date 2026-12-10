// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.Repeats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
// GENOMIC-REPEAT-001 / REP-PALIN-001 / REP-INV-001 (B09 WP110c, F425) - the parity of GenomicAnalyzer.FindPalindromes and RepeatFinder.FindInvertedRepeats with EMBOSS palindrome 6.6.0 on ALL its options,
// on the rows of emboss_prog_palindrome_oracle.jsonl.gz (scripts/alignment/generate_emboss_prog_wp110c_oracle.py palindrome; the same file as the program oracle of Seqeron.Genomics.Emboss.SequenceFormats.Tests).

using System.IO.Compression;
using System.Text.Json;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class GenomicAnalyzer_EmbossPalindrome_AllOptions_Tests
{
    private sealed record Stem(int LeftStart, int LeftEnd, int RightFirst, int RightLast);

    private sealed record Block(string Name, int Length, int Begin, int End, int MinLen, int MaxLen, int Gap, int Mismatches, List<Stem> Stems);

    private sealed record Row(List<string> Args, string In, string Text);

    private static readonly HashSet<string> PlainOptions = ["-sequence", "-minpallen", "-maxpallen", "-gaplimit", "-nummismatches", "-overlap", "-nooverlap", "-outfile", "-sbegin", "-send"];

    private const string ProgramOracle = "Seqeron.Genomics.Tests.TestData.Alignment.emboss_prog_palindrome_oracle.jsonl.gz";
    private const string ParityOracle = "Seqeron.Genomics.Tests.TestData.Alignment.palindrome_acgt_oracle.jsonl.gz";

    private static List<Row> ReadRows(string resource = ProgramOracle)
    {
        using var stream = TestDataResource.Open(resource) ?? throw new InvalidOperationException($"Embedded oracle '{resource}' not found.");
        using var gz = new GZipStream(stream, CompressionMode.Decompress);
        using var reader = new StreamReader(gz);
        var rows = new List<Row>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            var j = JsonDocument.Parse(line).RootElement;
            if (j.GetProperty("rc").GetInt32() != 0)
                continue;
            var args = j.GetProperty("args").EnumerateArray().Select(x => x.GetString()!).ToList();
            string text = j.GetProperty("out").GetString()!;
            foreach (var f in j.GetProperty("outfiles").EnumerateObject())
                text += f.Value.GetString();
            rows.Add(new Row(args, j.GetProperty("files").GetProperty("in.dat").GetString()!, text));
        }

        return rows;
    }

    // rows that run with the plain options only (no range, no reversal, no format, a FASTA input)
    private static bool IsPlain(Row r)
    {
        for (int i = 0; i < r.Args.Count; i++)
        {
            string a = r.Args[i];
            if (a.StartsWith('-'))
            {
                if (!PlainOptions.Contains(a))
                    return false;
            }
            else if (i > 0 && (r.Args[i - 1] == "-overlap" || r.Args[i - 1] == "-nooverlap"))
            {
                return false;                       // a stray value after a boolean: the text goes to the next parameter
            }
        }

        return r.In.StartsWith('>');
    }

    private static List<(string Name, string Seq)> Fasta(string text)
    {
        var list = new List<(string, string)>();
        string? name = null;
        var sb = new System.Text.StringBuilder();
        foreach (string line in text.Split('\n'))
        {
            if (line.StartsWith('>'))
            {
                if (name is not null)
                    list.Add((name, sb.ToString()));
                name = Regex.Split(line[1..], @"[ \t]")[0];
                sb.Clear();
            }
            else
            {
                sb.Append(line.Trim());
            }
        }

        if (name is not null)
            list.Add((name, sb.ToString()));
        return list;
    }

    private static readonly Regex HeaderRx = new(
        @"Palindromes of:  (.*) \nSequence length is: (\d+) \nStart at position: (-?\d+)\nEnd at position: (-?\d+)\nMinimum length of Palindromes is: (-?\d+) \nMaximum length of Palindromes is: (-?\d+) \nMaximum gap between elements is: (-?\d+) \nNumber of mismatches allowed in Palindrome: (-?\d+)\n\n\n\nPalindromes:\n",
        RegexOptions.CultureInvariant);

    private static List<Block> Blocks(string text)
    {
        var blocks = new List<Block>();
        var heads = HeaderRx.Matches(text);
        for (int k = 0; k < heads.Count; k++)
        {
            var m = heads[k];
            int from = m.Index + m.Length;
            int to = k + 1 < heads.Count ? heads[k + 1].Index : text.Length;
            var stems = new List<Stem>();
            var lines = text[from..to].Split('\n');
            int i = 0;
            while (i + 2 < lines.Length)
            {
                if (lines[i].Length > 9 && char.IsDigit(lines[i][0]) && lines[i + 1].StartsWith("         ", StringComparison.Ordinal) && lines[i + 2].Length > 9 && char.IsDigit(lines[i + 2][0]))
                {
                    var a = lines[i].Split(' ', StringSplitOptions.RemoveEmptyEntries);
                    var b = lines[i + 2].Split(' ', StringSplitOptions.RemoveEmptyEntries);
                    stems.Add(new Stem(int.Parse(a[0]), int.Parse(a[^1]), int.Parse(b[0]), int.Parse(b[^1])));
                    i += 2;
                }

                i++;
            }

            int G(int g) => int.Parse(m.Groups[g].Value);
            blocks.Add(new Block(m.Groups[1].Value, G(2), G(3), G(4), G(5), G(6), G(7), G(8), stems));
        }

        return blocks;
    }

    private static bool IsAcgt(string s) => s.Length > 0 && s.All(c => "ACGTacgt".Contains(c));

    [Test]
    public void FindInvertedRepeats_EqualsEmbossPalindrome_AllOptionsOnAcgt()
    {
        // the exact-stem engine models -minpallen -maxpallen -gaplimit -nummismatches, -overlap Y (the default) and a range -sbegin / -send on A/C/G/T sequences; an unbounded loop of at least 0: minLoop 0
        int compared = 0, withStems = 0, withGap = 0, withMismatch = 0, withMax = 0, withRange = 0, stems = 0;
        foreach (var row in ReadRows(ParityOracle).Where(IsPlain))
        {
            var seqs = Fasta(row.In);
            var blocks = Blocks(row.Text);
            Assert.That(blocks, Has.Count.EqualTo(seqs.Count), string.Join(' ', row.Args));
            for (int i = 0; i < blocks.Count; i++)
            {
                var b = blocks[i];
                string whole = seqs[i].Seq.ToUpperInvariant();
                Assert.That(IsAcgt(whole) && b.Length == whole.Length, Is.True);
                if (b.MinLen < 2 || b.End < b.Begin)
                    continue;
                string seq = whole.Substring(b.Begin - 1, b.End - b.Begin + 1);
                int shift = b.Begin - 1;
                var model = RepeatFinder.FindInvertedRepeats(seq, b.MinLen, b.Gap, 0, b.Mismatches, b.MaxLen)
                    .Select(r => (r.LeftArmStart + 1 + shift, r.LeftArmStart + r.ArmLength + shift, r.RightArmStart + r.ArmLength + shift, r.RightArmStart + 1 + shift))
                    .OrderBy(x => x).ToList();
                var program = b.Stems.Select(s => (s.LeftStart, s.LeftEnd, s.RightFirst, s.RightLast)).OrderBy(x => x).ToList();
                Assert.That(model, Is.EqualTo(program), $"{string.Join(' ', row.Args)} sequence {b.Name}");
                compared++;
                stems += program.Count;
                if (program.Count > 0)
                    withStems++;
                if (b.Gap > 0)
                    withGap++;
                if (b.Mismatches > 0)
                    withMismatch++;
                if (b.MaxLen < b.Length / 2)
                    withMax++;
                if (shift > 0 || b.End < b.Length)
                    withRange++;
            }
        }

        Assert.That(compared, Is.GreaterThan(300), "sequences compared");
        Assert.That(stems, Is.GreaterThan(1000), "stems compared");
        Assert.That(withStems, Is.GreaterThan(250));
        Assert.That(withGap, Is.GreaterThan(200));
        Assert.That(withMismatch, Is.GreaterThan(100));
        Assert.That(withMax, Is.GreaterThan(100));
        Assert.That(withRange, Is.GreaterThan(50));
    }

    [Test]
    public void FindPalindromes_PerCentreLongest_EqualsEmbossPalindrome_WhereTheModelsMeet()
    {
        // FindPalindromes lists every even reverse-complement window of 2m..2M (REVP): the program with -gaplimit 0 -nummismatches 0 -overlap lists per centre the longest one, capped to the arm M
        int compared = 0, withStems = 0;
        foreach (var row in ReadRows(ParityOracle).Where(IsPlain))
        {
            var seqs = Fasta(row.In);
            var blocks = Blocks(row.Text);
            for (int i = 0; i < blocks.Count; i++)
            {
                var b = blocks[i];
                string seq = seqs[i].Seq.ToUpperInvariant();
                if (b.Gap != 0 || b.Mismatches != 0 || b.Begin != 1 || b.End != seq.Length || b.MinLen < 2)
                    continue;
                var all = GenomicAnalyzer.FindPalindromes(seq, 2 * b.MinLen, 2 * b.MaxLen).ToList();
                var longest = all.GroupBy(p => p.Position + (p.Length / 2)).Select(g => g.OrderByDescending(p => p.Length).First())
                    .Select(p => (p.Position + 1, p.Position + (p.Length / 2), p.Position + p.Length, p.Position + (p.Length / 2) + 1)).OrderBy(x => x).ToList();
                var program = b.Stems.Select(s => (s.LeftStart, s.LeftEnd, s.RightFirst, s.RightLast)).OrderBy(x => x).ToList();
                Assert.That(longest, Is.EqualTo(program), $"{string.Join(' ', row.Args)} sequence {b.Name}");
                compared++;
                if (program.Count > 0)
                    withStems++;
            }
        }

        Assert.That(compared, Is.GreaterThan(30), "sequences compared");
        Assert.That(withStems, Is.GreaterThan(25));
    }

    [Test]
    public void FindInvertedRepeats_DiffersFromEmbossPalindrome_WithNoOverlapAndWithAmbiguityCodes()
    {
        // where the exact-stem engine (and so FindPalindromes) is NOT the program: -nooverlap merges stems that overlap on both arms, the program pairs IUPAC codes (r with y, n with n)
        int noOverlapDiffers = 0, noOverlapRows = 0, iupacDiffers = 0, iupacRows = 0;
        foreach (var row in ReadRows().Where(IsPlain))
        {
            bool noOverlap = row.Args.Contains("-nooverlap");
            var seqs = Fasta(row.In);
            var blocks = Blocks(row.Text);
            if (blocks.Count != seqs.Count)
                continue;
            for (int i = 0; i < blocks.Count; i++)
            {
                var b = blocks[i];
                string seq = seqs[i].Seq.ToUpperInvariant();
                bool acgt = IsAcgt(seq);
                if ((acgt && !noOverlap) || b.Begin != 1 || b.End != seq.Length || b.MinLen < 2 || b.MaxLen < b.MinLen)
                    continue;
                var model = RepeatFinder.FindInvertedRepeats(seq, b.MinLen, b.Gap, 0, b.Mismatches, b.MaxLen)
                    .Select(r => (r.LeftArmStart + 1, r.LeftArmStart + r.ArmLength, r.RightArmStart + r.ArmLength, r.RightArmStart + 1)).OrderBy(x => x).ToList();
                var program = b.Stems.Select(s => (s.LeftStart, s.LeftEnd, s.RightFirst, s.RightLast)).OrderBy(x => x).ToList();
                bool differs = !model.SequenceEqual(program);
                if (noOverlap && acgt)
                {
                    noOverlapRows++;
                    if (differs)
                        noOverlapDiffers++;
                }
                else if (!acgt && !noOverlap)
                {
                    iupacRows++;
                    if (differs)
                        iupacDiffers++;
                }
            }
        }

        Assert.That(noOverlapRows, Is.GreaterThan(20));
        Assert.That(noOverlapDiffers, Is.GreaterThan(5), "-nooverlap merges stems the exact-stem engine reports separately");
        Assert.That(iupacRows, Is.GreaterThan(20));
        Assert.That(iupacDiffers, Is.GreaterThan(5), "the program pairs the ambiguity codes, the engine pairs A/C/G/T only");
    }
}
