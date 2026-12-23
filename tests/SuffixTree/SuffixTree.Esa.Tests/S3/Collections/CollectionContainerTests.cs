extern alias FrozenS2;

using System.Text;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.Ingest;
using Frozen = FrozenS2::SuffixTree.Esa.FrozenS2.FrozenS2Reader;

namespace SuffixTree.Esa.Tests.S3.Collections;

/// <summary>What the container tests share: the generated FASTA inputs and the comparison of the head's builder with the frozen S2 builder.</summary>
internal static class ContainerCases
{
    /// <summary>FASTA inputs of the options that existed at S2 (no separator): the collections of the generator, in the shapes of S2.11 (LF and CRLF, line widths, a lower-case record, N, an empty record, a missing last line feed).</summary>
    internal static IEnumerable<(string Label, byte[] Fasta, bool Fold, bool RejectN, bool First, bool Table)> FastaInputs(int count, ulong seed)
    {
        int i = 0;
        foreach (string[] docs in CollectionSupport.Collections(seed, count, 70))
        {
            string[] d = [.. docs];
            if (i % 5 == 1 && d.Length > 0) d[0] = d[0].ToLowerInvariant();
            byte[] fasta = CollectionSupport.Fasta(d, width: 1 + (i % 23), crlf: i % 3 == 0);
            if (i % 11 == 4 && fasta.Length > 1 && fasta[^1] == (byte)'\n') fasta = fasta[..^(fasta[^2] == (byte)'\r' ? 2 : 1)]; // no line feed at the end (a CRLF goes whole: a lone CR is an error)
            bool reject = i % 7 == 6 && !d.Any(s => s.Contains('N', StringComparison.Ordinal));
            yield return ($"fasta {i}", fasta, i % 13 != 12, reject, i % 17 == 16, i % 4 != 3);
            i++;
        }
    }

    /// <summary>Builds with the frozen S2 builder and with the head's (the public builders, one thread, no fsync) and compares the bytes.</summary>
    internal static void AssertSameBytes(TempDir dir, string label, byte[]? fasta, byte[]? text, bool fold, bool rejectN, bool first, bool table, bool psi)
    {
        string input = dir.File("in.bin");
        File.WriteAllBytes(input, fasta ?? text!);
        string a = dir.File("frozen.sesa"), b = dir.File("head.sesa"), wa = dir.Sub("wa"), wb = dir.Sub("wb");
        Directory.CreateDirectory(wa);
        Directory.CreateDirectory(wb);
        if (fasta is not null)
        {
            var options = new FastaOptions { CaseFold = fold, NPolicy = rejectN ? FastaNPolicy.Reject : FastaNPolicy.Keep, Records = first ? FastaRecords.First : FastaRecords.Concatenate, RecordTable = table };
            InvalidDataException? refused = null;
            try
            {
                Frozen.BuildFasta(input, a, wa, fold, rejectN, first, table, psi);
            }
            catch (InvalidDataException e)
            {
                refused = e; // the S2 reader refuses the input (an input that the options make invalid): the head must refuse it with the same words
            }

            if (refused is not null)
            {
                InvalidDataException same = Assert.Throws<InvalidDataException>(() => EsaIndexBuilder.Build(IIndexInput.FromFasta(input, options), b, new EsaBuildOptions { Threads = 1, Fsync = false, IncludePsi = psi, ScratchDirectory = wb }))!;
                Assert.That(same.Message, Is.EqualTo(refused.Message), $"{label}: the head refuses what the S2 builder refuses, in the same words");
                Assert.That(File.Exists(b), Is.False, $"{label}: and leaves no container");
                return;
            }

            _ = EsaIndexBuilder.Build(IIndexInput.FromFasta(input, options), b, new EsaBuildOptions { Threads = 1, Fsync = false, IncludePsi = psi, ScratchDirectory = wb });
        }
        else
        {
            Frozen.BuildText(input, a, wa, psi);
            _ = EsaIndexBuilder.Build(IIndexInput.FromTextFile(input), b, new EsaBuildOptions { Threads = 1, Fsync = false, IncludePsi = psi, ScratchDirectory = wb });
        }

        byte[] x = File.ReadAllBytes(a), y = File.ReadAllBytes(b);
        Assert.That(y.AsSpan().SequenceEqual(x), Is.True, $"{label}: the container of the head is byte for byte the container of the S2 builder ({y.Length} against {x.Length} bytes)");
        File.Delete(a);
        File.Delete(b);
    }
}

/// <summary>
/// Work package S3.6, rows R2, R3, R7 (d), R8: the container. Without a separator every byte of every container is as S2 wrote it (the frozen S2 builder is the oracle, on generated FASTA and text inputs; the identity rulings of S2.11 hold);
/// with one, the container is the container of the text with its separators plus the two sections, round-trips through every validation level, and answers like the oracle.
/// </summary>
[TestFixture]
public class CollectionContainerTests
{
    [Test]
    public void ReferenceHashes_AreUnchanged_WithoutASeparator()
    {
        // the 12 reference hashes of the S1 hand-off are reproduced by analysis/s3/s36/reference_hashes.sh (inputs of 10^6 .. 10^8 symbols, outside the default stage); here the same claim is tested against the S2 builder itself
        // on generated inputs: a text file and a FASTA of every option of S2 give, byte for byte, the container that the frozen S2 builder writes
        using var dir = new TempDir();
        int made = 0;
        foreach ((string label, byte[] fasta, bool fold, bool rejectN, bool first, bool table) in ContainerCases.FastaInputs(40, S3Seeds.Default))
        {
            ContainerCases.AssertSameBytes(dir, label, fasta, null, fold, rejectN, first, table, psi: made % 2 == 0);
            made++;
        }

        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Default, 40))
        {
            if (c.Text.Length == 0 || c.Text.Any(ch => ch > 255)) continue;
            ContainerCases.AssertSameBytes(dir, $"text {c.Index}", null, Encoding.Latin1.GetBytes(c.Text), true, false, false, true, psi: made % 3 != 0);
            made++;
        }

        Assert.That(made, Is.GreaterThanOrEqualTo(60));
        TestContext.Out.WriteLine($"S36-IDENTITY containers={made} differences=0");
    }

    [Test]
    public void FastaIdentityGates_AreUnchanged()
    {
        // the two gates of S2.11 (ruling 8) for FASTA inputs without a separator: the container of a FASTA without the table is the container of the cleaned text; with it, every other section is the section of that container
        using var dir = new TempDir();
        int i = 0;
        foreach ((string label, byte[] fasta, bool fold, bool rejectN, bool first, bool table) in ContainerCases.FastaInputs(25, S3Seeds.Default))
        {
            var options = new FastaOptions { CaseFold = fold, NPolicy = rejectN ? FastaNPolicy.Reject : FastaNPolicy.Keep, Records = first ? FastaRecords.First : FastaRecords.Concatenate, RecordTable = table };
            byte[] cleaned = IngestBuild.Cleaned(fasta, options);
            var fromText = IngestBuild.FromText(dir, cleaned, SesaRun.Tiny(i), $"t{i}");
            var fromFasta = IngestBuild.FromFasta(dir, fasta, options, SesaRun.Tiny(i), $"f{i}");
            if (!table || fromFasta.Result.DocMapRecords == 0)
            {
                Assert.That(fromFasta.Container.AsSpan().SequenceEqual(fromText.Container), Is.True, $"{label}: without a table the container of the FASTA is the container of the cleaned text");
            }
            else
            {
                IngestBuild.AssertRuling8(fromText.Container, fromFasta.Container, table: true, label);
            }

            File.Delete(fromText.Target);
            File.Delete(fromFasta.Target);
            i++;
        }

        Assert.That(i, Is.EqualTo(25));
    }

    [Test]
    public void TheSeparatedContainer_IsTheContainerOfTheSeparatedText_PlusTheTwoSections()
    {
        using var dir = new TempDir();
        int i = 0;
        foreach (string[] docs in CollectionSupport.Collections(S3Seeds.Default, 40, 60))
        {
            var sep = CollectionSupport.Build(dir, docs, '#', v: i, tag: $"s{i}");
            CollectionLayout layout = CollectionSupport.Layout(docs);
            var text = IngestBuild.FromText(dir, Encoding.Latin1.GetBytes(layout.Text), SesaRun.Tiny(i), $"x{i}");
            SesaOracle a = SesaOracle.FromBytes(text.Container), b = SesaOracle.FromBytes(sep.Container);
            Assert.That(b.TextSha256, Is.EqualTo(a.TextSha256), $"collection {i}: the text with its separators");
            Assert.That((b.TextLen, b.Sigma, b.NodeCount, b.LrsDepth), Is.EqualTo((a.TextLen, a.Sigma, a.NodeCount, a.LrsDepth)));
            foreach (OracleSection s in a.Sections)
            {
                OracleSection t = b.Sections.Single(x => x.Kind == s.Kind);
                Assert.That(b.Payload(t).AsSpan().SequenceEqual(a.Payload(s)), Is.True, $"collection {i}: section {s.Kind}");
            }

            File.Delete(sep.Target);
            File.Delete(text.Target);
            i++;
        }
    }

    [Test]
    public void ARecordThatHoldsTheSeparatorLetter_FailsTheBuildByName_AndLeavesNoTarget()
    {
        using var dir = new TempDir();
        // the separator is a letter that the alphabet already has: the record that holds it is named
        byte[] fasta = CollectionSupport.Fasta(["ACGT", "GGNTT", "AC"], names: ["first", "second", "third"]);
        string input = dir.File("in.fa"), target = dir.File("out.sesa"), work = dir.Sub("w");
        File.WriteAllBytes(input, fasta);
        Directory.CreateDirectory(work);
        InvalidDataException e = Assert.Throws<InvalidDataException>(() => SesaBuilder.Build(IIndexInput.FromFasta(input, CollectionSupport.Options('N')), target, SesaRun.Tiny(1) with { WorkDirectory = work }))!;
        Assert.That(e.Message, Does.Contain("'N'").And.Contain("record 2").And.Contain("second").And.Contain("offset 2"));
        Assert.That(File.Exists(target), Is.False);
        Assert.That(Directory.EnumerateFileSystemEntries(dir.Path).Where(p => p.EndsWith(".tmp", StringComparison.Ordinal)), Is.Empty);
        // a letter that no record holds is the separator, whatever the alphabet of the records is
        var built = CollectionSupport.Build(dir, ["ACGT", "GGTT", "AC"], 'N', tag: "ok");
        Assert.That(SesaOracle.FromBytes(built.Container).Sigma, Is.EqualTo(5), "ACGT and the separator letter N");
    }

    [Test]
    public void NoSeparator_IsTheOldBytes_WithAndWithoutTheTable()
    {
        using var dir = new TempDir();
        ContainerCases.AssertSameBytes(dir, "one document", CollectionSupport.Fasta(["ACGTACGT"]), null, true, false, false, true, true);
        ContainerCases.AssertSameBytes(dir, "no table", CollectionSupport.Fasta(["ACGTACGT", "TT"]), null, true, false, false, false, true);
        ContainerCases.AssertSameBytes(dir, "empty input", [], null, true, false, false, true, true);
        ContainerCases.AssertSameBytes(dir, "empty documents", CollectionSupport.Fasta(["", "AC", "", ""]), null, true, false, false, true, false);
    }

    [Test]
    public void OneDocument_WithASeparator_HasTheSectionAndNoSeparatorLetterInTheText()
    {
        using var dir = new TempDir();
        var built = CollectionSupport.Build(dir, ["ACGTTGCA"], '#');
        SesaOracle o = SesaOracle.FromBytes(built.Container);
        Assert.That((o.TextLen, o.Sigma, o.VersionMinor), Is.EqualTo((8L, 4, 2)));
        Assert.That(o.Payload(CollectionSupport.KindCollection), Is.EqualTo(CollectionSupport.SectionPayload('#', 1)));
        using EsaSuffixTree tree = CollectionSupport.Open(built.Target);
        DocumentMap map = DocumentMap.Of(tree)!;
        Assert.That((map.Count, map.Length(0), map.DocumentOf(7)), Is.EqualTo((1L, 8L, 0L)));
    }

    [Test]
    public void EmptyInput_AndARecordlessFasta_HaveNoSection_NoTable_AndTheBytesOfS2()
    {
        using var dir = new TempDir();
        foreach (byte[] fasta in new[] { Array.Empty<byte>(), "\n\n"u8.ToArray(), [0xEF, 0xBB, 0xBF] })
        {
            var built = IngestBuild.FromFasta(dir, fasta, CollectionSupport.Options('#'), SesaRun.Tiny(1), "e" + fasta.Length);
            SesaOracle o = SesaOracle.FromBytes(built.Container);
            Assert.That((o.Find(14), o.Find(16), o.VersionMinor, o.TextLen), Is.EqualTo(((OracleSection?)null, (OracleSection?)null, 0, 0L)));
            var plain = IngestBuild.FromFasta(dir, fasta, CollectionSupport.Options(null), SesaRun.Tiny(1), "p" + fasta.Length);
            Assert.That(built.Container.AsSpan().SequenceEqual(plain.Container), Is.True, "the same bytes as without a separator");
            using EsaSuffixTree tree = CollectionSupport.Open(built.Target);
            Assert.That(DocumentMap.Of(tree), Is.Null);
        }
    }

    [Test]
    public void TheSection_BehindAResumedBuild_IsTheSectionOfAnUninterruptedBuild()
    {
        using var dir = new TempDir();
        string[] docs = ["ACGTACGTAC", "GGT", "", "ACGTTTGA", "C"];
        string input = dir.File("in.fa"), work = dir.Sub("w");
        File.WriteAllBytes(input, CollectionSupport.Fasta(docs));
        Directory.CreateDirectory(work);
        var options = CollectionSupport.Options('#');
        string target = dir.File("resumed.sesa");
        Assert.Throws<IOException>(() => SesaBuilder.Build(IIndexInput.FromFasta(input, options), target, SesaRun.Tiny(3) with { Resume = true, WorkDirectory = work, MeasureRss = false, Hook = p => { if (p == SesaHooks.LcpChildBuilt) throw new IOException("injected"); } }));
        SesaBuilder.Build(IIndexInput.FromFasta(input, options), target, SesaRun.Tiny(3) with { Resume = true, WorkDirectory = work, MeasureRss = false });
        var plain = CollectionSupport.Build(dir, docs, '#', v: 3, tag: "plain");
        Assert.That(File.ReadAllBytes(target).AsSpan().SequenceEqual(plain.Container), Is.True, "a resumed build makes the container of an uninterrupted one, section included");
        // and a resume with another separator is refused by the options binding (the state is of another input)
        string target2 = dir.File("other.sesa");
        string work2 = dir.Sub("w2");
        Directory.CreateDirectory(work2);
        Assert.Throws<IOException>(() => SesaBuilder.Build(IIndexInput.FromFasta(input, options), target2, SesaRun.Tiny(3) with { Resume = true, RefuseOtherInput = true, WorkDirectory = work2, MeasureRss = false, Hook = p => { if (p == SesaHooks.SaBuilt) throw new IOException("injected"); } }));
        var refused = Assert.Throws<SesaResumeRefusedException>(() => SesaBuilder.Build(IIndexInput.FromFasta(input, CollectionSupport.Options('|')), target2, SesaRun.Tiny(3) with { Resume = true, RefuseOtherInput = true, WorkDirectory = work2, MeasureRss = false }))!;
        Assert.That(refused.Message, Does.Contain("--separator"));
    }

    [Test]
    public void Generated80Collections_RoundTrip() => RoundTrip.Run(80, S3Seeds.Default, "default");

    [Test]
    [Category("Exhaustive")]
    [Explicit("Row R7 (d) of S3.6: 10^4 generated collections built from FASTA, opened at every validation level, answers equal to the oracle (4.5 minutes); run with --filter FullyQualifiedName~Generated10000Collections_RoundTrip")]
    public void Generated10000Collections_RoundTrip() => RoundTrip.Run(10_000, S3Seeds.Exhaustive, "exhaustive");
}

/// <summary>R7 (d): the round trip of generated collections: build from FASTA, open at every validation level, the document map equals the oracle, the answers equal the per-document scan.</summary>
internal static class RoundTrip
{
    internal static void Run(int count, ulong seed, string stage)
    {
        using var dir = new TempDir();
        int n = 0;
        long positions = 0, answers = 0;
        foreach (CollectionCase c in S3Cases.CollectionCases(seed, count, 40))
        {
            char sep = n % 5 == 0 ? '|' : n % 7 == 0 ? '*' : CollectionSupport.Sep;
            var built = CollectionSupport.Build(dir, c.Documents, sep, psi: n % 2 == 0, v: n, tag: "r", width: 1 + (n % 31), crlf: n % 3 == 0);
            CollectionLayout layout = CollectionSupport.Layout(c.Documents, sep);
            foreach (EsaValidationLevel level in new[] { EsaValidationLevel.Header, EsaValidationLevel.Sections, EsaValidationLevel.Structure })
            {
                using EsaSuffixTree tree = CollectionSupport.Open(built.Target, level);
                if (level != EsaValidationLevel.Structure) continue;
                DocumentMap map = DocumentMap.Of(tree)!;
                Assert.That((map.Count, map.TextLength, map.Separator), Is.EqualTo(((long)c.Documents.Length, (long)layout.Text.Length, (char?)sep)), $"collection {n}");
                for (long p = 0; p < layout.Text.Length; p++)
                {
                    bool has = CollectionsByDefinition.TryDocumentOf(layout, p, out int d, out long o);
                    Assert.That((map.DocumentOf(p, out long go), go), Is.EqualTo(has ? ((long)d, o) : (-1L, -1L)), $"collection {n} position {p}");
                }

                positions += layout.Text.Length;
                foreach (string pattern in c.Patterns)
                {
                    IReadOnlyList<DocHit> hits = CollectionsByDefinition.Hits(layout, pattern, OracleStrandMode.Forward, null);
                    Assert.That(tree.LongCount(pattern), Is.EqualTo(hits.Count), $"collection {n}: the count of {pattern} is the sum over the documents (no occurrence crosses a border)");
                    var seen = new HashSet<(long, long)>();
                    foreach (int at in tree.FindAllOccurrences(pattern))
                    {
                        long d = map.DocumentOf(at, out long o);
                        Assert.That(d, Is.GreaterThanOrEqualTo(0), $"collection {n}: an occurrence of {pattern} at {at} starts at a separator");
                        Assert.That(o + pattern.Length, Is.LessThanOrEqualTo(map.Length(d)), $"collection {n}: an occurrence of {pattern} crosses the end of document {d}");
                        seen.Add((d, o));
                    }

                    Assert.That(seen, Is.EquivalentTo(hits.Select(h => ((long)h.Document, h.Offset))), $"collection {n}: the occurrences of {pattern}, mapped to (document, offset)");
                    answers++;
                }
            }

            File.Delete(built.Target);
            n++;
        }

        TestContext.Out.WriteLine($"S36-REPORT definition=RoundTrip stage={stage} collections={n} positions={positions} answers={answers} levels=3 differences=0");
        Assert.That(n, Is.EqualTo(count));
    }
}
