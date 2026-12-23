using System.Globalization;
using System.Text;
using System.Text.Json;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.Ingest;

namespace SuffixTree.Esa.Tests.S3.Collections;

/// <summary>
/// Work package S3.6, deliverable A and rows R7 (a), R8, R17: <c>FastaOptions.Separator</c>. The ingest puts exactly one separator letter between two consecutive records (none before the first, none after the last), the record table
/// starts are the positions of the first letters, the alphabet and the counts of the text hold the letter, and a record that holds the letter is refused BY NAME (the letter, the record, its offset in the record, the line and the byte).
/// The text and the starts are compared with the oracle layout of S3.1 (<c>CollectionsByDefinition</c>) and with the independent Python parser of the FASTA grammar (<c>fasta_oracle.py --separator</c>).
/// </summary>
[TestFixture]
public class FastaSeparatorTests
{
    private static readonly int[] Pieces = [1, 2, 3, 7, 64, 1 << 20];

    private static string Latin1(byte[] b) => Encoding.Latin1.GetString(b);

    [Test]
    public void TheSeparator_IsPutBetweenTheRecords_NotBeforeTheFirstNorAfterTheLast_AtEveryPieceSize()
    {
        int cases = 0;
        foreach ((string[] docs, int i) in CollectionSupport.Collections(S3Seeds.Default, 150, 80).Select((d, i) => (d, i)))
        {
            CollectionLayout layout = CollectionSupport.Layout(docs);
            byte[] fasta = CollectionSupport.Fasta(docs, width: 1 + (i % 17), crlf: i % 3 == 0);
            foreach (int piece in Pieces)
            {
                FastaParse p = FastaRun.Parse(fasta, CollectionSupport.Options(CollectionSupport.Sep), piece);
                Assert.That(p.Error, Is.Null, $"case {i}, piece {piece}");
                Assert.That(Latin1(p.Text), Is.EqualTo(layout.Text), $"case {i}, piece {piece}: the text is the documents with one separator between them");
                Assert.That(p.Records.Select(r => r.Start).ToArray(), Is.EqualTo(layout.Starts), $"case {i}, piece {piece}: the start of a record is the position of its first letter");
                Assert.That(p.Records.Count, Is.EqualTo(docs.Length));
                if (layout.Text.Length > 0 && docs.Length > 1) Assert.That(layout.Text.Count(c => c == CollectionSupport.Sep), Is.EqualTo(docs.Length - 1), "r - 1 separators");
                cases++;
            }
        }

        Assert.That(cases, Is.EqualTo(150 * Pieces.Length));
    }

    [Test]
    public void WithoutASeparator_TheReaderGivesWhatItGaveBefore()
    {
        string[] docs = ["ACG", "", "TT", "A"];
        FastaParse p = FastaRun.Parse(CollectionSupport.Fasta(docs), CollectionSupport.Options(null), 5);
        Assert.That(Latin1(p.Text), Is.EqualTo("ACGTTA"));
        Assert.That(p.Records.Select(r => r.Start).ToArray(), Is.EqualTo(new long[] { 0, 3, 3, 5 }));
        Assert.That(new FastaOptions().Separator, Is.Null, "the default is no separator");
    }

    [Test]
    public void EmptyRecords_AreRecords_TwoAdjacentSeparators()
    {
        foreach ((string[] docs, string text, long[] starts) in new (string[], string, long[])[]
        {
            (["", ""], "#", [0, 1]),
            (["", "AC"], "#AC", [0, 1]),
            (["AC", ""], "AC#", [0, 3]),
            (["AC", "", "G"], "AC##G", [0, 3, 4]),
            (["", "", ""], "##", [0, 1, 2]),
            (["AC"], "AC", [0]),
        })
        {
            foreach (int piece in Pieces)
            {
                FastaParse p = FastaRun.Parse(CollectionSupport.Fasta(docs), CollectionSupport.Options('#'), piece);
                Assert.That((Latin1(p.Text), p.Records.Select(r => r.Start).ToArray()), Is.EqualTo((text, starts)), $"[{string.Join("|", docs)}] piece {piece}");
            }
        }
    }

    [Test]
    public void ALastHeaderWithoutItsLineFeed_StillGetsItsSeparator()
    {
        byte[] noLf = Encoding.ASCII.GetBytes(">a\nAC\n>b");
        foreach (int piece in Pieces)
        {
            FastaParse p = FastaRun.Parse(noLf, CollectionSupport.Options('#'), piece);
            Assert.That((Latin1(p.Text), p.Records.Select(r => r.Start).ToArray()), Is.EqualTo(("AC#", new long[] { 0, 3 })), $"piece {piece}");
        }
    }

    [Test]
    public void TheFirstRecordOnly_HasNoSeparator()
    {
        byte[] fasta = CollectionSupport.Fasta(["ACG", "TT", "A"]);
        foreach (int piece in Pieces)
        {
            FastaParse p = FastaRun.Parse(fasta, CollectionSupport.Options('#', records: FastaRecords.First), piece);
            Assert.That((Latin1(p.Text), p.Records.Count), Is.EqualTo(("ACG", 1)), $"piece {piece}");
        }
    }

    [Test]
    public void ARecordThatHoldsTheSeparator_IsRefusedByName()
    {
        // every position of a record, in the first and in a later record, at every piece size: the error names the letter, the record, the offset in it, the line and the byte
        string[] recordsOfLetters = ["ACTTACAC", "TTAACCAT", "AC"];
        foreach (int target in new[] { 0, 1 })
        {
            for (int at = 0; at < recordsOfLetters[target].Length; at++)
            {
                var docs = recordsOfLetters.ToArray();
                docs[target] = docs[target][..at] + 'G' + docs[target][(at + 1)..];
                byte[] fasta = CollectionSupport.Fasta(docs, width: 100);
                string text = Latin1(fasta);
                int byteOffset = text.IndexOf('G', StringComparison.Ordinal);
                int line = text[..byteOffset].Count(c => c == '\n') + 1;
                foreach (int piece in Pieces)
                {
                    InvalidDataException e = Assert.Throws<InvalidDataException>(() => CollectionSupport.ParseOrThrow(fasta, CollectionSupport.Options('G'), piece))!;
                    FastaErrorInfo? info = FastaFailure.Of(e);
                    Assert.That(info, Is.EqualTo(new FastaErrorInfo(FastaError.SeparatorInRecord, line, byteOffset)), $"record {target}, offset {at}, piece {piece}");
                    Assert.That(e.Message, Does.Contain("'G'").And.Contain($"record {target + 1}").And.Contain($"offset {at} of record").And.Contain($"d{target}").And.Contain("separator"), "names the letter, the record (1-based as the other messages of the reader), its name, the offset in it");
                }
            }
        }
    }

    [Test]
    public void TheFirstSeparatorLetterOfARecord_IsTheOneNamed()
    {
        foreach (int piece in Pieces)
        {
            InvalidDataException e = Assert.Throws<InvalidDataException>(() => CollectionSupport.ParseOrThrow(Encoding.ASCII.GetBytes(">x\nACGTGTTG\n"), CollectionSupport.Options('G'), piece))!;
            Assert.That(e.Message, Does.Contain("offset 2 of record 1"), $"piece {piece}: the first of the three letters");
            Assert.That(FastaFailure.Of(e), Is.EqualTo(new FastaErrorInfo(FastaError.SeparatorInRecord, 2, 5)));
        }
    }

    [Test]
    public void TheSeparatorLetter_IsJudgedAfterTheCaseFold_AndFromTheLeft()
    {
        // a lower-case letter that folds to the separator is a record's letter: refused; a lower-case separator is never a record's letter under the fold
        Assert.Throws<InvalidDataException>(() => CollectionSupport.ParseOrThrow(Encoding.ASCII.GetBytes(">a\nacgt\n>b\nAC\n"), CollectionSupport.Options('G'), 3));
        FastaParse folded = FastaRun.Parse(Encoding.ASCII.GetBytes(">a\nacgt\n>b\nAC\n"), CollectionSupport.Options('g'), 3);
        Assert.That((folded.Error, Latin1(folded.Text)), Is.EqualTo(((FastaErrorInfo?)null, "ACGTgAC")));
        // without the fold the lower-case letter is a letter of its own and the lower-case separator is refused
        Assert.Throws<InvalidDataException>(() => CollectionSupport.ParseOrThrow(Encoding.ASCII.GetBytes(">a\nacgt\n>b\nAC\n"), CollectionSupport.Options('g', fold: false), 3));
        // the first error from the left wins: a control byte before the separator letter, the separator letter before a refused N
        FastaErrorInfo? first = FastaRun.Parse(Encoding.ASCII.GetBytes(">a\nAC GT\n"), CollectionSupport.Options('G'), 2).Error;
        Assert.That(first?.Error, Is.EqualTo(FastaError.ControlByte));
        FastaErrorInfo? second = FastaRun.Parse(Encoding.ASCII.GetBytes(">a\nACGNT\n"), new FastaOptions { Separator = 'G', NPolicy = FastaNPolicy.Reject }, 2).Error;
        Assert.That(second?.Error, Is.EqualTo(FastaError.SeparatorInRecord));
        FastaErrorInfo? third = FastaRun.Parse(Encoding.ASCII.GetBytes(">a\nACNGT\n"), new FastaOptions { Separator = 'G', NPolicy = FastaNPolicy.Reject }, 2).Error;
        Assert.That(third?.Error, Is.EqualTo(FastaError.NotNucleotide));
    }

    [Test]
    public void TheSeparator_IsPartOfTheOptionsOfAResumableBuild_OnlyWhenItIsSet()
    {
        string plain = SesaInputBinding.IngestOf(new FastaOptions());
        Assert.That(plain, Is.EqualTo("case_fold=1;n_policy=keep;records=concatenate;record_table=1"), "the state of every build without a separator keeps its bytes");
        string withSeparator = SesaInputBinding.IngestOf(new FastaOptions { Separator = '#' });
        Assert.That(withSeparator, Is.EqualTo(plain + ";separator=35"));
        var was = new SesaInputBinding(SesaInputBinding.FastaKind, 10, new string('0', 64), plain);
        var now = new SesaInputBinding(SesaInputBinding.FastaKind, 10, new string('0', 64), withSeparator);
        Assert.That(was.FirstDifference(now), Does.Contain("--separator").And.Contain("separator=(none)").And.Contain("separator=35"));
        Assert.That(now.FirstDifference(now), Is.Null);
    }

    [Test]
    public void TheOptions_AreValidated_ByName()
    {
        foreach (char bad in new[] { ' ', '\t', '\n', '\r', '\0', '\u007F', '\u0080', 'é', '\u00FF', '€' })
        {
            var e = Assert.Throws<ArgumentOutOfRangeException>(() => IIndexInput.FromFasta("x.fa", new FastaOptions { Separator = bad }))!;
            Assert.That(e.ParamName, Is.EqualTo("options"));
            Assert.That(e.Message, Does.Contain("Separator").And.Contain(((int)bad).ToString("X4", CultureInfo.InvariantCulture)));
        }

        foreach (char good in new[] { '#', '!', '~', 'A', 'a', 'N', '|', '>', ';', '*', '-' }) Assert.That(IIndexInput.FromFasta("x.fa", new FastaOptions { Separator = good }), Is.Not.Null, $"{good}");
        var combination = Assert.Throws<ArgumentException>(() => IIndexInput.FromFasta("x.fa", new FastaOptions { Separator = '#', RecordTable = false }))!;
        Assert.That(combination.Message, Does.Contain("Separator").And.Contain("RecordTable"));
        Assert.Throws<ArgumentException>(() => IIndexInput.FromStream(new MemoryStream(), new FastaOptions { Separator = '#', RecordTable = false }));
        Assert.Throws<ArgumentOutOfRangeException>(() => IIndexInput.FromStream(new MemoryStream(), new FastaOptions { Separator = ' ' }));
        Assert.That(IIndexInput.FromFasta("x.fa", new FastaOptions { RecordTable = false }), Is.Not.Null, "no separator and no table is as before");
    }

    [Test]
    public void TheIngest_EqualsTheIndependentPythonOracle()
    {
        // R17: >= 500 generated FASTA inputs: the oracle's text with its separators, its starts and lengths and its refusals equal the reader's at piece sizes 1, 7 and the whole input
        using var dir = new TempDir();
        var inputs = new List<(string Name, byte[] Data)>();
        int i = 0;
        foreach (string[] docs in CollectionSupport.Collections(S3Seeds.Default, 400, 80))
        {
            string[] mutated = [.. docs];
            if (i % 4 == 3 && mutated.Length > 0 && mutated.Any(d => d.Length > 0))
            {
                int k = Array.FindIndex(mutated, d => d.Length > 0);
                mutated[k] = mutated[k][..(mutated[k].Length / 2)] + "#" + mutated[k][(mutated[k].Length / 2)..]; // a record that holds the separator
            }

            if (i % 7 == 5 && mutated.Length > 0 && mutated.Any(d => d.Length > 0))
            {
                int k = Array.FindIndex(mutated, d => d.Length > 0);
                mutated[k] = mutated[k].ToLowerInvariant(); // the fold
            }

            inputs.Add(($"c{i:D4}.fa", CollectionSupport.Fasta(mutated, width: 3 + (i % 40), crlf: i % 5 == 0)));
            i++;
        }

        // hand-made refusals and shapes: a header with no line feed, empty input, no record, the first record only, BOM, blank lines
        inputs.Add(("h000.fa", Encoding.ASCII.GetBytes(">a\nAC\n>b")));
        inputs.Add(("h001.fa", []));
        inputs.Add(("h002.fa", Encoding.ASCII.GetBytes("\n\n")));
        inputs.Add(("h003.fa", [0xEF, 0xBB, 0xBF, .. Encoding.ASCII.GetBytes(">a\nA\n\n>b\n\nC\n")]));
        inputs.Add(("h004.fa", Encoding.ASCII.GetBytes(">a\n#\n")));
        inputs.Add(("h005.fa", Encoding.ASCII.GetBytes(">#a\nAC\n>b\nGT\n")));
        foreach ((string name, byte[] data) in inputs) File.WriteAllBytes(dir.File(name), data);
        Assert.That(inputs.Count, Is.GreaterThanOrEqualTo(406));

        foreach ((string label, string[] flags, FastaOptions options) in new (string, string[], FastaOptions)[]
        {
            ("separator", ["--separator", "#"], CollectionSupport.Options('#')),
            ("separator, first record", ["--separator", "#", "--records", "first"], CollectionSupport.Options('#', records: FastaRecords.First)),
            ("separator N", ["--separator", "N", "--n-policy", "keep"], CollectionSupport.Options('N')),
            ("no separator", [], CollectionSupport.Options(null)),
        })
        {
            (int exit, string output, string error) = CollectionSupport.Python([Path.Combine(CollectionSupport.AnalysisDirectory(), "oracle_batch.py"), dir.Path, .. flags]);
            Assert.That(exit, Is.EqualTo(0), error);
            Dictionary<string, JsonElement> rows = output.Split('\n', StringSplitOptions.RemoveEmptyEntries).Select(l => JsonDocument.Parse(l).RootElement).ToDictionary(r => r.GetProperty("f").GetString()!);
            Assert.That(rows.Count, Is.EqualTo(inputs.Count), label);
            int refused = 0;
            foreach ((string name, byte[] data) in inputs)
            {
                JsonElement row = rows[name];
                foreach (int piece in new[] { 1, 7, 1 << 20 })
                {
                    FastaParse p = FastaRun.Parse(data, options, piece);
                    if (!row.GetProperty("ok").GetBoolean())
                    {
                        Assert.That(p.Error, Is.Not.Null, $"{label} {name} piece {piece}: the oracle refuses and the reader does not");
                        Assert.That(p.Error!.Value.Line, Is.EqualTo(row.GetProperty("line").GetInt64()), $"{label} {name} piece {piece}: line");
                        Assert.That(p.Error.Value.Offset, Is.EqualTo(row.GetProperty("offset").GetInt64()), $"{label} {name} piece {piece}: byte offset");
                        Assert.That(KindOf(p.Error.Value.Error), Is.EqualTo(row.GetProperty("kind").GetString()), $"{label} {name} piece {piece}: kind");
                        if (piece == 1) refused++;
                        continue;
                    }

                    Assert.That(p.Error, Is.Null, $"{label} {name} piece {piece}");
                    Assert.That(Convert.ToHexStringLower(p.Text), Is.EqualTo(row.GetProperty("text").GetString()), $"{label} {name} piece {piece}: the cleaned text with its separators");
                    JsonElement[] rec = [.. row.GetProperty("records").EnumerateArray()];
                    Assert.That(p.Records.Count, Is.EqualTo(rec.Length), $"{label} {name} piece {piece}: records");
                    for (int k = 0; k < rec.Length; k++)
                    {
                        Assert.That(Convert.ToHexStringLower(p.Records[k].Name), Is.EqualTo(rec[k][0].GetString()), $"{label} {name} record {k}: name");
                        Assert.That(p.Records[k].Start, Is.EqualTo(rec[k][1].GetInt64()), $"{label} {name} record {k}: start");
                    }
                }
            }

            TestContext.Out.WriteLine($"S36-ORACLE {label}: inputs={inputs.Count} refused={refused} pieces=3 differences=0");
        }
    }

    private static string KindOf(FastaError e) => e switch
    {
        FastaError.LoneCr => "lone-cr",
        FastaError.Comment => "comment",
        FastaError.SequenceBeforeHeader => "sequence-before-header",
        FastaError.ControlByte => "control-byte",
        FastaError.NotNucleotide => "not-nucleotide",
        FastaError.NameNotUtf8 => "name-not-utf8",
        FastaError.NameTooLong => "name-too-long",
        FastaError.SeparatorInRecord => "separator-in-record",
        _ => e.ToString(),
    };

    [Test]
    public void TheStreamInput_GivesTheContainerOfTheFile()
    {
        using var dir = new TempDir();
        string[] docs = ["ACGTAC", "", "GGT", "A"];
        byte[] fasta = CollectionSupport.Fasta(docs);
        IngestBuild.Built file = IngestBuild.FromFasta(dir, fasta, CollectionSupport.Options('#'), SesaRun.Tiny(2), "f");
        IngestBuild.Built stream = IngestBuild.FromInput(dir, IIndexInput.FromStream(new MemoryStream(fasta), CollectionSupport.Options('#')), SesaRun.Tiny(2), "s");
        Assert.That(stream.Container.AsSpan().SequenceEqual(file.Container), Is.True, "a stream input makes the same container, COLLECTION section included");
        Assert.That(SesaOracle.FromBytes(stream.Container).Find(CollectionSupport.KindCollection), Is.Not.Null);
    }
}
