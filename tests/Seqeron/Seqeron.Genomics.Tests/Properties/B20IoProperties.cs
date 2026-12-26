using System.Globalization;
using System.Text;
using FsCheck;
using FsCheck.Fluent;
using Seqeron.Genomics.IO;
using BigBedWriteOptions = Seqeron.Genomics.IO.BigBedWriteOptions; // the bedToBigBed options; Seqeron.Genomics.Infrastructure has the Biopython alignment writer ones

namespace Seqeron.Genomics.Tests.Properties;

/// <summary>
/// Round-trip properties of the B20 writers and their readers, and region queries through the written indexes
/// against a brute-force filter. Each case is derived from an FsCheck-generated seed.
/// </summary>
[TestFixture]
[Category("Property")]
[Category("IO")]
public class B20IoProperties
{
    private string _directory = null!;

    [OneTimeSetUp]
    public void CreateDirectory() => _directory = Directory.CreateTempSubdirectory("seqeron-prop-").FullName;

    [OneTimeTearDown]
    public void RemoveDirectory() => Directory.Delete(_directory, recursive: true);

    private string File_(string name) => Path.Combine(_directory, name);

    private static Property ForSeeds(Func<Random, bool> property) =>
        Prop.ForAll(Gen.Choose(0, int.MaxValue - 1).ToArbitrary(), seed => property(new Random(seed)));

    private static string Text(Random random, string alphabet, int min, int max) =>
        new(Enumerable.Range(0, random.Next(min, max + 1)).Select(_ => alphabet[random.Next(alphabet.Length)]).ToArray());

    // Sorted 0-based half-open intervals on two sequences; long ones exercise the upper bins.
    private static List<(string Chrom, long Start, long End, string Name)> Intervals(Random random, long span)
    {
        var result = new List<(string, long, long, string)>();
        foreach (var chrom in new[] { "chr1", "chr2" })
        {
            var starts = Enumerable.Range(0, random.Next(1, 120)).Select(_ => random.NextInt64(span)).Order().ToList();
            foreach (var start in starts)
            {
                long length = random.Next(10) == 0 ? random.NextInt64(1, span / 4) : random.Next(1, 3000);
                result.Add((chrom, start, start + length, "i" + result.Count.ToString(CultureInfo.InvariantCulture)));
            }
        }

        return result;
    }

    private static (long Start, long End) Region(Random random, long span)
    {
        long start = random.NextInt64(span) + 1;
        return (start, start + random.NextInt64(random.Next(2) == 0 ? 5000 : span / 2));
    }

    // ── BGZF ─────────────────────────────────────────────────────────────────────────────

    [FsCheck.NUnit.Property(MaxTest = 40)]
    public Property Bgzf_RoundTrips_AndVirtualPositionsSeek() => ForSeeds(random =>
    {
        var data = new byte[random.Next(0, 200_000)];
        random.NextBytes(data);
        var output = new MemoryStream();
        var marks = new List<(long Virtual, int At)>();
        using (var writer = new BgzfWriter(output, leaveOpen: true))
        {
            for (int at = 0; at < data.Length;)
            {
                int n = Math.Min(data.Length - at, random.Next(1, 40_000));
                if (random.Next(2) == 0)
                    writer.FlushBlockIfNeeded(n);
                marks.Add((writer.VirtualPosition, at));
                writer.Write(data, at, n);
                at += n;
            }
        }

        using var reader = new BgzfReader(new MemoryStream(output.ToArray()));
        var all = new MemoryStream();
        reader.CopyTo(all);
        if (!all.ToArray().AsSpan().SequenceEqual(data))
            return false;
        foreach (var (position, at) in marks.OrderBy(_ => random.Next()).Take(5))
        {
            reader.SeekVirtual(position);
            var tail = new MemoryStream();
            reader.CopyTo(tail);
            if (!tail.ToArray().AsSpan().SequenceEqual(data.AsSpan(at)))
                return false;
        }

        return true;
    });

    // ── tabix / CSI ──────────────────────────────────────────────────────────────────────

    [FsCheck.NUnit.Property(MaxTest = 40)]
    public Property TabixAndCsi_Queries_EqualBruteForce() => ForSeeds(random =>
    {
        const long span = 3_000_000;
        var intervals = Intervals(random, span);
        var path = File_(Guid.NewGuid().ToString("N") + ".bed.gz");
        using (var writer = BgzfWriter.Create(path))
        {
            foreach (var i in intervals)
                writer.Write(Encoding.ASCII.GetBytes(string.Create(CultureInfo.InvariantCulture, $"{i.Chrom}\t{i.Start}\t{i.End}\t{i.Name}\n")));
        }

        bool csi = random.Next(2) == 0;
        var index = TabixIndexWriter.Build(path, TabixConfig.Bed, csi, csi ? random.Next(8, 18) : 14, File_(Guid.NewGuid().ToString("N") + ".idx"));
        using var reader = TabixReader.Open(path, index);
        for (int q = 0; q < 10; q++)
        {
            var (start, end) = Region(random, span);
            string chrom = q % 2 == 0 ? "chr1" : "chr2";
            var expected = intervals.Where(i => i.Chrom == chrom && i.Start < end && i.End >= start).Select(i => i.Name);
            if (!reader.Query(chrom, start, end).Select(l => l.Split('\t')[3]).SequenceEqual(expected))
                return false;
        }

        return true;
    });

    // ── VCF / BCF ────────────────────────────────────────────────────────────────────────

    private const string VcfHead =
        "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=3000000>\n##contig=<ID=chr2,length=3000000>\n" +
        "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n##INFO=<ID=AF,Number=A,Type=Float,Description=\"a\">\n" +
        "##INFO=<ID=DB,Number=0,Type=Flag,Description=\"f\">\n##INFO=<ID=NS,Number=.,Type=String,Description=\"s\">\n" +
        "##FILTER=<ID=q10,Description=\"l\">\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n" +
        "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"a\">\n##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">\n" +
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n";

    private static string VcfText(Random random)
    {
        var text = new StringBuilder(VcfHead);
        foreach (var chrom in new[] { "chr1", "chr2" })
        {
            foreach (var pos in Enumerable.Range(0, random.Next(0, 40)).Select(_ => random.Next(1, 2_000_000)).Order().ToList())
            {
                var reference = Text(random, "ACGTN", 1, random.Next(10) == 0 ? 300 : 4);
                int alts = random.Next(0, 4);
                var alt = alts == 0 ? "." : string.Join(',', Enumerable.Range(0, alts).Select(_ => Text(random, "ACGT", 1, 5)));
                var info = new List<string>();
                if (random.Next(2) == 0) info.Add("DP=" + Integer(random));
                if (alts > 0 && random.Next(2) == 0)
                    info.Add("AF=" + string.Join(',', Enumerable.Range(0, alts).Select(_ => random.Next(4) == 0 ? "." : (random.Next(0, 9) * 0.125).ToString(CultureInfo.InvariantCulture))));
                if (random.Next(3) == 0) info.Add("DB");
                if (random.Next(3) == 0) info.Add("NS=" + Text(random, "abcXYZ_", 1, 20));
                string Gt() => string.Join(random.Next(2) == 0 ? "/" : "|",
                    Enumerable.Range(0, random.Next(1, 4)).Select(_ => random.Next(5) == 0 ? "." : random.Next(alts + 1).ToString(CultureInfo.InvariantCulture)));
                string Sample() => $"{Gt()}:{string.Join(',', Enumerable.Range(0, alts + 1).Select(_ => Integer(random)))}:{Integer(random)}";
                text.Append(chrom).Append('\t').Append(pos).Append('\t').Append(random.Next(2) == 0 ? "." : "rs" + pos)
                    .Append('\t').Append(reference).Append('\t').Append(alt)
                    .Append('\t').Append(random.Next(3) == 0 ? "." : (random.Next(0, 4000) * 0.25).ToString(CultureInfo.InvariantCulture))
                    .Append('\t').Append(random.Next(3) switch { 0 => ".", 1 => "PASS", _ => "q10" })
                    .Append('\t').Append(info.Count == 0 ? "." : string.Join(';', info))
                    .Append("\tGT:AD:GQ\t").Append(Sample()).Append('\t').Append(Sample()).Append('\n');
            }
        }

        return text.ToString();
    }

    // Values crossing the int8 / int16 / int32 widths of BCF, and the missing value.
    private static string Integer(Random random) => random.Next(5) switch
    {
        0 => ".",
        1 => random.Next(-120, 128).ToString(CultureInfo.InvariantCulture),
        2 => random.Next(-32000, 32768).ToString(CultureInfo.InvariantCulture),
        3 => random.Next(-2_000_000_000, 2_000_000_000).ToString(CultureInfo.InvariantCulture),
        _ => new[] { -121, -120, 127, 128, -32761, -32760, 32767, 32768 }[random.Next(8)].ToString(CultureInfo.InvariantCulture),
    };

    private static string Written(VcfParser.VcfHeader header, IEnumerable<VcfParser.VcfRecord> records)
    {
        var writer = new StringWriter { NewLine = "\n" };
        VcfParser.WriteToStream(writer, records, header);
        return writer.ToString();
    }

    private static string DataLines(string vcf) =>
        string.Join('\n', vcf.Split('\n').Where(l => l.Length > 0 && l[0] != '#'));

    [FsCheck.NUnit.Property(MaxTest = 60)]
    public Property Vcf_Write_IsAFixedPointOfParse() => ForSeeds(random =>
    {
        var text = VcfText(random);
        var (header, records) = VcfParser.ParseWithHeader(text);
        var list = records.ToList();
        var once = Written(header, list);
        var (header2, records2) = VcfParser.ParseWithHeader(once);
        var again = records2.ToList();
        return again.Count == list.Count && Written(header2, again) == once && VcfParser.Validate(once).SequenceEqual(VcfParser.Validate(text));
    });

    [FsCheck.NUnit.Property(MaxTest = 40)]
    public Property Bcf_RoundTripsRecords_AndIndexedQueriesEqualBruteForce() => ForSeeds(random =>
    {
        var (header, records) = VcfParser.ParseWithHeader(VcfText(random));
        var list = records.ToList();
        var path = File_(Guid.NewGuid().ToString("N") + ".bcf");
        BcfWriter.WriteToFile(path, list, header);
        var (header2, read) = VcfParser.ParseFileWithHeader(path);
        var back = read.ToList();
        if (DataLines(Written(header2, back)) != DataLines(Written(header, list)))
            return false;

        TabixIndexWriter.BuildBcf(path, random.Next(10, 16));
        using var indexed = IndexedVcfReader.Open(path);
        for (int q = 0; q < 6; q++)
        {
            var (start, end) = Region(random, 2_000_000);
            string chrom = q % 2 == 0 ? "chr1" : "chr2";
            var expected = list.Where(r => r.Chrom == chrom && r.Pos <= end && VcfParser.GetRecordEnd(r) >= start).Select(r => r.Pos);
            if (!indexed.Query(chrom, start, end).Select(r => r.Pos).SequenceEqual(expected))
                return false;
        }

        return true;
    });

    // ── bigBed ───────────────────────────────────────────────────────────────────────────

    [FsCheck.NUnit.Property(MaxTest = 40)]
    public Property BigBed_RoundTrips_AndQueriesEqualBruteForce() => ForSeeds(random =>
    {
        const long span = 1_000_000;
        var items = Intervals(random, span).Select(i => new BigBedItem(i.Chrom, i.Start, i.End, $"{i.Name}\t{random.Next(1001)}\t+")).ToList();
        var sizes = new Dictionary<string, long> { ["chr1"] = 2 * span, ["chr2"] = 2 * span };
        var output = new MemoryStream();
        BigBedWriter.Write(output, items, sizes, new BigBedWriteOptions
        {
            Compress = random.Next(2) == 0,
            BlockSize = random.Next(2, 20),
            ItemsPerSlot = random.Next(1, 40),
            ExtraIndexFields = ["name"],
        });
        output.Position = 0;
        using var reader = new BigBedReader(output);
        static IEnumerable<BigBedItem> Ordered(IEnumerable<BigBedItem> source) =>
            source.OrderBy(i => i.Chrom, StringComparer.Ordinal).ThenBy(i => i.Start).ThenBy(i => i.End).ThenBy(i => i.Rest, StringComparer.Ordinal);
        if (!Ordered(reader.ReadItems()).SequenceEqual(Ordered(items)))
            return false;
        for (int q = 0; q < 8; q++)
        {
            var (start, end) = Region(random, span);
            string chrom = q % 2 == 0 ? "chr1" : "chr2";
            var expected = items.Where(i => i.Chrom == chrom && i.Start < end && i.End > start);
            if (!Ordered(reader.Query(chrom, start, end)).SequenceEqual(Ordered(expected)))
                return false;
        }

        var wanted = items[random.Next(items.Count)];
        return reader.QueryByName(wanted.RestFields[0]).SequenceEqual([wanted]);
    });

    // ── GFF3 / GTF ───────────────────────────────────────────────────────────────────────

    // Characters that GFF3 must percent-encode somewhere, plus plain ones.
    private const string Awkward = "ab C;=&,%\t01_.-:|é";

    [FsCheck.NUnit.Property(MaxTest = 200)]
    public Property Gff3_RoundTripsReservedCharacters() => ForSeeds(random =>
    {
        int start = random.Next(1, 100000);
        var attributes = new Dictionary<string, string> { ["ID"] = "x" + Text(random, "abc;=%,& ", 0, 8) + "y" };
        for (int i = 0; i < random.Next(0, 4); i++)
            attributes["a" + i] = "v" + Text(random, Awkward, 0, 10) + "v";
        var record = new GffParser.GffRecord(
            "s" + Text(random, Awkward, 0, 6), "src" + Text(random, "ab;=% ", 0, 4), "gene", start, start + random.Next(0, 500),
            random.Next(2) == 0 ? null : random.Next(-400, 400) * 0.25, "+-.?"[random.Next(4)],
            random.Next(2) == 0 ? null : random.Next(3), attributes);
        var writer = new StringWriter();
        GffParser.WriteToStream(writer, [record]);
        var back = GffParser.Parse(writer.ToString()).Single();
        return back.Seqid == record.Seqid && back.Source == record.Source && back.Type == record.Type
            && back.Start == record.Start && back.End == record.End && back.Score == record.Score
            && back.Strand == record.Strand && back.Phase == record.Phase
            && record.Attributes.All(a => back.Attributes.TryGetValue(a.Key, out var v) && v == a.Value)
            && back.Attributes.Count == record.Attributes.Count;
    });

    [FsCheck.NUnit.Property(MaxTest = 200)]
    public Property Gtf_WrittenTextIsAFixedPoint() => ForSeeds(random =>
    {
        int start = random.Next(1, 100000);
        var record = new GffParser.GffRecord("chr1", "src", "exon", start, start + random.Next(0, 500),
            null, "+-."[random.Next(3)], null,
            new Dictionary<string, string> { ["gene_id"] = "g " + Text(random, "ab_.:-", 0, 6), ["transcript_id"] = "t" + Text(random, "ab_.", 0, 6) });
        var writer = new StringWriter();
        GffParser.WriteToStream(writer, [record], GffParser.GffFormat.GTF);
        var back = GffParser.Parse(writer.ToString(), GffParser.GffFormat.GTF).Single();
        var second = new StringWriter();
        GffParser.WriteToStream(second, [back], GffParser.GffFormat.GTF);
        return second.ToString() == writer.ToString() && back.Start == record.Start && back.End == record.End
            && back.Attributes["gene_id"] == record.Attributes["gene_id"] && back.Attributes["transcript_id"] == record.Attributes["transcript_id"];
    });

    // ── BED ──────────────────────────────────────────────────────────────────────────────

    [FsCheck.NUnit.Property(MaxTest = 200)]
    public Property Bed12_RoundTrips() => ForSeeds(random =>
    {
        long start = random.Next(2) == 0 ? random.Next(0, 1_000_000) : random.NextInt64(1L << 31, 1L << 40);
        int blocks = random.Next(1, 6);
        var sizes = Enumerable.Range(0, blocks).Select(_ => (long)random.Next(1, 100)).ToArray();
        var starts = new long[blocks];
        for (int i = 1; i < blocks; i++)
            starts[i] = starts[i - 1] + sizes[i - 1] + random.Next(0, 50);
        long end = start + starts[^1] + sizes[^1];
        var record = new BedParser.BedRecord("chr" + random.Next(1, 23), start, end, "n" + Text(random, "ab_.;-", 0, 6),
            random.Next(1001), "+-."[random.Next(3)], start + random.Next(0, (int)(end - start)), end, "255,0,0",
            blocks, sizes, starts);
        var writer = new StringWriter();
        BedParser.WriteToStream(writer, [record], BedParser.BedFormat.BED12);
        var back = BedParser.Parse(writer.ToString()).Single();
        var second = new StringWriter();
        BedParser.WriteToStream(second, [back], BedParser.BedFormat.BED12);
        return second.ToString() == writer.ToString() && back.ChromStart == start && back.ChromEnd == end
            && back.BlockSizes!.SequenceEqual(sizes) && back.BlockStarts!.SequenceEqual(starts);
    });

    // ── FASTQ / FASTA ────────────────────────────────────────────────────────────────────

    [FsCheck.NUnit.Property(MaxTest = 100)]
    public Property Fastq_RoundTrips_InEveryEncoding() => ForSeeds(random =>
    {
        var encoding = new[] { QualityEncoding.Phred33, QualityEncoding.Phred64, QualityEncoding.Solexa64 }[random.Next(3)];
        var (low, high) = encoding switch
        {
            QualityEncoding.Phred33 => (33, 126),
            QualityEncoding.Phred64 => (64, 126),
            _ => (59, 126),
        };
        var records = Enumerable.Range(0, random.Next(1, 6)).Select(i =>
        {
            int length = random.Next(1, 60);
            var quality = new string(Enumerable.Range(0, length).Select(_ => (char)random.Next(low, high + 1)).ToArray());
            return FastqRecord.FromQualityString("r" + i, random.Next(2) == 0 ? "" : "d @+ x", Text(random, "ACGTNacgt", length, length), quality, encoding);
        }).ToList();
        var writer = new StringWriter();
        FastqParser.WriteToStream(writer, records);
        var back = FastqParser.Parse(writer.ToString(), encoding).ToList();
        return back.Count == records.Count && back.Zip(records).All(p =>
            p.First.Id == p.Second.Id && p.First.Description == p.Second.Description && p.First.Sequence == p.Second.Sequence
            && p.First.QualityString == p.Second.QualityString && p.First.QualityScores.SequenceEqual(p.Second.QualityScores));
    });

    [FsCheck.NUnit.Property(MaxTest = 150)]
    public Property QualityStrings_SurviveEncodingConversion() => ForSeeds(random =>
    {
        // Phred 0..62 fits every Phred encoding; conversion there and back is the identity (Cock et al. 2010).
        var scores = Enumerable.Range(0, random.Next(1, 80)).Select(_ => random.Next(0, 63)).ToArray();
        var phred33 = QualityScoreAnalyzer.ToQualityString(scores);
        var phred64 = QualityScoreAnalyzer.ConvertEncoding(phred33, QualityEncoding.Phred33, QualityEncoding.Phred64);
        if (QualityScoreAnalyzer.ConvertEncoding(phred64, QualityEncoding.Phred64, QualityEncoding.Phred33) != phred33)
            return false;
        // Solexa resolves low scores coarsely, but from Phred 10 up the rounded mapping is one-to-one.
        var high = scores.Select(q => Math.Max(q, 10)).ToArray();
        var solexa = QualityScoreAnalyzer.ToQualityString(high, QualityEncoding.Solexa64);
        return QualityScoreAnalyzer.ParseQualityString(solexa, QualityEncoding.Solexa64).SequenceEqual(high)
            && QualityScoreAnalyzer.ParseQualityString(phred64, QualityEncoding.Phred64).SequenceEqual(scores);
    });

    [FsCheck.NUnit.Property(MaxTest = 100)]
    public Property FastaRecords_RoundTripWithCaseAndAlphabet() => ForSeeds(random =>
    {
        var alphabet = new[] { SequenceAlphabet.IupacNucleotide, SequenceAlphabet.Rna, SequenceAlphabet.Protein }[random.Next(3)];
        var letters = alphabet switch
        {
            SequenceAlphabet.IupacNucleotide => "ACGTRYSWKMBDHVNacgtn",
            SequenceAlphabet.Rna => "ACGUacgu",
            _ => "ACDEFGHIKLMNPQRSTVWYacd",
        };
        var records = Enumerable.Range(0, random.Next(1, 6)).Select(i =>
            new FastaRecord("id" + i, random.Next(2) == 0 ? null : "some > desc", Text(random, letters, 0, 200), alphabet)).ToList();
        var text = FastaParser.ToFasta(records, random.Next(0, 90));
        var back = FastaParser.Parse(text, new FastaReadOptions { Alphabet = alphabet, PreserveCase = true }).ToList();
        return back.Count == records.Count && back.Zip(records).All(p =>
            p.First.Id == p.Second.Id && p.First.Description == p.Second.Description && p.First.Sequence == p.Second.Sequence);
    });

    // ── locations, CIGAR, GenBank / EMBL ─────────────────────────────────────────────────

    // A random location with the segments it denotes, in biological order (INSDC FT 3.4: complement reverses).
    private static (string Text, List<FeatureLocationHelper.LocationSegment> Segments) Location(Random random, int length)
    {
        (string, FeatureLocationHelper.LocationSegment) Span()
        {
            int start = random.Next(1, length - 1), end = random.Next(start + 1, length + 1);
            bool before = random.Next(5) == 0, after = random.Next(5) == 0;
            return (string.Create(CultureInfo.InvariantCulture, $"{(before ? "<" : "")}{start}..{(after ? ">" : "")}{end}"),
                new(start, end, false, IsStartBefore: before, IsEndAfter: after));
        }

        var parts = Enumerable.Range(0, random.Next(1, 5)).Select(_ =>
        {
            var (text, segment) = Span();
            return random.Next(3) == 0 ? ($"complement({text})", segment with { IsComplement = true }) : (text, segment);
        }).ToList();
        if (parts.Count == 1)
            return (parts[0].Item1, [parts[0].Item2]);
        var joined = $"join({string.Join(',', parts.Select(p => p.Item1))})";
        var segments = parts.Select(p => p.Item2).ToList();
        if (segments.All(s => !s.IsComplement) && random.Next(2) == 0)
        {
            segments.Reverse();
            return ($"complement({joined})", segments.Select(s => s with { IsComplement = true }).ToList());
        }

        return (joined, segments);
    }

    [FsCheck.NUnit.Property(MaxTest = 300)]
    public Property Location_ParsesToItsSegments_AndExtracts() => ForSeeds(random =>
    {
        var sequence = Text(random, "ACGT", 30, 120);
        var (text, expected) = Location(random, sequence.Length);
        if (!FeatureLocationHelper.TryParseLocation(text, out var segments) || !segments.SequenceEqual(expected))
            return false;
        var pieces = expected.Select(s =>
        {
            var piece = sequence.Substring(s.Start - 1, s.End - s.Start + 1);
            return s.IsComplement ? DnaSequence.GetReverseComplementString(piece) : piece;
        });
        return FeatureLocationHelper.ExtractSequence(sequence, GenBankParser.ParseLocation(text)) == string.Concat(pieces)
            && FeatureLocationHelper.ExtractSequence(sequence, EmblParser.ParseLocation(text)) == string.Concat(pieces);
    });

    [FsCheck.NUnit.Property(MaxTest = 200)]
    public Property Cigar_FormatParse_RoundTripsAndSumsLengths() => ForSeeds(random =>
    {
        var operations = Enumerable.Range(0, random.Next(1, 30))
            .Select(_ => new CigarOperation(random.Next(8) == 0 ? Cigar.MaxOperationLength : random.Next(0, 1000), "MIDNSHP=X"[random.Next(9)]))
            .ToList();
        var parsed = Cigar.Parse(string.Concat(operations));
        return parsed.SequenceEqual(operations)
            && Cigar.QueryLength(parsed) == operations.Where(o => "MIS=X".Contains(o.Operation)).Sum(o => (long)o.Length)
            && Cigar.ReferenceLength(parsed) == operations.Where(o => "MDN=X".Contains(o.Operation)).Sum(o => (long)o.Length);
    });

    [FsCheck.NUnit.Property(MaxTest = 80)]
    public Property GenBankWriter_OfAConvertedEmblRecord_RoundTrips() => ForSeeds(random =>
    {
        var sequence = Text(random, "acgt", 30, 400);
        var features = new StringBuilder();
        var locations = new List<string>();
        for (int i = 0; i < random.Next(1, 5); i++)
        {
            var (location, _) = Location(random, sequence.Length);
            locations.Add(location);
            int at = 0;
            while (at < location.Length)
            {
                // Wrap after a comma, as the flat files do.
                int take = location.Length - at <= 59 ? location.Length - at : location.LastIndexOf(',', at + 58, 59) - at + 1;
                features.Append(at == 0 ? "FT   misc_feature    " : "FT                   ").Append(location, at, take).Append('\n');
                at += take;
            }

            features.Append("FT                   /note=\"n").Append(i).Append(" \"\"q\"\" x\"\n");
        }

        var embl = $"ID   X1; SV 1; linear; genomic DNA; STD; PRO; {sequence.Length} BP.\nXX\nAC   X1;\nXX\nDE   d\nXX\n" +
                   "FH   Key             Location/Qualifiers\n" + features +
                   $"XX\nSQ   Sequence {sequence.Length} BP;\n     {sequence}\n//\n";
        var converted = EmblParser.ToGenBank(EmblParser.Parse(embl).Single());
        var back = GenBankParser.Parse(GenBankParser.ToGenBankString(converted)).Single();
        return back.Sequence.Equals(sequence, StringComparison.OrdinalIgnoreCase)
            && back.Accession == "X1"
            && back.Features.Select(f => f.Location.RawLocation).SequenceEqual(locations)
            && back.Features.Select(f => f.Qualifiers["note"]).SequenceEqual(converted.Features.Select(f => f.Qualifiers["note"]));
    });
}
