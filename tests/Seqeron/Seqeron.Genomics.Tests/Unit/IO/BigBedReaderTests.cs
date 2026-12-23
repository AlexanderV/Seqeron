using System.Buffers.Binary;
using System.IO.Compression;
using System.Text;
using Seqeron.Genomics.IO;
using Throws = NUnit.Framework.Throws;

namespace Seqeron.Genomics.Tests.Unit.IO;

/// <summary>
/// bigBed reading (audit A1-21a). The fixtures were written by UCSC <c>bedToBigBed</c> v2.10
/// (<c>-type=bed12+2 -as=t.as -tab -blockSize=2 -itemsPerSlot=1</c>, which gives multi-level chromosome and R-tree
/// indexes) and every expected item and region result is the output of UCSC <c>bigBedToBed</c> on the same file.
/// </summary>
[TestFixture]
[Category("IO")]
public class BigBedReaderTests
{
    /// <summary>zlib-compressed, little-endian file (gzip + base64).</summary>
    private const string Compressed =
        "H4sIAAAAAAAC/91Xe0xbVRg/bemlva04t8R1GM3d5e0jFNYYHk4eZXPwR90EDYagLaXQC6W36W2BbIsBBAaGmCnLMrFDskUmbiPN" +
        "dEoMuo7HQByI2f4gBAcjZHNjyjIMxLgsntN7b3v7gMS4vzxJ+53vfL/vcb7zOwe6/KD9SAQQg1EJ8I6sCFZWSFkZBZRALWLnpRwm" +
        "H35auHkxuSJH8hHG6ttkrNS3DyYgyVoBOIGD/8VwGMosJqLO9nKRiXHgZO6evJRUwmZxMoSjjiaMTsZB1xBG2uKssTIkTsCR6P1m" +
        "HHbKWkkYzXa6JpNgB6lFGs3QNSYW6qSsDhZS6DDYHV4c6Z0G2/dYy7koJJySwhRWQ42Jz0CQOkNAcMZI2/1WGBzprN1oNthLUkpR" +
        "GAMfHSZHiiCAw0wZqwXVFSEd+gTW6EUJamRRpoBIdhNjsteafBgtbaGddhaA7GUW2litpZ1WB1dLLlqAvYUrPlSJH1XKehRSB01M" +
        "pg/OIDU83N9oiOfhXjWwn7RD2E+oseZy2omoUGuwOH128i2ksfYkHMxPdmX6qXM/i5tkw4+8cnIyB8pXkMz+j6T8qGOiXgwlurPo" +
        "/klCEGIAd5sCJNzthkoq2MkpIt6KRk+ryKt473zbNmQVsXCUACRW/xEQl7v1oN5l1Ov1C+LF5A6l8k6r63gF5pp17cVc8U9jrr29" +
        "vRlYRnbXtWlP9pisLb3xWNzRgvOJSQVFtiXN9V0mADIH8HU2xL7GxauDZTqJbrdOK5GosY9dWAYxQo0AUN0vTWMxaSPjnumhq56j" +
        "1hFqou8nqqzKQ1F6D+WhZGXLNvGBFl3cmf4UCejsxH5hPcyGCv0MNnLniusWLOs4huktHmqcquoZlue96YpXAue30lEILW8AMcTU" +
        "gmbp+i0N0Gp1hZJndcTzSxpY4i6dpBciykDTgOJTlebCfJypl4mOVqlsd+3Rz3jAGXkTLCCiqMdIfTksj93pAeP5ixojABl9UbkL" +
        "58yxYkG70MC9x8L2lH9tRYID4zFofANPdCIIw/s+kob3+RMCUwUJh0T+WLW+dVFIvO+wzckmCpPnNY5KWgGuXCA/4OyxQTH4mpph" +
        "Tf0cJlUQo1nir3mBs78giCEC/p4gPwXXC1K4p3emL/B7e4mzp3N2mZC60poOZfUnjcpW7BBx0+PZf3PI1jMsBa9mS5O81GiIMmBY" +
        "jPrs5eeadruyVSDhmsTgYwQZvbbSvv/gzz96pvVPDlV9tnQ4RwW6O/EXEUKvbzPPXKocPuUcI4/dYFLVmpn33bMJ6e9uwcDFrxRb" +
        "WcyM2/xryoenmeS8xO9vl+vN7kjDxdftPxBK8PVd/C8Ws5CWsZ47tNpd8lTBSvoOVfS9nOLfO13JMglwx+ELLGZf/Q2mOrJyslP2" +
        "+bpLqXxijTi3lj+1vVnkLsHHuFSX315tzon5++SRuUM6DG54y3sPDiBIF6kQ8WSVbUBW/k98OLKimftU/5U6md+CdN73rCzUh39p" +
        "5mWhh4Z8Y+R+H2E8/e2O2Uq53wfpvjzy8GRFz5s4MpiMfonqiOfsOwREE9ZU3HBpMCsylGhona/PEBlKeGHtstGT0y1BGH6d30vf" +
        "BjH4fQ7IDy9NcpgYQQy0zvfhfpBd+tgIv7V7fa7gt7nTUzzhH0LE+RJ88fGSULoBCfn/JzciIWrCQzx8U9SKjUlYrgglIfL9QhH4" +
        "/gnj3VP8uxcTkXBVvjkJt+ObkxCRQI2HklBIjjfwwMMXhandGYTZaCzD3wn/ACrr78IsDAAA";

    /// <summary>The same content written <c>-unc</c> and then byte-swapped field by field to big-endian; UCSC
    /// <c>bigBedToBed</c> gives identical output for it.</summary>
    private const string BigEndianUncompressed =
        "H4sIAAAAAAAC/9VVTWgTQRSeTZM2LxUR7LmsS9WqsW7SpBoqVNuKetCLRQpSaZouSWiS1exGo3jwULUBL0JPgiDisYoUEQ8FRdCD" +
        "WOjBkwj2UFAQ/Ck9eHTezkx2Nsn2IL04MPvmzfe9N++9eZPcqa1/J0ESIM5oe8tkcIjJUJVsJ9vYWtE5Z4LUR9st+KmNu3rHDibD" +
        "XXuXapPuPvxiMjJP/vNhp6cKhnr10sCYYdkRbfjEaCyuXipULNW+aqqZimWbRTVjFirFkqVFVDp6na9ll/OlrJrJlc3ioMqGNoKa" +
        "aZlFg1Er+ZLNKOfsdNl2eJqzbMRPlKa5F40uNfmIUrpoiBNU7Wza49zKmGUXpc5RZ3gmly5fiE2gm7TwTg9HRXJg5/KZGSm6MdSp" +
        "jTdGhyXFyFiGx1PZsIzyFaPOGTELZqXMCIhPFczMzIhZKdk8lmHcoLWlO3XWBZc1wSzO5a8b1mCdbqHamu4WmvIF3VG99TRtuZ5U" +
        "Y/C0WcFWuJIuVOq4dh41hu+LOA0zeH/5yxBv/2O8iY4vL2eBy6My8I+j+v7uPSrwEYfw9YnXKVECNNsYXwfbqBIXyi7Fgyq3H6KC" +
        "j50CO+foRxH0wI+Z3pYBtHNJU1Y2sjFIDehwAOI6JI7oEE8mo3qUSojpejROJ1CRosKo0vZSj0OsLyk8TePMlyzQoQ/5zqRfcKwA" +
        "RNjKG5rfbDYOSTgIiaQOKc6ja4dZjV6Dg/2iErN0vsj2w2EaFjIFm5OvQ4KwhJ0Rz1HoAOjgIV0GJ8rA4spFgoWYymcxOp0G0K+L" +
        "AQl3yVKOppJonmJDp8oUDJCe3MIqv7KGAspVpr+/blQBiYM5veCczzLHtW3f0WyjbHBs1K2i7Kt9jvtq5e+DX/spvucET/L9Yel6" +
        "JRmscX2f66Me0yznLHJOn3dfxBxc5fh+7kNxwyK8XUI8LrJbXGBDnQ/xxemwlMjD2wp54jyim0PskVZHyeu5UXHA3E5xAOI4Tw3j" +
        "dBK5uLI4fvPV0rj2EwS+Z737DE7EEXv26Ok7Pxyx8NsHK344YpNf737ywxF7CTfW/HDESO/Mj1PdLr72u/sMztWFXE9A+h2pNyYu" +
        "qE1X2C2w3JqCg7FXwy6CurBdCDfbKLyWq5IN1k/Y9oBrI/vDHHPg2qBePwdEjAG5MZ077epga5V48xBxJJrwgCcmvLuxBo7YF/HZ" +
        "Pj5E7Hh/8y184L7I5bmPD5En3uHHFj5wX9RhowEPbWF/YxyTtaW9Un+dxblV/Rfy6b/5yOb9h77/RFrXI9rp33+Tnc39h7aPOwmR" +
        "u0n2961z87/mVv23AZv3X1dk8/7D2iYizfcu98VYk4/m2O0Gjt/4vl678xfbjjvFKAwAAA==";

    /// <summary><c>bigBedToBed</c> output for the whole file.</summary>
    private static readonly string[] AllLines =
    {
        "chr1\t10\t500\tg1\t960\t+\t20\t480\t255,0,0\t2\t100,200,\t0,290,\textra A\t1.5",
        "chr1\t100\t100\tins\t0\t.\t100\t100\t0\t1\t0,\t0,\t\t2",
        "chr1\t450\t900\tg2\t5\t-\t450\t900\t0\t1\t450,\t0,\tx,y\t-3",
        "chr1\t900\t950\tg3\t7\t+\t900\t900\t0\t1\t50,\t0,\tz\t4",
        "chr10\t0\t50\th\t1\t+\t0\t0\t0\t1\t50,\t0,\tq\t5",
        "chr2\t3000000000\t4000000000\tbig\t1000\t-\t3000000000\t4000000000\t0\t2\t10,95,\t0,999999905,\tb\t6",
    };

    private static byte[] Bytes(string fixture)
    {
        using var gzip = new GZipStream(new MemoryStream(Convert.FromBase64String(fixture)), CompressionMode.Decompress);
        var output = new MemoryStream();
        gzip.CopyTo(output);
        return output.ToArray();
    }

    private static BigBedReader Open(string fixture) => new(new MemoryStream(Bytes(fixture)));

    private static string Line(BigBedItem item) => $"{item.Chrom}\t{item.Start}\t{item.End}\t{item.Rest}";

    [TestCase(Compressed)]
    [TestCase(BigEndianUncompressed)]
    public void Header_ChromosomesAndAutoSql_MatchBigBedInfo(string fixture)
    {
        using var reader = Open(fixture);

        Assert.Multiple(() =>
        {
            Assert.That(reader.Version, Is.EqualTo(4));
            Assert.That(reader.FieldCount, Is.EqualTo(14));
            Assert.That(reader.DefinedFieldCount, Is.EqualTo(12));
            Assert.That(reader.ItemCount, Is.EqualTo(6));
            Assert.That(reader.Chromosomes.Select(c => (c.Name, c.Size)),
                Is.EqualTo(new[] { ("chr1", 100_000L), ("chr10", 5000L), ("chr2", 4_000_000_000L) }));
            Assert.That(reader.AutoSql, Does.StartWith("table wp6Test\n\"BED12 plus two custom columns\""));
            Assert.That(reader.AutoSql, Does.Contain("double value;       \"Value\""));
        });
    }

    [TestCase(Compressed)]
    [TestCase(BigEndianUncompressed)]
    public void ReadItems_EqualsBigBedToBed(string fixture)
    {
        using var reader = Open(fixture);

        Assert.That(reader.ReadItems().Select(Line), Is.EqualTo(AllLines));
    }

    // bigBedToBed -chrom -start -end; values are the indexes of the returned lines.
    [TestCase("chr1", 100L, 100L, new[] { 0, 1 })]
    [TestCase("chr1", 99L, 100L, new[] { 0, 1 })]     // zero-length item at the region end
    [TestCase("chr1", 100L, 101L, new[] { 0, 1 })]    // zero-length item at the region start
    [TestCase("chr1", 500L, 900L, new[] { 2 })]       // half-open: [10,500) and [900,950) do not overlap
    [TestCase("chr1", 899L, 901L, new[] { 2, 3 })]
    [TestCase("chr1", 0L, 100_000L, new[] { 0, 1, 2, 3 })]
    [TestCase("chr2", 3_999_999_999L, 4_000_000_000L, new[] { 5 })]
    [TestCase("chr10", 50L, 60L, new int[0])]
    [TestCase("chr3", 0L, 5L, new int[0])]
    public void Query_EqualsBigBedToBed(string chrom, long start, long end, int[] expected)
    {
        foreach (var fixture in new[] { Compressed, BigEndianUncompressed })
        {
            using var reader = Open(fixture);

            Assert.That(reader.Query(chrom, start, end).Select(Line), Is.EqualTo(expected.Select(i => AllLines[i])));
        }
    }

    [Test]
    public void ReadRecords_EqualsBedParserOnBigBedToBedText_AndKeepsCustomColumns()
    {
        using var reader = Open(Compressed);
        var records = reader.ReadRecords().ToList();
        var fromText = BedParser.Parse(string.Join("\n", AllLines), BedParser.BedFormat.BED12).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(Write(records), Is.EqualTo(Write(fromText)));
            Assert.That(records, Has.Count.EqualTo(6));
            Assert.That((records[5].ChromStart, records[5].ChromEnd), Is.EqualTo((3_000_000_000L, 4_000_000_000L)));
            Assert.That(records[5].BlockStarts, Is.EqualTo(new long[] { 0, 999_999_905 }));
            Assert.That(reader.ReadItems().First().RestFields.Skip(9), Is.EqualTo(new[] { "extra A", "1.5" }));
            Assert.That(reader.QueryRecords("chr10", 0, 1).Single().Name, Is.EqualTo("h"));
        });

        static string Write(IEnumerable<BedParser.BedRecord> items)
        {
            var writer = new StringWriter();
            BedParser.WriteToStream(writer, items, BedParser.BedFormat.BED12);
            return writer.ToString();
        }
    }

    [Test]
    public void Open_File_ReadsSameItems()
    {
        var path = Path.GetTempFileName();
        try
        {
            File.WriteAllBytes(path, Bytes(Compressed));
            using var reader = BigBedReader.Open(path);

            Assert.That(reader.ReadItems().Count(), Is.EqualTo(6));
        }
        finally
        {
            File.Delete(path);
        }
    }

    [Test]
    public void NotBigBedOrTruncated_Throws()
    {
        var bytes = Bytes(Compressed);

        Assert.Multiple(() =>
        {
            Assert.That(() => new BigBedReader(new MemoryStream(Encoding.ASCII.GetBytes(new string('x', 80)))),
                Throws.TypeOf<InvalidDataException>());
            Assert.That(() => new BigBedReader(new MemoryStream(bytes[..40])), Throws.TypeOf<InvalidDataException>());
            Assert.That(() => new BigBedReader(new MemoryStream(bytes[..400])).ReadItems().ToList(),
                Throws.TypeOf<InvalidDataException>());
        });
    }

    [Test]
    public void Query_InvalidRange_Throws()
    {
        using var reader = Open(Compressed);

        Assert.Multiple(() =>
        {
            Assert.That(() => reader.Query("chr1", 5, 4), Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => reader.Query("chr1", -1, 4), Throws.TypeOf<ArgumentOutOfRangeException>());
        });
    }

    // A2-2: an inner B+ tree / R-tree node whose child is itself would be read 2^64 times or until memory ends.
    [TestCase(8, TestName = "ChromosomeTreeNodeThatIsItsOwnChild_Throws")]
    [TestCase(24, TestName = "RTreeNodeThatIsItsOwnChild_Throws")]
    public void SelfReferencingIndexNode_Throws(int headerOffsetField)
    {
        var bytes = Bytes(Compressed); // little-endian
        long tree = BinaryPrimitives.ReadInt64LittleEndian(bytes.AsSpan(headerOffsetField));
        bool chromosomeTree = headerOffsetField == 8;
        long root = tree + (chromosomeTree ? 32 : 48);
        Assert.That(bytes[root], Is.Zero, "the fixture's root is an inner node");
        // Child offset of the first slot: after the key (chromosome tree) or the two (chrom, base) bounds (R-tree).
        int keySize = chromosomeTree ? BinaryPrimitives.ReadInt32LittleEndian(bytes.AsSpan((int)tree + 8)) : 16;
        BinaryPrimitives.WriteInt64LittleEndian(bytes.AsSpan((int)root + 4 + keySize), root);

        var watch = System.Diagnostics.Stopwatch.StartNew();
        Assert.That(() =>
        {
            using var reader = new BigBedReader(new MemoryStream(bytes));
            _ = reader.ReadItems().ToList();
        }, Throws.TypeOf<InvalidDataException>().With.Message.Contains("twice"));
        Assert.That(watch.Elapsed, Is.LessThan(TimeSpan.FromSeconds(10)));
    }
}
