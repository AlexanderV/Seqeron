using System.Buffers.Binary;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.Ingest;
using SuffixTree.Esa.Tests.S3.CollectionQueries;
using SuffixTree.Esa.Tests.S3.Collections;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.DerivedSections;

/// <summary>
/// Work package S3.8, row R7: corruption. Twenty-one operators (the kind of the S3.6 verification: a payload byte, each field of the entry, a second section of the kind, the sections that the new one needs, the version word, and the content that is consistent in itself and wrong:
/// a value at or above r, a count above r, a popcount that is not r, a start without its bit, a running count, the spare word, a sampled rank) are applied to each of the three sections of containers of generated collections. Every operator that applies is refused with
/// <see cref="InvalidDataException"/> whose message names the section, at the level that reads it (the table at the Sections level, the content at the Structure level, the version word at the Header level); the level below accepts the container; the unchanged containers open at every level.
/// </summary>
[TestFixture]
public class DerivedSectionCorruptionTests
{
    private const int FlagsAt = 4, LengthAt = 16, CountAt = 24, ElemWidthAt = 32, CodecAt = 36, Param0At = 40, Param1At = 48, CrcAt = 56;

    private sealed record Operator(string Name, EsaValidationLevel Level, string Expect, Func<byte[], OracleSection, int, long, long, bool> Apply, bool ResealSections = false, bool NamesSection = true);

    private static void Entry(byte[] image, OracleSection s, int field, long value, int bytes)
    {
        Span<byte> at = image.AsSpan(128 + (64 * s.Index) + field, bytes);
        if (bytes == 8) BinaryPrimitives.WriteInt64LittleEndian(at, value);
        else BinaryPrimitives.WriteInt32LittleEndian(at, (int)value);
    }

    private static void SetBit(byte[] image, long payloadAt, long bit, bool on)
    {
        long at = payloadAt + (bit >> 3);
        if (on) image[at] |= (byte)(1 << (int)(bit & 7));
        else image[at] &= (byte)~(1 << (int)(bit & 7));
    }

    private static bool GetBit(byte[] image, long payloadAt, long bit) => ((image[payloadAt + (bit >> 3)] >> (int)(bit & 7)) & 1) != 0;

    private static void PutEntry(byte[] image, long payloadAt, int width, long index, long value)
    {
        for (int b = 0; b < width; b++) SetBit(image, payloadAt, (index * width) + b, ((value >> b) & 1) != 0);
    }

    private static bool ChangeRank(byte[] image, OracleSection s, int kind, long n, long r, long rank, long delta)
    {
        if (kind != DerivedKinds.DocArray || r < 2) return false;
        int w = (int)s.Param0;
        long old = PackedOracle.Get(image.AsSpan((int)s.Offset, (int)s.Length), w, rank);
        PutEntry(image, s.Offset, w, rank, (old + delta) % r);
        return true;
    }

    private static bool IsLast(byte[] image, OracleSection s) => SesaOracle.FromBytes(image).Sections.All(x => x.Offset <= s.Offset);

    private static readonly Operator[] Operators =
    [
        new("a payload byte flipped, the CRC left", EsaValidationLevel.Sections, "CRC", (i, s, k, n, r) => { i[(int)s.Offset] ^= 1; return true; }),
        new("HAS_CRC clear", EsaValidationLevel.Sections, "HAS_CRC", (i, s, k, n, r) => { Entry(i, s, FlagsAt, 0, 4); Entry(i, s, CrcAt, 0, 4); return true; }),
        new("REQUIRED set", EsaValidationLevel.Sections, "REQUIRED", (i, s, k, n, r) => { Entry(i, s, FlagsAt, 3, 4); return true; }),
        new("COUNT plus one", EsaValidationLevel.Sections, "COUNT", (i, s, k, n, r) => { Entry(i, s, CountAt, s.Count + 1, 8); return true; }),
        new("COUNT minus one", EsaValidationLevel.Sections, "COUNT", (i, s, k, n, r) => { Entry(i, s, CountAt, s.Count - 1, 8); return true; }),
        new("ELEM_WIDTH 4", EsaValidationLevel.Sections, "ELEM_WIDTH", (i, s, k, n, r) => { Entry(i, s, ElemWidthAt, 4, 4); return true; }),
        new("codec 2", EsaValidationLevel.Sections, "codec", (i, s, k, n, r) => { Entry(i, s, CodecAt, 2, 4); return true; }),
        new("PARAM0 plus one", EsaValidationLevel.Sections, "PARAM0", (i, s, k, n, r) => { Entry(i, s, Param0At, s.Param0 + 1, 8); return true; }),
        new("PARAM1 plus one", EsaValidationLevel.Sections, "PARAM1", (i, s, k, n, r) => { Entry(i, s, Param1At, s.Param1 + 1, 8); return true; }),
        new("LENGTH minus eight", EsaValidationLevel.Sections, "LENGTH", (i, s, k, n, r) =>
        {
            if (IsLast(i, s)) return false;
            Entry(i, s, LengthAt, s.Length - 8, 8);
            return true;
        }, ResealSections: true),
        new("PARAM1 minus one", EsaValidationLevel.Sections, "PARAM1", (i, s, k, n, r) =>
        {
            if (k == DerivedKinds.DocBits) return false;
            Entry(i, s, Param1At, s.Param1 - 1, 8);
            return true;
        }),
        new("PARAM0 minus one", EsaValidationLevel.Sections, "PARAM0", (i, s, k, n, r) => { Entry(i, s, Param0At, s.Param0 - 1, 8); return true; }),
        new("LENGTH plus eight where the gap after the section holds it", EsaValidationLevel.Sections, "LENGTH", (i, s, k, n, r) =>
        {
            if (IsLast(i, s)) return false;
            long nextStart = SesaOracle.FromBytes(i).Sections.Where(x => x.Offset > s.Offset).Min(x => x.Offset);
            if (s.Offset + s.Length + 8 > nextStart) return false;
            Entry(i, s, LengthAt, s.Length + 8, 8);
            return true;
        }, ResealSections: true),
        new("a second section of the kind", EsaValidationLevel.Sections, "twice", (i, s, k, n, r) => { Entry(i, SesaOracle.FromBytes(i).Get(11), 0, k, 4); return true; }, ResealSections: true),
        new("COLLECTION removed", EsaValidationLevel.Sections, "COLLECTION", (i, s, k, n, r) => { Entry(i, SesaOracle.FromBytes(i).Get(16), 0, 99, 4); return true; }, ResealSections: true),
        new("DOCMAP removed", EsaValidationLevel.Sections, "DOCMAP", (i, s, k, n, r) => { Entry(i, SesaOracle.FromBytes(i).Get(14), 0, 99, 4); return true; }, ResealSections: true, NamesSection: false),
        new("the version word 1.1", EsaValidationLevel.Header, "1.2", (i, s, k, n, r) => { BinaryPrimitives.WriteUInt16LittleEndian(i.AsSpan(10), 1); return true; }, NamesSection: false),
        new("a value at or above r (DOCARRAY) or a count above r (DOCCOUNT)", EsaValidationLevel.Structure, "r", (i, s, k, n, r) =>
        {
            int w = (int)s.Param0;
            long bad = k == DerivedKinds.DocArray ? r : r + 1;
            if (k == DerivedKinds.DocBits || bad >= (1L << w)) return false;
            PutEntry(i, s.Offset, w, 1 % s.Count, bad);
            return true;
        }, ResealSections: true),
        new("the spare word of the payload is not zero", EsaValidationLevel.Structure, "spare", (i, s, k, n, r) =>
        {
            if (k == DerivedKinds.DocBits) return false;
            i[(int)(s.Offset + s.Length - 8)] = 1;
            return true;
        }, ResealSections: true),
        new("the last byte of the spare word of the payload is not zero", EsaValidationLevel.Structure, "spare", (i, s, k, n, r) =>
        {
            if (k == DerivedKinds.DocBits) return false;
            i[(int)(s.Offset + s.Length - 1)] = 0x80;
            return true;
        }, ResealSections: true),
        new("a bit set that is no start (the popcount is not r)", EsaValidationLevel.Structure, "popcount", (i, s, k, n, r) =>
        {
            if (k != DerivedKinds.DocBits) return false;
            for (long p = 0; p <= n + 1; p++)
            {
                if (GetBit(i, s.Offset, p)) continue;
                SetBit(i, s.Offset, p, true);
                return true;
            }

            return false;
        }, ResealSections: true),
        new("a start without its bit, a bit elsewhere (the popcount is r)", EsaValidationLevel.Structure, "start", (i, s, k, n, r) =>
        {
            if (k != DerivedKinds.DocBits || r < 2 || n + 2 > 512) return false;
            long start = -1, other = -1;
            for (long p = 1; p <= n + 1; p++)
            {
                if (GetBit(i, s.Offset, p)) start = start < 0 ? p : start;
                else other = other < 0 ? p : other;
            }

            if (start < 0 || other < 0) return false;
            SetBit(i, s.Offset, start, false);
            SetBit(i, s.Offset, other, true);
            return true;
        }, ResealSections: true),
        new("a running count that is not the sum", EsaValidationLevel.Structure, "count", (i, s, k, n, r) =>
        {
            if (k != DerivedKinds.DocBits) return false;
            long blocks = (n + 2 + 511) / 512;
            long countsAt = s.Offset + (64 * blocks);
            BinaryPrimitives.WriteUInt32LittleEndian(i.AsSpan((int)countsAt), BinaryPrimitives.ReadUInt32LittleEndian(i.AsSpan((int)countsAt)) + 1);
            return true;
        }, ResealSections: true),
        new("a bit past the last position", EsaValidationLevel.Structure, "past", (i, s, k, n, r) =>
        {
            if (k != DerivedKinds.DocBits) return false;
            long blocks = (n + 2 + 511) / 512;
            long bit = (blocks * 512) - 1;
            if (bit <= n + 1) return false;
            SetBit(i, s.Offset, bit, true);
            return true;
        }, ResealSections: true),
        new("a valid value that is not the document of a rank in the middle (DOCARRAY)", EsaValidationLevel.Structure, "rank", (i, s, k, n, r) => ChangeRank(i, s, k, n, r, n / 2 + 1, 1), ResealSections: true),
        new("a valid value that is one below the document of a rank in the middle (DOCARRAY)", EsaValidationLevel.Structure, "rank", (i, s, k, n, r) => ChangeRank(i, s, k, n, r, n / 2 + 1, r - 1), ResealSections: true),
        new("a valid value that is not the document of the first rank (DOCARRAY)", EsaValidationLevel.Structure, "rank", (i, s, k, n, r) => ChangeRank(i, s, k, n, r, 0, 1), ResealSections: true),
        new("a valid value that is not the document of the last rank (DOCARRAY)", EsaValidationLevel.Structure, "rank", (i, s, k, n, r) => ChangeRank(i, s, k, n, r, n, 1), ResealSections: true),
        new("a count above r at the last entry (DOCCOUNT)", EsaValidationLevel.Structure, "r", (i, s, k, n, r) =>
        {
            if (k != DerivedKinds.DocCount || r + 1 >= (1L << (int)s.Param0)) return false;
            PutEntry(i, s.Offset, (int)s.Param0, n, r + 1);
            return true;
        }, ResealSections: true),
        new("the last count says r + 1 and the blocks hold r (DOCBITS)", EsaValidationLevel.Structure, "popcount", (i, s, k, n, r) =>
        {
            if (k != DerivedKinds.DocBits) return false;
            long blocks = (n + 2 + 511) / 512;
            long countsAt = s.Offset + (64 * blocks) + (4 * blocks);
            BinaryPrimitives.WriteUInt32LittleEndian(i.AsSpan((int)countsAt), (uint)r + 1);
            return true;
        }, ResealSections: true),
        new("a bit set in the last byte of the last word, past the entries (DOCARRAY, DOCCOUNT)", EsaValidationLevel.Structure, "past", (i, s, k, n, r) =>
        {
            if (k == DerivedKinds.DocBits) return false;
            long usedBits = s.Count * s.Param0;
            long usedWords = (usedBits + 63) / 64;
            if (8 * usedWords - ((usedBits + 7) >> 3) < 1) return false;
            i[(int)(s.Offset + (8 * usedWords) - 1)] = 0x80;
            return true;
        }, ResealSections: true),
        new("a bit set past the last entry in the byte of the last entry (DOCARRAY, DOCCOUNT)", EsaValidationLevel.Structure, "past", (i, s, k, n, r) =>
        {
            if (k == DerivedKinds.DocBits) return false;
            long usedBits = s.Count * s.Param0;
            if ((usedBits & 7) == 0) return false;
            i[(int)(s.Offset + ((usedBits + 7) >> 3) - 1)] |= 0x80;
            return true;
        }, ResealSections: true),
        new("a bit set nine positions past the end (DOCBITS)", EsaValidationLevel.Structure, "past", (i, s, k, n, r) =>
        {
            if (k != DerivedKinds.DocBits) return false;
            long blocks = (n + 2 + 511) / 512;
            long bit = n + 2 + 8;
            if (bit >= blocks * 512) return false;
            SetBit(i, s.Offset, bit, true);
            return true;
        }, ResealSections: true),
        new("a running count that is one too small (DOCBITS)", EsaValidationLevel.Structure, "count", (i, s, k, n, r) =>
        {
            if (k != DerivedKinds.DocBits) return false;
            long blocks = (n + 2 + 511) / 512;
            if (blocks < 2) return false;
            long countsAt = s.Offset + (64 * blocks) + 4;
            BinaryPrimitives.WriteUInt32LittleEndian(i.AsSpan((int)countsAt), BinaryPrimitives.ReadUInt32LittleEndian(i.AsSpan((int)countsAt)) - 1);
            return true;
        }, ResealSections: true),
    ];

    private static string[] Docs(int r, int variant)
    {
        if (variant % 3 == 0) return DerivedCases.OfCount(r, variant);
        string[] docs = [.. Enumerable.Range(0, r).Select(k => string.Concat(Enumerable.Repeat("ACGTTGCA"[((k + variant) % 5)..], 1 + ((k + variant) % 3))))];
        return docs;
    }

    /// <summary>Runs the operators over <paramref name="containers"/> containers (the number of documents 3 .. 40, the separator rotating) and returns (applied, refused).</summary>
    internal static (int Applied, int Refused, int NotApplicable) Run(int containers, int salt, bool large = false)
    {
        int applied = 0, refused = 0, notApplicable = 0;
        using var dir = new TempDir();
        int[] counts = [3, 5, 6, 7, 9, 10, 12, 13, 17, 20, 2, 4, 8, 11, 15, 18, 25, 33, 40, 3, 5, 6, 7, 9, 10];
        for (int c = 0; c < containers; c++)
        {
            int r = counts[(c + salt) % counts.Length];
            string[] docs = large ? DerivedCases.OfTextLength(new[] { 509, 510, 511, 512, 1100, 1600 }[(c + salt) % 6]) : Docs(r, c + salt);
            if (docs.All(d => d.Length == 0)) docs[0] = "AC";
            char sep = CollectionStreams.SeparatorOf(c + salt);
            docs = [.. docs.Select(d => d.Replace(sep, 'A'))];
            byte[] image = DerivedBuild.Of(dir, docs, sep, DerivedKinds.All, v: c + salt, tag: "k" + c).Container;
            SesaOracle oracle = SesaOracle.FromBytes(image);
            long n = oracle.TextLen;
            long documents = oracle.Get(16).Count;

            // the unchanged container opens at every level and says which sections it holds
            foreach (EsaValidationLevel level in new[] { EsaValidationLevel.Header, EsaValidationLevel.Sections, EsaValidationLevel.Structure })
            {
                using EsaSuffixTree ok = OpenImage(dir, image, level);
                Assert.That(CollectionIndex.Open(ok).Sections, Is.EqualTo(DerivedKinds.All), $"container {c} at {level}");
            }

            foreach (CollectionSections one in DerivedKinds.Singles())
            {
                int kind = DerivedKinds.KindOf(one);
                string name = DerivedKinds.NameOf(kind);
                foreach (Operator op in Operators)
                {
                    byte[] bad = (byte[])image.Clone();
                    OracleSection s = SesaOracle.FromBytes(bad).Get(kind);
                    if (!op.Apply(bad, s, kind, n, documents))
                    {
                        notApplicable++;
                        continue;
                    }

                    if (op.ResealSections) SesaTestFile.Reseal(bad);
                    else SesaTestFile.ResealHeader(bad);
                    applied++;
                    InvalidDataException e = Assert.Throws<InvalidDataException>(() => OpenImage(dir, bad, op.Level).Dispose(), $"container {c}, {name}, operator '{op.Name}' at {op.Level}")!;
                    Assert.That(e.Message, Does.Contain(op.Expect).IgnoreCase, $"container {c}, {name}, operator '{op.Name}'");
                    if (op.NamesSection) Assert.That(e.Message, Does.Contain(name), $"container {c}, {name}, operator '{op.Name}': the message names the section");
                    if (op.Level > EsaValidationLevel.Header) Assert.DoesNotThrow(() => OpenImage(dir, bad, op.Level - 1).Dispose(), $"container {c}, {name}, operator '{op.Name}': the level below accepts it, so this level is the one that reads the damage");
                    refused++;
                }
            }
        }

        return (applied, refused, notApplicable);
    }

    private static EsaSuffixTree OpenImage(TempDir dir, byte[] image, EsaValidationLevel level)
    {
        string path = dir.File("z" + Guid.NewGuid().ToString("N")[..10] + ".sesa");
        File.WriteAllBytes(path, image);
        EsaSuffixTree tree = CollectionSupport.Open(path, level);
        return tree;
    }

    [Test]
    public void EveryOperator_IsRefusedByName_AtTheLevelThatReadsIt()
    {
        (int applied, int refused, int notApplicable) = Run(6, 0);
        TestContext.Out.WriteLine($"S38-CORRUPTION stage=default containers=6 operators={Operators.Length} sections=3 applied={applied} refused={refused} not-applicable={notApplicable}");
        Assert.That(refused, Is.EqualTo(applied));
        Assert.That(Operators, Has.Length.EqualTo(34));
        Assert.That(applied, Is.GreaterThan(250));
    }

    [Test]
    public void EveryOperator_IsRefusedByName_OverTextsAtTheEdgesOfTheBlocks()
    {
        (int applied, int refused, int notApplicable) = Run(6, 3, large: true);
        TestContext.Out.WriteLine($"S38-CORRUPTION stage=default-large containers=6 operators={Operators.Length} sections=3 applied={applied} refused={refused} not-applicable={notApplicable}");
        Assert.That(refused, Is.EqualTo(applied));
        Assert.That(applied, Is.GreaterThan(80));
    }
}
