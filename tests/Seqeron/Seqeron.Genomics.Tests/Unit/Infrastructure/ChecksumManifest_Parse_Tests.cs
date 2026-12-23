// DATA-RESOURCES-001 - Resource provider layer: checksum manifest parsing (six publisher layouts)
// Evidence: docs/Evidence/DATA-RESOURCES-001-Evidence.md
// TestSpec: tests/TestSpecs/DATA-RESOURCES-001.md
// Source: GNU coreutils manual, md5sum / cksum output modes (S13) - https://www.gnu.org/software/coreutils/manual/html_node/md5sum-invocation.html
//         GENCODE release 50 MD5SUMS (S1), UniProt RELEASE.metalink (S3), NCBI ClinVar .md5 / dbSNP CHECKSUMS (S4, S5),
//         gnomAD x-goog-hash (S6), IPD-IMGT/HLA md5checksum.txt (S7), COSMIC checksum JSON (S8)
//         Oracle: tools/review/oracles/B29/data_resources_oracle.py (hashlib, base64, xml.etree, coreutils md5sum)

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Infrastructure;

[TestFixture]
public class ChecksumManifest_Parse_Tests
{
    private static JsonElement Manifest(string id) => ResourceKit.Row(ResourceKit.ChecksumCorpus, "manifest", id);

    private static IReadOnlyList<ChecksumEntry> ParseRow(JsonElement row, bool withManifestName = false) =>
        ChecksumManifest.Parse(ResourceKit.Format(row.GetProperty("format").GetString()!), row.GetProperty("text").GetString()!,
            withManifestName ? row.GetProperty("manifestName").GetString() : null);

    private static void AssertEntriesMatchOracle(JsonElement row, IReadOnlyList<ChecksumEntry> actual, string because)
    {
        var expected = row.GetProperty("entries").EnumerateArray().ToList();
        Assert.That(actual, Has.Count.EqualTo(expected.Count), because + ": entry count");
        for (int i = 0; i < expected.Count; i++)
        {
            Assert.Multiple(() =>
            {
                Assert.That(actual[i].Name, Is.EqualTo(expected[i].GetProperty("name").GetString()), $"{because}: name of entry {i}");
                Assert.That(actual[i].Digest, Is.EqualTo(expected[i].GetProperty("digest").GetString()), $"{because}: digest of entry {i}");
                Assert.That(actual[i].Algorithm, Is.EqualTo(ResourceKit.Algorithm(expected[i].GetProperty("algorithm").GetString()!)), $"{because}: algorithm of entry {i}");
                Assert.That(actual[i].Binary, Is.EqualTo(expected[i].GetProperty("binary").GetBoolean()), $"{because}: binary flag of entry {i}");
            });
        }
    }

    #region Parse(Untagged, ...)

    // M1 - GENCODE v50 MD5SUMS verbatim (Evidence S1.2): five `hex  name` lines, GNU text mode, md5.
    [Test]
    public void Parse_UntaggedGencodeRealLines_FiveMd5Entries()
    {
        var row = Manifest("gencode_real_lines");

        var entries = ParseRow(row);

        AssertEntriesMatchOracle(row, entries, "oracle gencode_real_lines (Evidence S1.2, coreutils S13.1)");
        Assert.Multiple(() =>
        {
            Assert.That(entries, Has.Count.EqualTo(5), "GENCODE v50 MD5SUMS lists 5 files (Evidence S1.2)");
            Assert.That(entries[0].Digest, Is.EqualTo("2d273848c6068682fabea72fae4896a9"), "first line digest (Evidence S1.2)");
            Assert.That(entries[0].Name, Is.EqualTo("gencode.v50.annotation.gtf.gz"), "first line name (Evidence S1.2)");
            Assert.That(entries.Select(e => e.Binary), Has.All.False, "two-space separator is GNU text mode (S13.1)");
            Assert.That(entries.Select(e => e.Algorithm), Has.All.EqualTo(ChecksumAlgorithm.Md5), "MD5SUMS holds md5 digests (S1.2)");
        });
    }

    // M1 - the single tRNA line from the spec: f25f0f9bd705f8374a9993382cb424b3  gencode.v50.tRNAs.gtf.gz
    [Test]
    public void Parse_UntaggedSingleLine_ReturnsMd5NameAndDigest()
    {
        var entries = ChecksumManifest.Parse(ChecksumFormat.Untagged, "f25f0f9bd705f8374a9993382cb424b3  gencode.v50.tRNAs.gtf.gz\n");

        Assert.That(entries, Has.Count.EqualTo(1));
        Assert.Multiple(() =>
        {
            Assert.That(entries[0].Name, Is.EqualTo("gencode.v50.tRNAs.gtf.gz"), "Evidence S1.2");
            Assert.That(entries[0].Digest, Is.EqualTo("f25f0f9bd705f8374a9993382cb424b3"), "Evidence S1.2");
            Assert.That(entries[0].Algorithm, Is.EqualTo(ChecksumAlgorithm.Md5), "32 hex digits = md5 (S13.1)");
            Assert.That(entries[0].Binary, Is.False, "two spaces = text mode (S13.1)");
        });
    }

    // M2 - `md5sum -b` writes `<md5> *name` (coreutils S13.1): the star is the binary marker, not part of the name.
    [Test]
    public void Parse_UntaggedBinaryStar_StripsStarAndFlagsBinary()
    {
        var row = Manifest("untagged_binary_star");

        var entries = ParseRow(row);

        Assert.That(entries, Has.Count.EqualTo(1));
        Assert.Multiple(() =>
        {
            Assert.That(entries[0].Name, Is.EqualTo("reads.bin"), "no leading '*' in the name (S13.1)");
            Assert.That(entries[0].Binary, Is.True, "' *' = binary mode (S13.1)");
            Assert.That(entries[0].Digest, Is.EqualTo(ResourceKit.Digest("bytes256").Md5), "digest = hashlib md5 of bytes 0..255 (oracle)");
        });
    }

    // M5 - ClinVar .md5 carries the server-side path in the name column (Evidence S4.2): parsed digest and full name kept.
    [Test]
    public void Parse_UntaggedClinvarServerPath_KeepsDigestAndServerPathName()
    {
        var row = Manifest("clinvar_real_line");

        var entries = ParseRow(row);

        Assert.That(entries, Has.Count.EqualTo(1));
        Assert.Multiple(() =>
        {
            Assert.That(entries[0].Digest, Is.EqualTo("3ff83d17c5065a9383467ffe9baa48dc"), "Evidence S4.2 verbatim digest");
            Assert.That(entries[0].Name, Does.EndWith(row.GetProperty("basename").GetString()!), "name column is the server path ending in the published basename (S4.2)");
            Assert.That(Path.GetFileName(entries[0].Name), Is.EqualTo(row.GetProperty("basename").GetString()), "lookup by basename must find the entry (S4.2)");
        });
    }

    // M5 - same layout with a synthetic body: the entry digest equals the md5 of the local file whose name differs from the name column.
    [Test]
    public void Parse_UntaggedClinvarSynthetic_DigestMatchesLocalFileDespiteDifferentName()
    {
        var row = Manifest("clinvar_synthetic");
        var file = row.GetProperty("files")[0];

        var entries = ParseRow(row);

        Assert.That(file.GetProperty("name").GetString(), Is.Not.EqualTo(Path.GetFileName(entries[0].Name)), "the local name differs from the name column (S4.2)");
        Assert.That(entries[0].Digest, Is.EqualTo(ResourceKit.Digest("vcf").Md5), "digest alone identifies the file (S4.2); body = oracle digest row 'vcf'");
    }

    // M6 - dbSNP CHECKSUMS: bare local names (Evidence S5.3 verbatim).
    [Test]
    public void Parse_UntaggedDbsnpBareNames_TwoEntries()
    {
        var row = Manifest("dbsnp_real_lines");

        var entries = ParseRow(row);

        AssertEntriesMatchOracle(row, entries, "oracle dbsnp_real_lines (Evidence S5.3)");
        Assert.Multiple(() =>
        {
            Assert.That(entries[0].Digest, Is.EqualTo("6a6f313e92a39c337571174dad12cfe1"), "S5.3");
            Assert.That(entries[0].Name, Is.EqualTo("GCF_000001405.40.gz"), "S5.3");
            Assert.That(entries[1].Digest, Is.EqualTo("ba10bcbae4f0ad9b01244efdd564d6e2"), "S5.3");
            Assert.That(entries[1].Name, Is.EqualTo("GCF_000001405.40.gz.tbi"), "S5.3");
        });
    }

    // C1 - md5sum escapes backslash and newline in names and prefixes the line with '\' (coreutils S13.3): decoded names equal the originals.
    [Test]
    public void Parse_UntaggedEscapedNames_DecodesBackslashAndNewline()
    {
        var row = Manifest("untagged_escaped_names");

        var entries = ParseRow(row);

        AssertEntriesMatchOracle(row, entries, "oracle untagged_escaped_names (S13.3, produced by real md5sum)");
        Assert.Multiple(() =>
        {
            Assert.That(entries[0].Name, Is.EqualTo("a\\b.txt"), "\\\\ decodes to one backslash (S13.3)");
            Assert.That(entries[1].Name, Is.EqualTo("c\nd.txt"), "\\n decodes to a newline (S13.3)");
        });
    }

    // S4 - the parser sees only text: it does not matter that the .md5 was served as application/x-gzip (Evidence corner case 7).
    // (The HTTP side of this is asserted in ResourceFetcher_FetchAsync_Tests.)
    [Test]
    public void Parse_UntaggedText_IsIndependentOfTransportMetadata()
    {
        var row = Manifest("clinvar_real_line");

        var a = ChecksumManifest.ParseUntagged(row.GetProperty("text").GetString()!);
        var b = ChecksumManifest.Parse(ChecksumFormat.Untagged, row.GetProperty("text").GetString()!, "anything.md5");

        Assert.That(a.Select(e => (e.Name, e.Digest)), Is.EqualTo(b.Select(e => (e.Name, e.Digest))), "INV-11: parsers depend on the text only");
    }

    #endregion

    #region Parse(Tagged, ...)

    // M3 - IPD-IMGT/HLA md5checksum.txt, BSD tagged `MD5 (name) = hex` (Evidence S7.1, S13.2).
    [Test]
    public void Parse_TaggedImgtRealLines_SixEntries()
    {
        var row = Manifest("imgt_real_lines");

        var entries = ParseRow(row);

        AssertEntriesMatchOracle(row, entries, "oracle imgt_real_lines (Evidence S7.1)");
        Assert.Multiple(() =>
        {
            Assert.That(entries, Has.Count.EqualTo(6), "md5checksum.txt lists 6 names (S7.1)");
            Assert.That(entries.Single(e => e.Name == "hla_prot.fasta").Digest, Is.EqualTo("d760405788f614bb43fc90e59228eab7"), "S7.1");
            Assert.That(entries.Single(e => e.Name == "LICENCE.md").Digest, Is.EqualTo("cdf14fc241b51d7bdab12bbba0791e78"), "S7.1");
        });
    }

    // M4 - the manifest lists itself with the empty-input MD5; that line can never verify (Evidence S7.1), so exactly it is IsSelf.
    [Test]
    public void Parse_TaggedWithManifestName_FlagsOnlyTheSelfEntry()
    {
        var row = Manifest("imgt_real_lines");

        var entries = ChecksumManifest.ParseTagged(row.GetProperty("text").GetString()!, "md5checksum.txt");

        var self = entries.Where(e => e.IsSelf).ToList();
        Assert.That(self, Has.Count.EqualTo(1), "exactly one self entry (S7.1)");
        Assert.Multiple(() =>
        {
            Assert.That(self[0].Name, Is.EqualTo("md5checksum.txt"), "S7.1");
            Assert.That(self[0].Digest, Is.EqualTo("d41d8cd98f00b204e9800998ecf8427e"), "the self line carries MD5(\"\") (S7.1, RFC 1321)");
        });
    }

    // M4 - synthetic manifest with a self line: the listed digest differs from the manifest's real md5 (oracle selfActualMd5).
    [Test]
    public void Parse_TaggedSyntheticSelf_ListedDigestDiffersFromActualManifestMd5()
    {
        var row = Manifest("imgt_synthetic_with_self");
        string text = row.GetProperty("text").GetString()!;

        var entries = ChecksumManifest.Parse(ChecksumFormat.Tagged, text, row.GetProperty("manifestName").GetString());

        var self = entries.Single(e => e.IsSelf);
        string actual = ChecksumVerifier.ComputeHex(System.Text.Encoding.UTF8.GetBytes(text), ChecksumAlgorithm.Md5);
        Assert.Multiple(() =>
        {
            Assert.That(actual, Is.EqualTo(row.GetProperty("selfActualMd5").GetString()), "md5 of the manifest bytes = oracle selfActualMd5 (hashlib)");
            Assert.That(self.Digest, Is.Not.EqualTo(actual), "the self line can never verify (Evidence S7.1)");
            Assert.That(entries.Count(e => !e.IsSelf), Is.EqualTo(2), "the other two entries are ordinary");
        });
        AssertEntriesMatchOracle(row, entries, "oracle imgt_synthetic_with_self (isSelf flags from the oracle)");
    }

    // M4 - without a manifest name nothing can be recognised as the self entry.
    [Test]
    public void Parse_TaggedWithoutManifestName_NoSelfEntry()
    {
        var entries = ChecksumManifest.ParseTagged(Manifest("imgt_real_lines").GetProperty("text").GetString()!);

        Assert.That(entries.Any(e => e.IsSelf), Is.False, "IsSelf requires the manifest name (TestSpec API note)");
    }

    #endregion

    #region ParseMetalink(string)

    // S2 - UniProt RELEASE.metalink (Metalink 3.0, default namespace): name, size, md5 per <file> (Evidence S3.2).
    [Test]
    public void ParseMetalink_UniprotFragment_NameSizeMd5()
    {
        var row = Manifest("uniprot_metalink");

        var entries = ChecksumManifest.ParseMetalink(row.GetProperty("text").GetString()!);

        AssertEntriesMatchOracle(row, entries, "oracle uniprot_metalink (Evidence S3.2)");
        Assert.Multiple(() =>
        {
            Assert.That(entries, Has.Count.EqualTo(2), "one real <file> element + one synthetic element (oracle)");
            Assert.That(entries[0].Name, Is.EqualTo("UP000005640_9606.fasta.gz"), "S3.2");
            Assert.That(entries[0].Size, Is.EqualTo(7740211L), "S3.2");
            Assert.That(entries[0].Digest, Is.EqualTo("90bbb81def853de76e402571f730d27c"), "S3.2");
            Assert.That(entries[1].Name, Is.EqualTo("SYN.fasta.gz"), "oracle synthetic element");
            Assert.That(entries[1].Size, Is.EqualTo(42L), "oracle synthetic element");
        });
    }

    // S2 - the Parse(Metalink, ...) dispatcher gives the same entries as ParseMetalink.
    [Test]
    public void Parse_Metalink_EqualsParseMetalink()
    {
        string xml = Manifest("uniprot_metalink").GetProperty("text").GetString()!;

        var viaParse = ChecksumManifest.Parse(ChecksumFormat.Metalink, xml);
        var direct = ChecksumManifest.ParseMetalink(xml);

        Assert.That(viaParse.Select(e => (e.Name, e.Digest, e.Size)), Is.EqualTo(direct.Select(e => (e.Name, e.Digest, e.Size))));
    }

    #endregion

    #region ParseCosmicJson(string)

    // S3 - COSMIC lists sha1, sha256 and md5; sha256 is preferred (Evidence S8.3, S13.4).
    [Test]
    public void ParseCosmicJson_AllThreeDigests_PrefersSha256()
    {
        var row = ResourceKit.Row(ResourceKit.ChecksumCorpus, "cosmic_json", "cosmic_checksums");

        var entry = ChecksumManifest.ParseCosmicJson(row.GetProperty("json").GetString()!);

        Assert.Multiple(() =>
        {
            Assert.That(entry.Algorithm, Is.EqualTo(ChecksumAlgorithm.Sha256), "sha256 > sha1 > md5 (S8.3)");
            Assert.That(entry.Digest, Is.EqualTo(row.GetProperty("preferred").GetProperty("digest").GetString()), "oracle preferred digest");
        });
    }

    // S3 - verbatim real COSMIC layout carrying only a sha256 (Evidence S8.3).
    [Test]
    public void ParseCosmicJson_RealSha256Only_ReturnsThatDigest()
    {
        var row = ResourceKit.Row(ResourceKit.ChecksumCorpus, "cosmic_json", "cosmic_real_sha256");

        var entry = ChecksumManifest.ParseCosmicJson(row.GetProperty("json").GetString()!);

        Assert.That(entry.Digest, Is.EqualTo("d66ee698e6b9fddb07fbb4ead294d3dabbba8dce3e661da7e5555c7eb4fba787"), "Evidence S8.3 verbatim");
        Assert.That(entry.Algorithm, Is.EqualTo(ChecksumAlgorithm.Sha256), "Evidence S8.3");
    }

    #endregion

    #region ParseGoogHashMd5Hex(string)

    // S1 - gnomAD publishes the md5 base64-encoded in x-goog-hash (Evidence S6.3); the real header decodes to the object ETag.
    [Test]
    public void ParseGoogHashMd5Hex_AllOracleRows_ReturnLowerHexMd5()
    {
        var rows = ResourceKit.Rows(ResourceKit.ChecksumCorpus, "goog_hash");
        Assert.That(rows, Has.Count.EqualTo(5), "oracle: 1 real + 3 synthetic + 1 with crc32c first");
        Assert.Multiple(() =>
        {
            foreach (var r in rows)
                Assert.That(ChecksumManifest.ParseGoogHashMd5Hex(r.GetProperty("header").GetString()!), Is.EqualTo(r.GetProperty("md5_hex").GetString()),
                    $"oracle goog_hash row {r.GetProperty("id").GetString()} (base64 -> hex, S6.3)");
        });
    }

    // S1 - real header from the Evidence: md5=hIvk2FyVO8c6jk8MlwJqcg== -> 848be4d85c953bc73a8e4f0c97026a72.
    [Test]
    public void ParseGoogHashMd5Hex_RealHeader_Returns848be4d8()
    {
        Assert.That(ChecksumManifest.ParseGoogHashMd5Hex("md5=hIvk2FyVO8c6jk8MlwJqcg=="), Is.EqualTo("848be4d85c953bc73a8e4f0c97026a72"),
            "Evidence S6.3 (decoded value equals the object ETag)");
    }

    // S1 - the header may list crc32c before md5; the md5 member is selected regardless of order.
    [Test]
    public void ParseGoogHashMd5Hex_Crc32cListedFirst_StillFindsMd5()
    {
        Assert.That(ChecksumManifest.ParseGoogHashMd5Hex("crc32c=ImkCQA==,md5=hIvk2FyVO8c6jk8MlwJqcg=="), Is.EqualTo("848be4d85c953bc73a8e4f0c97026a72"),
            "Evidence S6.3 (both hashes in one header)");
    }

    #endregion

    #region Malformed input

    // S13 - the line number is part of the error (A4: FormatException is the chosen type, no source prescribes it).
    [TestCase("0123456789abcdef0123456789abcdef  ok.txt\nzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzz  bad.txt\n", TestName = "NonHexDigest")]
    [TestCase("0123456789abcdef0123456789abcdef  ok.txt\n0123456789abcdef0123456789abcde  short.txt\n", TestName = "WrongLengthForAnyAlgorithm")]
    [TestCase("0123456789abcdef0123456789abcdef  ok.txt\n0123456789abcdef0123456789abcdef  \n", TestName = "EmptyName")]
    [TestCase("0123456789abcdef0123456789abcdef  ok.txt\n\\0123456789abcdef0123456789abcdef  trailing\\\n", TestName = "BareTrailingBackslashEscape")]
    public void ParseUntagged_Malformed_ThrowsFormatExceptionNamingLine2(string text)
    {
        var ex = Assert.Throws<FormatException>(() => ChecksumManifest.ParseUntagged(text), "A4: malformed manifest lines raise FormatException");

        Assert.That(ex!.Message, Does.Match(@"\b2\b"), "the message names the offending line number (defensive contract S13)");
    }

    // S13 - tagged layout: digest of the wrong length is rejected with the line number.
    [Test]
    public void ParseTagged_WrongLengthDigest_ThrowsFormatException()
    {
        const string text = "MD5 (a.txt) = d41d8cd98f00b204e9800998ecf8427e\nMD5 (b.txt) = d41d8cd98f00b204e9800998ecf8427\n";

        var ex = Assert.Throws<FormatException>(() => ChecksumManifest.ParseTagged(text));

        Assert.That(ex!.Message, Does.Match(@"\b2\b"), "line number named (A4)");
    }

    #endregion
}
