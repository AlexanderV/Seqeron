// DATA-RESOURCES-001 - Resource provider layer: descriptor catalogue facts
// Evidence: docs/Evidence/DATA-RESOURCES-001-Evidence.md ("Dataset: Resource inventory", values taken from S1-S10)
// TestSpec: tests/TestSpecs/DATA-RESOURCES-001.md
// Source: GENCODE release 50 directory (S1); UniProt RELEASE.metalink (S3); NCBI dbSNP build 157 (S5); gnomAD terms CC0 (S6);
//         IPD-IMGT/HLA LICENCE.md CC BY-ND (S7); COSMIC licensing (S8); IEDB database export (S9); MHCflurry 2.5.45 downloads.yml (S10)
//         All values were read from the publishers on 2026-12-23 (Evidence "Accessed").

namespace Seqeron.Genomics.Tests.Unit.Infrastructure;

[TestFixture]
public class ResourceCatalog_Get_Tests
{
    #region Get(string) / Gencode(string, int) - files

    // M28 - GENCODE v50 annotation: size, URL tail, MD5SUMS (untagged) manifest.
    [Test]
    public void Gencode_AnnotationGtfV50_SizeUrlAndManifestFormat()
    {
        var d = ResourceCatalog.Gencode("gencode.annotation.gtf", 50);

        Assert.Multiple(() =>
        {
            Assert.That(d.Size, Is.EqualTo(124527720L), "Evidence S1.4: gencode.v50.annotation.gtf.gz is 124527720 bytes");
            Assert.That(d.Url!.AbsoluteUri, Does.EndWith("release_50/gencode.v50.annotation.gtf.gz"), "Evidence S1.1 URL pattern release_{N}/gencode.v{N}...");
            Assert.That(d.ManifestFormat, Is.EqualTo(ChecksumFormat.Untagged), "Evidence S1.2: MD5SUMS is the untagged layout");
        });
    }

    // M28 - Get() of the same id yields the v50 descriptor (the inventory row), consistent with Gencode(id, 50).
    [Test]
    public void Get_GencodeAnnotationGtf_IsTheV50Row()
    {
        var d = ResourceCatalog.Get("gencode.annotation.gtf");

        Assert.Multiple(() =>
        {
            Assert.That(d.Size, Is.EqualTo(124527720L), "Evidence inventory row gencode.annotation.gtf (v50)");
            Assert.That(d.Url!.AbsoluteUri, Does.EndWith("release_50/gencode.v50.annotation.gtf.gz"), "Evidence S1.1");
        });
    }

    // Evidence "Assumptions" 2 / Pitfall 5 - the release is a parameter, never a hard-coded "latest": v49 resolves to the v49 file name.
    [Test]
    public void Gencode_ReleaseIsAParameter_V49PointsToRelease49()
    {
        var d = ResourceCatalog.Gencode("gencode.annotation.gtf", 49);

        Assert.That(d.Url!.AbsoluteUri, Does.EndWith("release_49/gencode.v49.annotation.gtf.gz"), "Evidence S1.1: the release number is substituted, aliases such as latest_release move");
    }

    // M28 - GRCh38 primary assembly.
    [Test]
    public void Get_Grch38PrimaryAssembly_Size()
    {
        Assert.That(ResourceCatalog.Get("grch38.primary_assembly").Size, Is.EqualTo(845635028L), "Evidence inventory: 845635028 B");
    }

    // M28 - UniProt human reference proteome: size and the md5 published in the metalink.
    [Test]
    public void Get_UniprotHumanProteome_SizeMd5AndMetalink()
    {
        var d = ResourceCatalog.Get("uniprot.human.proteome");

        Assert.Multiple(() =>
        {
            Assert.That(d.Size, Is.EqualTo(7740211L), "Evidence S3.2 <size>");
            Assert.That(d.Checksum, Is.Not.Null, "the md5 is published in RELEASE.metalink (S3.2)");
            Assert.That(d.Checksum!.Algorithm, Is.EqualTo(ChecksumAlgorithm.Md5), "S3.2 hash type md5");
            Assert.That(d.Checksum.Digest, Is.EqualTo("90bbb81def853de76e402571f730d27c"), "S3.2 hash value");
            Assert.That(d.ManifestFormat, Is.EqualTo(ChecksumFormat.Metalink), "S3.2");
        });
    }

    // M28 - dbSNP build 157 GRCh38 VCF: 29.5 GB, never fetched by the tests.
    [Test]
    public void Get_DbsnpVcfGrch38_Size()
    {
        Assert.That(ResourceCatalog.Get("dbsnp.vcf.grch38").Size, Is.EqualTo(29552227779L), "Evidence S5.2: GCF_000001405.40.gz size");
    }

    // M28 - IEDB export: no checksum published, Range ignored (the server answers 200).
    [Test]
    public void Get_IedbMhcLigandFull_NoChecksumAndNoRangeResume()
    {
        var d = ResourceCatalog.Get("iedb.mhc_ligand_full");

        Assert.Multiple(() =>
        {
            Assert.That(d.Checksum, Is.Null, "Evidence S9.3: IEDB publishes no checksum");
            Assert.That(d.SupportsRangeResume, Is.False, "Evidence S9.2: IEDB ignores Range");
        });
    }

    // M28 - IPD-IMGT/HLA protein FASTA: BSD-tagged md5checksum.txt.
    [Test]
    public void Get_ImgthlaHlaProt_TaggedManifest()
    {
        Assert.That(ResourceCatalog.Get("imgthla.hla_prot").ManifestFormat, Is.EqualTo(ChecksumFormat.Tagged), "Evidence S7.1: md5checksum.txt is `MD5 (name) = hex`");
    }

    // Unknown ids are an error, not a null (TestSpec API comment).
    [Test]
    public void Get_UnknownId_ThrowsKeyNotFound()
    {
        Assert.That(() => ResourceCatalog.Get("no.such.resource"), NUnit.Framework.Throws.InstanceOf<KeyNotFoundException>(), "TestSpec section 2: KeyNotFoundException if unknown");
    }

    // The catalogue holds the inventory rows with unique ids.
    [Test]
    public void All_ContainsInventoryIds_Unique()
    {
        string[] ids = ["gencode.annotation.gtf", "gencode.pc_translations", "grch38.primary_assembly", "uniprot.human.proteome", "clinvar.vcf.grch38",
            "dbsnp.vcf.grch38", "iedb.mhc_ligand_full", "imgthla.hla_prot", "imgthla.hla_nuc", "mhcflurry.models_class1_presentation"];

        var all = ResourceCatalog.All.Select(d => d.Id).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(all, Is.Unique, "descriptor ids identify resources");
            Assert.That(all, Is.SupersetOf(ids), "Evidence 'Resource inventory' rows");
            Assert.That(all.Any(i => i.StartsWith("gnomad.exomes.vcf", StringComparison.Ordinal)), Is.True, "Evidence inventory: gnomad.exomes.vcf");
            Assert.That(all.Any(i => i.StartsWith("cosmic.", StringComparison.Ordinal)), Is.True, "Evidence inventory: cosmic.*");
        });
    }

    #endregion

    #region Get(string) - MHCflurry pin

    // M29 - MHCflurry presentation models: sha256 and size pinned together (downloads.yml, S10.2-3).
    [Test]
    public void Get_MhcflurryPresentationModels_Sha256AndSizePinned()
    {
        var d = ResourceCatalog.Get("mhcflurry.models_class1_presentation");

        Assert.Multiple(() =>
        {
            Assert.That(d.Checksum, Is.Not.Null, "S10.3: a pin is published");
            Assert.That(d.Checksum!.Algorithm, Is.EqualTo(ChecksumAlgorithm.Sha256), "S10.3");
            Assert.That(d.Checksum.Digest, Is.EqualTo("768e360832b3d45dfe9d5e8cde4ffcb90abdb87773ca65f3a86ba7cc20f614db"), "Evidence S10.2 sha256");
            Assert.That(d.Checksum.Size, Is.EqualTo(160356140L), "INV-10: the pin carries the size (S10.3)");
            Assert.That(d.Size, Is.EqualTo(160356140L), "Evidence S10.2 size");
            Assert.That(d.SupportsRangeResume, Is.True, "GitHub release assets honour Range (Evidence S10.5)");
        });
    }

    // M29 / INV-10 - sha256 without size, or size without sha256, is rejected (MHCflurry pins both or neither, S10.3).
    [Test]
    public void ChecksumPin_Sha256WithoutSize_OrSizeWithoutSha256_Rejected()
    {
        const string sha = "768e360832b3d45dfe9d5e8cde4ffcb90abdb87773ca65f3a86ba7cc20f614db";
        Assert.Multiple(() =>
        {
            Assert.That(() => new ChecksumPin(ChecksumAlgorithm.Sha256, sha, null), NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "sha256 without size (S10.3)");
            Assert.That(() => new ChecksumPin(ChecksumAlgorithm.Md5, "d41d8cd98f00b204e9800998ecf8427e", 160356140L), NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "size without sha256 (S10.3)");
            Assert.That(() => new ChecksumPin(ChecksumAlgorithm.Sha256, sha, 160356140L), NUnit.Framework.Throws.Nothing, "both together is the published form (S10.3)");
        });
    }

    #endregion

    #region Get(string) - licences

    // M30 - gnomAD is CC0 1.0 and redistributable (Evidence S6.1).
    [Test]
    public void Get_GnomadLicence_Cc0Redistributable()
    {
        var l = ResourceCatalog.All.First(d => d.Id.StartsWith("gnomad.exomes.vcf", StringComparison.Ordinal)).Licence;

        Assert.Multiple(() =>
        {
            Assert.That(l.Name, Does.Contain("CC0 1.0"), "Evidence S6.1");
            Assert.That(l.Redistributable, Is.True, "CC0 waives all rights (S6.1)");
        });
    }

    // M30 - IPD-IMGT/HLA is CC BY-ND; mirroring is discouraged and it is not freely redistributable (Evidence S7.5).
    [Test]
    public void Get_ImgthlaLicence_CcByNdNoMirroring()
    {
        var l = ResourceCatalog.Get("imgthla.hla_prot").Licence;

        Assert.Multiple(() =>
        {
            Assert.That(l.Name, Does.Contain("CC BY-ND"), "Evidence S7.5");
            Assert.That(l.MirroringDiscouraged, Is.True, "Evidence S7.5: do not mirror");
            Assert.That(l.Redistributable, Is.False, "ND forbids redistributing modified copies; the catalogue never bundles (S7.5)");
        });
    }

    // M30 - UniProt and IEDB are CC BY 4.0, MHCflurry is Apache-2.0.
    [Test]
    public void Get_OtherLicences_AsPublished()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ResourceCatalog.Get("uniprot.human.proteome").Licence.Name, Does.Contain("CC BY 4.0"), "Evidence S3.1");
            Assert.That(ResourceCatalog.Get("iedb.mhc_ligand_full").Licence.Name, Does.Contain("CC BY 4.0"), "Evidence S9.1");
            Assert.That(ResourceCatalog.Get("mhcflurry.models_class1_presentation").Licence.Name, Does.Contain("Apache-2.0"), "Evidence S10.1");
        });
    }

    // M30 - GENCODE is recorded as open access / EMBL-EBI terms and NOT as CC BY 4.0 (no CC BY text was found; Evidence Assumptions 1).
    [Test]
    public void Get_GencodeLicence_OpenAccessNotCcBy()
    {
        var l = ResourceCatalog.Gencode("gencode.annotation.gtf", 50).Licence;
        string text = l.Name + " | " + l.Statement;

        Assert.Multiple(() =>
        {
            Assert.That(text, Does.Contain("open access").IgnoreCase, "Evidence S2.2: the GENCODE sentence");
            Assert.That(text, Does.Not.Contain("CC BY"), "Evidence Assumptions 1: CC BY 4.0 must not be recorded without the EBI terms page");
        });
    }

    // M26 (descriptor half) - COSMIC is registration-only, never auto-downloaded, not redistributable (Evidence S8.1, S8.4).
    [Test]
    public void Get_CosmicDescriptors_RegistrationOnly()
    {
        var cosmic = ResourceCatalog.All.Where(d => d.Id.StartsWith("cosmic.", StringComparison.Ordinal)).ToList();

        Assert.That(cosmic, Is.Not.Empty, "Evidence inventory has cosmic.*");
        Assert.Multiple(() =>
        {
            foreach (var d in cosmic)
            {
                Assert.That(d.Licence.RequiresRegistration, Is.True, $"{d.Id}: Evidence S8.1");
                Assert.That(d.AutoDownloadAllowed, Is.False, $"{d.Id}: Evidence S8.4 (manual only)");
                Assert.That(d.Licence.Redistributable, Is.False, $"{d.Id}: Evidence S8.1");
            }
        });
    }

    #endregion

    #region Get(string) - gnomAD shards

    // C3 - the gnomAD exomes descriptor expands to 24 per-chromosome files (chr1-22, X, Y; Evidence S6.4).
    [Test]
    public void All_GnomadExomes_TwentyFourPerChromosomeDescriptors()
    {
        var shards = ResourceCatalog.All.Where(d => d.Id.StartsWith("gnomad.exomes.vcf", StringComparison.Ordinal)).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(shards, Has.Count.EqualTo(24), "Evidence S6.4: 22 autosomes + X + Y");
            foreach (string chr in Enumerable.Range(1, 22).Select(i => "chr" + i).Concat(["chrX", "chrY"]))
                Assert.That(shards.Any(d => d.FileName.Contains($".{chr}.", StringComparison.Ordinal)), Is.True, $"a shard file for {chr} (S6.4 pattern ...sites.{{chr}}.vcf.bgz)");
        });
    }

    #endregion
}
