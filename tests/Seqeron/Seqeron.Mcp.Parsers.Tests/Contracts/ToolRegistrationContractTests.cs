using Seqeron.Mcp.Parsers.Tools;
using Seqeron.Mcp.Tests.Contracts;
using NUnit.Framework;

namespace Seqeron.Mcp.Parsers.Tests;

/// <summary>
/// Pins the Seqeron.Mcp.Parsers server's public MCP tool surface. Assertions live in
/// <see cref="ToolRegistrationContractTestsBase"/>; this fixture supplies the tool class and the
/// documented tool-name set.
/// </summary>
[TestFixture]
public sealed class ToolRegistrationContractTests : ToolRegistrationContractTestsBase
{
    protected override Type ToolsType => typeof(ParsersTools);

    protected override string[] ExpectedToolNames { get; } =
    {
        "bcf_read",
        "bcf_write",
        "bed_filter",
        "bed_intersect",
        "bed_merge",
        "bed_parse",
        "bgzf_compress",
        "bigbed_read",
        "bigbed_write",
        "clustal_parse",
        "contig_assemble",
        "embl_features",
        "embl_parse",
        "embl_statistics",
        "fasta_build_index",
        "fasta_fetch_region",
        "fasta_format",
        "fasta_parse",
        "fasta_write",
        "fastq_combine_overlap",
        "fastq_detect_encoding",
        "fastq_encode_quality",
        "fastq_error_to_phred",
        "fastq_filter",
        "fastq_format",
        "fastq_parse",
        "fastq_phred_to_error",
        "fastq_position_quality",
        "fastq_statistics",
        "fastq_trim_adapter",
        "fastq_trim_quality",
        "fastq_write",
        "genbank_extract_sequence",
        "genbank_features",
        "genbank_parse",
        "genbank_parse_location",
        "genbank_statistics",
        "gff_convert",
        "gff_document",
        "gff_filter",
        "gff_parse",
        "gff_statistics",
        "phylip_parse",
        "phylip_write",
        "sam_parse",
        "sam_write",
        "tabix_index",
        "tabix_query",
        "vcf_classify",
        "vcf_filter",
        "vcf_has_flag",
        "vcf_is_het",
        "vcf_is_hom_alt",
        "vcf_is_hom_ref",
        "vcf_is_indel",
        "vcf_is_snp",
        "vcf_parse",
        "vcf_query_region",
        "vcf_statistics",
        "vcf_validate",
        "vcf_variant_length",
        "vcf_write",
    };
}
