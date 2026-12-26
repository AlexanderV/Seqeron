# Seqeron.Mcp.Parsers

MCP server — **FASTA/FASTQ/GenBank/EMBL/GFF/BED/VCF parsing, conversion and quality utilities.**

Exposes **62 tools** — the same validated `Seqeron.Genomics` algorithms as the C# API, callable over
MCP. Every tool carries an explicit JSON input/output schema and a Schema+Binding test, with a
per-tool doc under [`docs/mcp/tools/parsers/`](../../../../docs/mcp/tools/parsers). Rollout status:
[`docs/mcp/MCP_STATUS.md`](../../../../docs/mcp/MCP_STATUS.md).

## Run

```bash
dotnet run --project Seqeron.Mcp.Parsers
```

Register it in any MCP client as a stdio server (`command: dotnet`, `args: ["run","--project","Seqeron.Mcp.Parsers"]`). New to MCP? The [hub guide](../../../../docs/mcp/README.md) lists all 11 servers and how to wire them up.

## Tools (62)

| Tool | Description |
|------|-------------|
| `bcf_read` | Read a BCF 2.2 file (BGZF, gzip or uncompressed) into the records vcf_parse would give for its VCF text, with FORMAT and sample values. |
| `bcf_write` | Encode VCF text as a BCF 2.2 file, as bcftools view -Ob. |
| `bed_filter` | Filter BED records by chromosome, region, strand, length, or score. |
| `bed_intersect` | Find intersecting regions between two BED datasets. |
| `bed_merge` | Merge overlapping BED records into single intervals. |
| `bed_parse` | Parse BED format content into genomic region records. |
| `bgzf_compress` | Compress a file in BGZF (bgzip format). |
| `bigbed_read` | Read a bigBed file: header, chromosomes, autoSql and items (0-based, half-open), either all or those overlapping a region, as bigBedToBed -chrom -start -end. |
| `bigbed_write` | Convert sorted BED text to a bigBed file, as bedToBigBed. |
| `clustal_parse` | Parse a Clustal alignment (Biopython 'clustal'): CLUSTAL-compatible header, blocks of 'name sequence [count]' lines; residues are kept as written. |
| `contig_assemble` | Build the sequence of GenBank CONTIG / EMBL CO records from supplied referenced sequences. |
| `embl_features` | Extract features from EMBL records by feature type (gene, CDS, mRNA, etc.). |
| `embl_parse` | Parse EMBL flat file format into structured records. |
| `embl_statistics` | Calculate statistics for EMBL records. |
| `fasta_format` | Format sequence(s) to FASTA string. |
| `fasta_parse` | Parse FASTA format string into sequence entries. |
| `fasta_write` | Write sequence(s) to a FASTA file. |
| `fastq_combine_overlap` | Combine two aligned read-pair overlap segments (FLASH rule). |
| `fastq_detect_encoding` | Detect quality score encoding from FASTQ quality string. |
| `fastq_encode_quality` | Encode Phred quality scores to a quality string. |
| `fastq_error_to_phred` | Convert error probability to Phred quality score. |
| `fastq_filter` | Filter FASTQ reads by minimum average quality score. |
| `fastq_format` | Format a single FASTQ record to string format. |
| `fastq_parse` | Parse FASTQ format string into sequence entries with quality scores. |
| `fastq_phred_to_error` | Convert Phred quality score to error probability. |
| `fastq_position_quality` | Per-position quality distribution (FastQC per-base statistics). |
| `fastq_statistics` | Calculate quality statistics for FASTQ data. |
| `fastq_trim_adapter` | Trim adapter sequences from FASTQ reads. |
| `fastq_trim_quality` | Trim low-quality bases from both ends of FASTQ reads. |
| `fastq_write` | Write FASTQ records to a file. |
| `genbank_extract_sequence` | Extract a subsequence from a GenBank record based on a feature location string. |
| `genbank_features` | Extract features from GenBank records by feature type (gene, CDS, mRNA, etc.). |
| `genbank_parse` | Parse GenBank flat file format into structured records. |
| `genbank_parse_location` | Parse a GenBank feature location string into its components. |
| `genbank_statistics` | Calculate statistics for GenBank records. |
| `gff_convert` | Rewrite GFF/GTF as GFF3, GTF (gene_id/transcript_id from ID/Parent) or GFF2. |
| `gff_document` | Parse a whole GFF3 document: directives, comments, features and ##FASTA. |
| `gff_filter` | Filter GFF/GTF records by feature type, sequence ID, or genomic region. |
| `gff_parse` | Parse GFF3/GTF format content into feature records. |
| `gff_statistics` | Calculate statistics for GFF/GTF annotations. |
| `phylip_parse` | Parse a PHYLIP alignment (Biopython 'phylip', 'phylip-sequential', 'phylip-relaxed' layouts). |
| `phylip_write` | Write aligned sequences to a PHYLIP file as Biopython's writers do. |
| `sam_parse` | Parse SAM text (SAMv1): header lines, @SQ reference dictionary, and alignment records with all 11 mandatory fields and optional TAG:TYPE:VALUE fields. |
| `sam_write` | Validate SAM text (SAMv1) and write header and alignment records to a file (LF line ends). |
| `tabix_index` | Build the tabix or CSI index of a sorted BGZF file. |
| `tabix_query` | Lines of a BGZF-compressed, tabix/CSI-indexed tab-delimited file (BED, GFF, SAM, VCF or generic) that overlap a region, as tabix file seq:start-end (1-based, inclusive, whatever the file's own convention), with the header lines and indexed sequence names. |
| `vcf_classify` | Classify variant type for a VCF record. |
| `vcf_filter` | Filter VCF variants by type, quality, chromosome, or PASS status. |
| `vcf_has_flag` | Check if a VCF INFO field flag is present. |
| `vcf_is_het` | Check if a genotype is heterozygous (different alleles). |
| `vcf_is_hom_alt` | Check if a genotype is homozygous alternate (e.g., 1/1, 2/2). |
| `vcf_is_hom_ref` | Check if a genotype is homozygous reference (0/0 or 0|0). |
| `vcf_is_indel` | Check if a variant is an indel (insertion or deletion). |
| `vcf_is_snp` | Check if a variant is a SNP (Single Nucleotide Polymorphism). |
| `vcf_parse` | Parse VCF (Variant Call Format) content into variant records. |
| `vcf_query_region` | Records of a BGZF-compressed VCF (.tbi/.csi) or BCF (.csi) file that overlap a region, as bcftools view -r chrom:start-end (1-based, inclusive). |
| `vcf_statistics` | Calculate statistics for VCF variants. |
| `vcf_validate` | Check VCF data lines against VCF 4.3. |
| `vcf_variant_length` | Get the length difference of a variant (absolute difference between ref and alt lengths). |
| `vcf_write` | Write VCF records to a file. |
