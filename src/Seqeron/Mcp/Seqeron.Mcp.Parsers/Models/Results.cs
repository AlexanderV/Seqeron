namespace Seqeron.Mcp.Parsers.Tools;

// ========================
// Result Records
// ========================


public record FastaEntryResult(string Id, string? Description, string Sequence, int Length);
public record FastaParseResult(List<FastaEntryResult> Entries, int Count);
public record FastaFormatResult(string Fasta);
public record FastaWriteResult(string FilePath, int EntriesWritten, int TotalBases);
public record FastqRecordResult(string Id, string? Description, string Sequence, string QualityString, List<int> QualityScores, int Length);
public record FastqParseResult(List<FastqRecordResult> Entries, int Count);
public record FastqStatisticsResult(
    int TotalReads,
    long TotalBases,
    double MeanReadLength,
    double MeanQuality,
    int MinReadLength,
    int MaxReadLength,
    double Q20Percentage,
    double Q30Percentage,
    double GcContent);
public record FastqFilterResult(
    List<FastqRecordResult> Entries,
    int PassedCount,
    int TotalCount,
    double PassedPercentage);
public record FastqDetectEncodingResult(string Encoding, int Offset);
public record FastqEncodeQualityResult(string QualityString, int Length);
public record FastqPhredToErrorResult(int PhredScore, double ErrorProbability);
public record FastqErrorToPhredResult(double ErrorProbability, int PhredScore);
public record FastqTrimQualityResult(
    List<FastqRecordResult> Entries,
    int Count,
    long OriginalBases,
    long TrimmedBases,
    double TrimmedPercentage);
public record FastqTrimAdapterResult(
    List<FastqRecordResult> Entries,
    int Count,
    int ReadsWithAdapter,
    long OriginalBases,
    long TrimmedBases);
public record FastqFormatResult(string Fastq);
public record FastqWriteResult(string FilePath, int RecordsWritten, long TotalBases);
public record BedRecordResult(
    string Chrom,
    long ChromStart,
    long ChromEnd,
    long Length,
    string? Name = null,
    int? Score = null,
    string? Strand = null,
    long? ThickStart = null,
    long? ThickEnd = null,
    string? ItemRgb = null,
    int? BlockCount = null,
    List<long>? BlockSizes = null,
    List<long>? BlockStarts = null);
public record BedParseResult(List<BedRecordResult> Records, int Count);
public record BedFilterResult(
    List<BedRecordResult> Records,
    int PassedCount,
    int TotalCount,
    double PassedPercentage);
public record BedMergeResult(List<BedRecordResult> Records, int MergedCount, int OriginalCount);
public record BedIntersectResult(List<BedRecordResult> Records, int IntersectionCount, int CountA, int CountB);
public record VcfRecordResult(
    string Chrom,
    int Pos,
    string Id,
    string Ref,
    List<string> Alt,
    double? Qual,
    List<string> Filter,
    Dictionary<string, string> Info,
    string VariantType)
{
    /// <summary>INFO values split and percent-decoded ('.' as null); only when requested.</summary>
    public Dictionary<string, List<string?>>? InfoValues { get; init; }

    /// <summary>FORMAT keys; only the BCF / indexed VCF file tools fill it.</summary>
    public List<string>? Format { get; init; }

    /// <summary>One FORMAT key/value map per sample; only the BCF / indexed VCF file tools fill it.</summary>
    public List<Dictionary<string, string>>? Samples { get; init; }
}
public record VcfDiagnosticResult(int Line, string Kind, string Field, int? SampleIndex, bool RejectedByHtslib, string Message);
public record VcfValidateResult(bool Valid, int Count, List<VcfDiagnosticResult> Diagnostics);
public record FastqPositionResult(
    int Position,
    int Count,
    double Mean,
    int Median,
    int LowerQuartile,
    int UpperQuartile,
    int Percentile10,
    int Percentile90);
public record FastqPositionQualityResult(List<FastqPositionResult> Positions, int ReadCount);
public record FastqCombineOverlapResult(string Sequence, string Quality, int Length);
public record ContigRecordResult(string Accession, int Length, string Sequence, List<string> Diagnostics);
public record ContigAssembleResult(List<ContigRecordResult> Records, int Count);
public record VcfParseResult(List<VcfRecordResult> Records, int Count);
public record VcfStatisticsResult(
    int TotalVariants,
    int SnpCount,
    int IndelCount,
    int ComplexCount,
    int PassingCount,
    Dictionary<string, int> ChromosomeCounts,
    double? MeanQuality);
public record VcfFilterResult(
    List<VcfRecordResult> Records,
    int PassedCount,
    int TotalCount,
    double PassedPercentage);
public record VcfClassifyResult(string VariantType, int RefLength, int AltLength, int LengthDifference);
public record VcfIsSNPResult(bool IsSNP, string RefAllele, string AltAllele);
public record VcfIsIndelResult(bool IsIndel, bool IsInsertion, bool IsDeletion, string RefAllele, string AltAllele);
public record VcfVariantLengthResult(int Length, int RefLength, int AltLength);
public record VcfGenotypeCheckResult(bool Result, string Genotype, string CheckType);
public record VcfHasFlagResult(string Flag, int RecordsWithFlag, int TotalRecords, double Percentage);
public record VcfWriteResult(string FilePath, int RecordsWritten);
public record GffRecordResult(
    string Seqid,
    string Source,
    string Type,
    int Start,
    int End,
    int Length,
    double? Score,
    string Strand,
    int? Phase,
    Dictionary<string, string> Attributes,
    string? GeneName)
{
    /// <summary>The parsed Target attribute, or null.</summary>
    public GffTargetResult? Target { get; init; }

    /// <summary>The parsed Gap attribute, or null.</summary>
    public List<GffGapOperationResult>? Gap { get; init; }

    /// <summary>Gap operations placed on reference and target coordinates, or null when Target/Gap do not match the feature.</summary>
    public List<GffGapBlockResult>? GapBlocks { get; init; }
}
public record GffGapBlockResult(string Code, int Length, int? ReferenceStart, int? ReferenceEnd, int? TargetStart, int? TargetEnd);
public record GffTargetResult(string TargetId, int Start, int End, string? Strand);
public record GffGapOperationResult(string Code, int Length);
public record GffSequenceRegionResult(string Seqid, int Start, int End);
public record GffCommentResult(int RecordIndex, string Text);
public record GffSequenceResult(string Id, string? Description, string Sequence, int Length);
public record GffDocumentResult(
    string? Version,
    List<GffSequenceRegionResult> SequenceRegions,
    List<string> Directives,
    List<GffRecordResult> Records,
    List<GffCommentResult> Comments,
    List<GffSequenceResult> Sequences,
    int Count)
{
    /// <summary>Positions of the ## directives (sequence-region lines included).</summary>
    public List<GffDirectiveResult>? DirectivePositions { get; init; }
}
public record GffDirectiveResult(int RecordIndex, int CommentIndex, string Text);
public record GffConvertResult(string Content, string Format, int LinesWritten);
public record GffParseResult(List<GffRecordResult> Records, int Count);
public record GffStatisticsResult(
    int TotalFeatures,
    Dictionary<string, int> FeatureTypeCounts,
    List<string> SequenceIds,
    List<string> Sources,
    int GeneCount,
    int ExonCount);
public record GffFilterResult(
    List<GffRecordResult> Records,
    int PassedCount,
    int TotalCount,
    double PassedPercentage);
public record GenBankFeatureResult(
    string Key,
    int Start,
    int End,
    bool IsComplement,
    bool IsJoin,
    string RawLocation,
    Dictionary<string, string> Qualifiers)
{
    /// <summary>All values of repeatable qualifiers (db_xref, note, ...), in file order.</summary>
    public Dictionary<string, List<string>> QualifierValues { get; init; } = new();
}
public record GenBankRecordResult(
    string Locus,
    int SequenceLength,
    string MoleculeType,
    string Topology,
    string Division,
    string? Date,
    string Definition,
    string Accession,
    string Version,
    List<string> Keywords,
    string Organism,
    string Taxonomy,
    List<GenBankFeatureResult> Features,
    int ActualSequenceLength,
    string Sequence)
{
    public List<string> Accessions { get; init; } = new();
    public List<string> DbLinks { get; init; } = new();
    public string? Comment { get; init; }
    public string LengthUnit { get; init; } = "bp";
    /// <summary>CONTIG join() of a CON record, or null.</summary>
    public string? Contig { get; init; }
    /// <summary>Non-fatal inconsistencies (LOCUS length differs from the sequence).</summary>
    public List<string> Diagnostics { get; init; } = new();
}
public record GenBankParseResult(List<GenBankRecordResult> Records, int Count);
public record GenBankFeaturesResult(
    List<GenBankFeatureResult> Features,
    int Count,
    Dictionary<string, int> FeatureTypeCounts);
public record GenBankStatisticsResult(
    int RecordCount,
    int TotalFeatures,
    int TotalSequenceLength,
    Dictionary<string, int> FeatureTypeCounts,
    List<string> MoleculeTypes,
    List<string> Divisions,
    int GeneCount,
    int CdsCount);
public record LocationPartResult(int Start, int End, int Length);
public record GenBankLocationResult(
    int Start,
    int End,
    int Length,
    bool IsComplement,
    bool IsJoin,
    List<LocationPartResult> Parts,
    string RawLocation)
{
    public bool IsOrder { get; init; }
    public bool Is5PrimePartial { get; init; }
    public bool Is3PrimePartial { get; init; }
    public List<LocationSegmentResult> Segments { get; init; } = new();
}
public record LocationSegmentResult(
    int Start,
    int End,
    bool IsComplement,
    string? Accession,
    int? Version,
    bool IsBetween);
public record GenBankExtractSequenceResult(
    string Sequence,
    int Length,
    bool IsComplement,
    bool IsJoin,
    string Location);
public record EmblFeatureResult(
    string Key,
    int Start,
    int End,
    bool IsComplement,
    bool IsJoin,
    string RawLocation,
    Dictionary<string, string> Qualifiers)
{
    /// <summary>All values of repeatable qualifiers (db_xref, note, ...), in file order.</summary>
    public Dictionary<string, List<string>> QualifierValues { get; init; } = new();
}
public record EmblRecordResult(
    string Accession,
    string SequenceVersion,
    string DataClass,
    string MoleculeType,
    string Topology,
    string TaxonomicDivision,
    int SequenceLength,
    string Description,
    List<string> Keywords,
    string Organism,
    List<string> OrganismClassification,
    List<EmblFeatureResult> Features,
    int ActualSequenceLength,
    string Sequence)
{
    /// <summary>Primary accession followed by the secondary accessions.</summary>
    public List<string> Accessions { get; init; } = new();
    /// <summary>CO join() of a CON record, or null.</summary>
    public string? Construct { get; init; }
    /// <summary>Non-fatal inconsistencies (length, SQ composition, line occurrences).</summary>
    public List<string> Diagnostics { get; init; } = new();
}
public record EmblParseResult(List<EmblRecordResult> Records, int Count);
public record EmblFeaturesResult(
    List<EmblFeatureResult> Features,
    int Count,
    Dictionary<string, int> FeatureTypeCounts);
public record EmblStatisticsResult(
    int RecordCount,
    int TotalFeatures,
    int TotalSequenceLength,
    Dictionary<string, int> FeatureTypeCounts,
    List<string> MoleculeTypes,
    List<string> Divisions,
    int GeneCount,
    int CdsCount);

// SAM / PHYLIP / Clustal
public record SamHeaderLineResult(string RecordType, Dictionary<string, string> Fields, string? Comment);
public record SamReferenceResult(string Name, int Length);
public record SamTagResult(string Name, string Type, string Value);
public record SamRecordResult(
    string ReadName,
    int Flag,
    string ReferenceName,
    int Position,
    int MappingQuality,
    string Cigar,
    string MateReferenceName,
    int MatePosition,
    int TemplateLength,
    string Sequence,
    string Quality,
    List<SamTagResult> Tags);
public record SamParseResult(
    List<SamHeaderLineResult> Header,
    List<SamReferenceResult> References,
    List<SamRecordResult> Records,
    int Count,
    bool Truncated);
public record SamWriteResult(string FilePath, int HeaderLinesWritten, int RecordsWritten);
public record BgzfCompressResult(string OutputPath, long UncompressedBytes, long CompressedBytes);
public record TabixIndexResult(string IndexPath, string Format);
public record BcfWriteResult(string FilePath, int RecordsWritten, bool Compressed);
public record BigBedWriteResult(string FilePath, long ItemCount, int Chromosomes, int FieldCount, int DefinedFieldCount, int ZoomLevels);
public record AlignmentEntryInput(string Name, string Sequence);
public record AlignmentEntryResult(string Name, string Sequence, int Length);
public record AlignmentParseResult(List<AlignmentEntryResult> Entries, int Count);
public record PhylipWriteResult(string FilePath, int SequencesWritten, int AlignmentLength);

// bigBed / BCF / indexed VCF / tabix
public record BigBedChromosomeResult(string Name, long Size);
public record BigBedItemResult(string Chrom, long Start, long End, List<string> Rest);
public record BigBedReadResult(
    int Version,
    int FieldCount,
    int DefinedFieldCount,
    long ItemCount,
    string? AutoSql,
    List<BigBedChromosomeResult> Chromosomes,
    List<BigBedItemResult> Items,
    int Count,
    bool Truncated)
{
    /// <summary>Column names from the autoSql (or the standard BED names without one).</summary>
    public List<string>? FieldNames { get; init; }

    /// <summary>Fields that have their own name index.</summary>
    public List<string>? IndexedFields { get; init; }

    /// <summary>File-wide coverage-depth summary, or null when the file stores none.</summary>
    public BigBedTotalSummaryResult? TotalSummary { get; init; }

    /// <summary>Bases per record of each zoom level.</summary>
    public List<long>? ZoomReductionLevels { get; init; }

    /// <summary>The bigBedSummary values per bin (null = no data in the bin), when summaryBins was given.</summary>
    public List<double?>? Summary { get; init; }

    /// <summary>Column-definition problems of the returned items, when validate was asked for.</summary>
    public List<string>? ValidationErrors { get; init; }
}
public record BigBedTotalSummaryResult(long ValidCount, double Min, double Max, double Sum, double SumSquares);
public record VcfFileResult(
    string FileFormat,
    List<string> SampleNames,
    List<VcfRecordResult> Records,
    int Count,
    bool Truncated);
public record TabixQueryResult(
    List<string> SequenceNames,
    List<string> HeaderLines,
    List<string> Lines,
    int Count,
    bool Truncated);
