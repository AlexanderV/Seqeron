using System.Globalization;
using System.Text;
using System.Text.Json;
using Seqeron.Genomics.Core;

namespace Seqeron.Genomics.Metagenomics;

// `rgi bwt`: the reporting of RGI 6.0.8 (arpcard/rgi c3b6446, app/BWT.py) on the SAM of the read aligner, including the steps
// BWT.py delegates to samtools 1.19 (fixmate -m with sanitising, coordinate sort, idxstats, view), bedtools genomecov and
// bamtools.
public static partial class MetagenomicsAnalyzer
{
    /// <summary>Read aligner of <c>rgi bwt -a</c> that produced the SAM.</summary>
    public enum RgiBwtAligner
    {
        /// <summary>KMA (default); the report also uses KMA's <c>.res</c>, <c>.fsa</c> and <c>.vcf</c> files.</summary>
        Kma,

        /// <summary>Bowtie 2 (<c>--very-sensitive-local</c>).</summary>
        Bowtie2,

        /// <summary>BWA-MEM.</summary>
        Bwa,
    }

    /// <summary>The KMA result files <c>rgi bwt -a kma</c> reads besides the SAM.</summary>
    /// <param name="Res">Content of <c>.res</c> (depth per template).</param>
    /// <param name="Fsa">Content of <c>.fsa</c> (consensus sequences).</param>
    /// <param name="Vcf">Content of the decompressed <c>.vcf.gz</c>.</param>
    public sealed record RgiBwtKmaFiles(string Res, string Fsa, string Vcf);

    /// <summary>The two bowtie2 alignments of <c>rgi bwt --include_baits</c>.</summary>
    /// <param name="BaitsToGenesSam">Baits (<c>baits_reference.fasta</c>) aligned to the gene reference.</param>
    /// <param name="ReadsToBaitsSam">Reads aligned to the baits.</param>
    public sealed record RgiBwtBaits(string BaitsToGenesSam, string ReadsToBaitsSam);

    /// <summary>Options of <see cref="RgiBwtReport"/>.</summary>
    public sealed record RgiBwtOptions
    {
        /// <summary>Aligner that produced the SAM.</summary>
        public RgiBwtAligner Aligner { get; init; } = RgiBwtAligner.Kma;

        /// <summary><c>--include_other_models</c>: the gene table also lists genes without a protein homolog model.</summary>
        public bool IncludeOtherModels { get; init; }

        /// <summary><c>--include_wildcard</c>: content of <c>index-for-model-sequences.txt</c> (CARD Resistomes &amp; Variants), else null.</summary>
        public string? WildcardIndex { get; init; }

        /// <summary><c>--include_baits</c>: the bait alignments, else null.</summary>
        public RgiBwtBaits? Baits { get; init; }
    }

    /// <summary>A row of <c>allele_mapping_data.txt</c>.</summary>
    public sealed record RgiBwtAllele
    {
        /// <summary>Reference sequence name.</summary>
        public required string ReferenceSequence { get; init; }
        /// <summary>ARO term (model name).</summary>
        public required string AroTerm { get; init; }
        /// <summary>ARO accession.</summary>
        public required string AroAccession { get; init; }
        /// <summary>Model type.</summary>
        public required string ModelType { get; init; }
        /// <summary>"CARD" or "Resistomes &amp; Variants".</summary>
        public required string Database { get; init; }
        /// <summary>Reference allele source.</summary>
        public required string ReferenceAlleleSource { get; init; }
        /// <summary>"YES", "NO" or "no data".</summary>
        public required string ObservedInGenomes { get; init; }
        /// <summary>"YES", "NO" or "no data".</summary>
        public required string ObservedInPlasmids { get; init; }
        /// <summary>Observed pathogens (genus and species).</summary>
        public required IReadOnlyList<string> ObservedInPathogens { get; init; }
        /// <summary>Identity of the reference allele to the CARD reference protein (100 for canonical CARD).</summary>
        public double ReferenceAlleleIdentity { get; init; }
        /// <summary>Mapped reads (<c>samtools idxstats</c>).</summary>
        public int MappedReads { get; init; }
        /// <summary>Unmapped reads placed at the reference (mate mapped).</summary>
        public int UnmappedReads { get; init; }
        /// <summary>Percent of reference positions covered.</summary>
        public required string PercentCoverage { get; init; }
        /// <summary>Covered reference positions.</summary>
        public int CoveredLength { get; init; }
        /// <summary>Mean MAPQ, two decimals.</summary>
        public required string AverageMapq { get; init; }
        /// <summary>Other references the mates map to.</summary>
        public required IReadOnlyList<string> MatePairs { get; init; }
        /// <summary>Reference length.</summary>
        public int ReferenceLength { get; init; }
        /// <summary>AMR gene families.</summary>
        public required IReadOnlyList<string> GeneFamilies { get; init; }
        /// <summary>Drug classes.</summary>
        public required IReadOnlyList<string> DrugClasses { get; init; }
        /// <summary>Resistance mechanisms.</summary>
        public required IReadOnlyList<string> Mechanisms { get; init; }
        /// <summary>KMA depth (empty for other aligners).</summary>
        public required string Depth { get; init; }
        /// <summary>KMA VCF calls <c>REF POS ALT</c> (only with depth at least 5).</summary>
        public required string Snps { get; init; }
        /// <summary>KMA consensus (only with depth at least 5).</summary>
        public required string ConsensusDna { get; init; }
        /// <summary>Translation of the consensus (table 11).</summary>
        public required string ConsensusProtein { get; init; }
    }

    /// <summary>The reports of <c>rgi bwt</c>.</summary>
    /// <param name="Alleles">Rows of the allele table, in reference order (RGI's order depends on its thread pool).</param>
    /// <param name="AlleleMappingData"><c>allele_mapping_data.txt</c>.</param>
    /// <param name="GeneMappingData"><c>gene_mapping_data.txt</c>.</param>
    /// <param name="AlleleMappingJson"><c>allele_mapping_data.json</c>.</param>
    /// <param name="ReferenceMappingStats"><c>reference_mapping_stats.txt</c>.</param>
    /// <param name="OverallMappingStats"><c>overall_mapping_stats.txt</c> (<c>bamtools stats</c>).</param>
    /// <param name="ArtifactsMappingStats"><c>artifacts_mapping_stats.txt</c> (<c>samtools flagstat</c>).</param>
    /// <param name="BaitsMappingStats"><c>baits_mapping_stats.txt</c> (null without baits).</param>
    public sealed record RgiBwtResult(IReadOnlyList<RgiBwtAllele> Alleles, string AlleleMappingData, string GeneMappingData,
        string AlleleMappingJson, string ReferenceMappingStats, string OverallMappingStats, string ArtifactsMappingStats,
        string? BaitsMappingStats);

    /// <summary>
    /// The reports of <c>rgi bwt</c> from the alignment of the reads against a CARD reference (<c>card_reference.fasta</c> and its
    /// variants): read counts, coverage, MAPQ, mate-pair linkage, CARD annotation and, for KMA, depth, consensus and SNPs.
    /// </summary>
    /// <param name="sam">The aligner's SAM output (with <c>@SQ</c> header lines, pairs adjacent as the aligners write them).</param>
    /// <param name="cardJson">Content of CARD's <c>card.json</c>.</param>
    /// <param name="kma">The KMA files (required for <see cref="RgiBwtAligner.Kma"/>, else ignored).</param>
    /// <param name="options">Options.</param>
    /// <exception cref="ArgumentNullException">If <paramref name="sam"/> or <paramref name="cardJson"/> is null.</exception>
    /// <exception cref="ArgumentException">If <paramref name="kma"/> is missing for KMA.</exception>
    /// <exception cref="FormatException">If an input is malformed.</exception>
    public static RgiBwtResult RgiBwtReport(string sam, string cardJson, RgiBwtKmaFiles? kma = null, RgiBwtOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(sam);
        ArgumentNullException.ThrowIfNull(cardJson);
        options ??= new RgiBwtOptions();
        if (!Enum.IsDefined(options.Aligner))
            throw new ArgumentException($"Unknown aligner '{options.Aligner}'.", nameof(options));
        bool isKma = options.Aligner == RgiBwtAligner.Kma;
        if (isKma && kma is null)
            throw new ArgumentException("The KMA .res, .fsa and .vcf files are needed with the KMA aligner.", nameof(kma));

        var (references, records) = ReadRgiSam(sam);
        var reads = SortByCoordinate(FixMates(records, references));
        var models = ReadRgiBwtModels(cardJson);
        var variants = options.WildcardIndex is null ? null : ReadRgiWildcardIndex(options.WildcardIndex);
        var (baitRows, baitStats) = options.Baits is null ? (null, null) : RgiBaitStats(options.Baits);

        Dictionary<string, List<string>>? mutations = null;
        Dictionary<string, string>? depths = null, consensus = null;
        if (isKma)
        {
            mutations = ReadRgiVcf(kma!.Vcf);
            depths = ReadRgiRes(kma.Res);
            consensus = ReadRgiConsensus(kma.Fsa);
        }

        var byReference = references.Select(_ => new List<SamRead>()).ToArray();
        foreach (var read in reads)
        {
            if (read.Tid >= 0)
                byReference[read.Tid].Add(read);
        }

        var alleles = new List<RgiBwtAllele>();
        var json = new List<object?>();
        int referencesWithReads = 0;
        for (int tid = 0; tid < references.Count; tid++)
        {
            var placed = byReference[tid];
            int mapped = placed.Count(r => !r.Unmapped);
            if (mapped == 0)
                continue;
            referencesWithReads++;

            string name = references[tid].Name;
            var (model, modelId) = FindRgiModel(models, name);
            var (covered, length) = CoveredPositions(placed, references[tid].Length);
            if (model is null || covered == 0)
            {
                json.Add(null); // BWT.summary catches the exception and returns None
                continue;
            }

            // samtools view | cut | sort -s -n -k 1,1
            var ordered = placed.OrderBy(r => LeadingNumber(r.Name)).ToList();
            var matePairs = new List<string>();
            foreach (var read in ordered)
            {
                string mate = read.MateName(references);
                if (mate != "=" && !matePairs.Contains(mate) && !mate.Contains("ARO:" + model.Accession, StringComparison.Ordinal))
                    matePairs.Add(mate);
            }

            string mapq = (ordered.Sum(r => (double)r.Mapq) / ordered.Count).ToString("F2", CultureInfo.InvariantCulture);
            var annotation = RgiBwtOrigin(name, modelId, model, variants);
            if (annotation is null)
            {
                json.Add(null);
                continue;
            }

            string depth = string.Empty, snps = string.Empty, dna = string.Empty, protein = string.Empty;
            if (isKma)
            {
                if (!consensus!.TryGetValue(name, out var sequence) || TranslateRgiConsensus(sequence) is not { } translated)
                {
                    json.Add(new SortedDictionary<string, object?>(StringComparer.Ordinal)); // BWT.summary returns {}
                    continue;
                }

                (dna, protein) = (sequence, translated);
                depth = depths!.GetValueOrDefault(name, string.Empty);
                if (mutations!.TryGetValue(name, out var calls))
                    snps = string.Join("; ", calls);
            }

            double depthValue = 0;
            if (depth.Length != 0 && !double.TryParse(depth, NumberStyles.Float, CultureInfo.InvariantCulture, out depthValue))
                throw new FormatException($".res: bad depth '{depth}' of '{name}'.");
            if (depthValue < 5.0)
                snps = dna = protein = string.Empty;

            var bait = BaitCounts(baitRows, model.Accession);
            var allele = new RgiBwtAllele
            {
                ReferenceSequence = name,
                AroTerm = model.Name,
                AroAccession = model.Accession,
                ModelType = model.Type,
                Database = annotation.Database,
                ReferenceAlleleSource = annotation.Source,
                ObservedInGenomes = annotation.Genomes,
                ObservedInPlasmids = annotation.Plasmids,
                ObservedInPathogens = annotation.Pathogens,
                ReferenceAlleleIdentity = annotation.Identity,
                MappedReads = mapped,
                UnmappedReads = placed.Count - mapped,
                PercentCoverage = ((double)covered / length * 100).ToString("F2", CultureInfo.InvariantCulture),
                CoveredLength = covered,
                AverageMapq = mapq,
                MatePairs = matePairs,
                ReferenceLength = length,
                GeneFamilies = model.Category("AMR Gene Family"),
                DrugClasses = model.Category("Drug Class"),
                Mechanisms = model.Category("Resistance Mechanism"),
                Depth = depth,
                Snps = snps,
                ConsensusDna = dna,
                ConsensusProtein = protein,
            };
            alleles.Add(allele);
            json.Add(AlleleJson(allele, model, ordered, references, bait, (double)(length - covered) / length * 100));
        }

        var stats = new StringBuilder("**********************************************\nStats for Reference: \n")
            .Append("**********************************************\n\n")
            .Append(CultureInfo.InvariantCulture, $"how many reference terms (or ARO terms): {referencesWithReads}\n\n");
        return new RgiBwtResult(alleles, RgiAlleleTable(alleles), RgiGeneTable(alleles, options.IncludeOtherModels, baitRows),
            PyJson(json), stats.ToString(), BamtoolsStats(reads), SamtoolsFlagstat(reads), baitStats);
    }

    // ---- SAM, samtools fixmate / sort, bedtools genomecov -------------------------------------------------------------

    private sealed class SamRead
    {
        public required string Name;
        public int Flag, Tid, Pos, Mapq, MateTid = -1;
        public int ReferenceSpan; // M, D, N, =, X of the CIGAR
        public string Cigar = "*";
        public bool Unmapped => (Flag & 0x4) != 0;
        public bool Reverse => (Flag & 0x10) != 0;
        public int End => Unmapped || ReferenceSpan == 0 ? Pos + 1 : Pos + ReferenceSpan;

        public string MateName(IReadOnlyList<(string Name, int Length)> references)
        {
            if (MateTid < 0)
                return "*";
            return MateTid == Tid ? "=" : references[MateTid].Name;
        }
    }

    private static (List<(string Name, int Length)> References, List<SamRead> Reads) ReadRgiSam(string sam)
    {
        var references = new List<(string Name, int Length)>();
        var ids = new Dictionary<string, int>(StringComparer.Ordinal);
        var reads = new List<SamRead>();
        foreach (var raw in sam.Split('\n'))
        {
            string line = raw.TrimEnd('\r');
            if (line.Length == 0)
                continue;
            string[] f = line.Split('\t');
            if (line[0] == '@')
            {
                if (f[0] != "@SQ")
                    continue;
                string? name = f.Skip(1).FirstOrDefault(x => x.StartsWith("SN:", StringComparison.Ordinal))?[3..];
                string? length = f.Skip(1).FirstOrDefault(x => x.StartsWith("LN:", StringComparison.Ordinal))?[3..];
                if (name is null || !int.TryParse(length, NumberStyles.None, CultureInfo.InvariantCulture, out int n) || n <= 0
                    || !ids.TryAdd(name, references.Count))
                    throw new FormatException($"SAM: bad @SQ line '{line}'.");
                references.Add((name, n));
                continue;
            }

            if (f.Length < 11 || !int.TryParse(f[1], NumberStyles.None, CultureInfo.InvariantCulture, out int flag)
                || !int.TryParse(f[3], NumberStyles.None, CultureInfo.InvariantCulture, out int pos)
                || !int.TryParse(f[4], NumberStyles.None, CultureInfo.InvariantCulture, out int mapq))
                throw new FormatException($"SAM: bad record '{line}'.");
            // htslib sam_parse1: an unknown reference, position 0 or (mapped) no CIGAR make the record unmapped
            var read = new SamRead { Name = f[0], Flag = flag, Pos = pos - 1, Mapq = mapq, Tid = ReferenceId(f[2]) };
            if (read.Tid >= 0 && read.Pos < 0)
                read.Tid = -1;
            if (read.Tid < 0 || (f[5] == "*" && !read.Unmapped))
                read.Flag |= 0x4;
            if (f[5] != "*")
                read.ReferenceSpan = SamReferenceSpan(f[5]);
            read.Cigar = f[5];
            read.MateTid = f[6] == "=" ? read.Tid : ReferenceId(f[6]);
            if (!int.TryParse(f[7], NumberStyles.None, CultureInfo.InvariantCulture, out int matePos))
                throw new FormatException($"SAM: bad record '{line}'.");
            if (matePos == 0)
                read.MateTid = -1;
            reads.Add(read);
        }

        return (references, reads);

        int ReferenceId(string name) => name != "*" && ids.TryGetValue(name, out int id) ? id : -1;
    }

    private static int SamReferenceSpan(string cigar)
    {
        long span = 0, run = 0;
        foreach (char c in cigar)
        {
            if (char.IsAsciiDigit(c))
            {
                run = (run * 10) + (c - '0');
                if (run > int.MaxValue)
                    throw new FormatException($"SAM: bad CIGAR '{cigar}'.");
                continue;
            }

            if (c is 'M' or 'D' or 'N' or '=' or 'X')
                span += run;
            else if (c is not ('I' or 'S' or 'H' or 'P' or 'B'))
                throw new FormatException($"SAM: bad CIGAR '{cigar}'.");
            run = 0;
        }

        return (int)Math.Min(span, int.MaxValue / 2);
    }

    // bam_mate.c bam_sanitize (-z all) and bam_mating_core (fixmate -m): the changes visible to the reports.
    private static List<SamRead> FixMates(List<SamRead> reads, IReadOnlyList<(string Name, int Length)> references)
    {
        var output = new List<SamRead>(reads.Count);
        SamRead? previous = null;
        foreach (var current in reads)
        {
            Sanitize(current);
            if ((current.Flag & (0x100 | 0x800)) != 0)
            {
                output.Add(current); // secondary and supplementary records pass through
                continue;
            }

            if (previous is null)
            {
                previous = current;
                continue;
            }

            if (current.Name == previous.Name)
            {
                previous.Flag |= 0x1;
                current.Flag |= 0x1;
                SyncUnmapped(previous, current);
                SyncUnmapped(current, previous);
                SyncMate(previous, current);
                SyncMate(current, previous);
                if (!ProperlyPaired(previous, current))
                {
                    previous.Flag &= ~0x2;
                    current.Flag &= ~0x2;
                }

                output.Add(previous);
                output.Add(current);
                previous = null;
            }
            else
            {
                Single(previous);
                output.Add(previous);
                previous = current;
            }
        }

        if (previous is not null)
        {
            if (previous.Tid < 0 || previous.Pos < 0 || previous.Unmapped)
            {
                previous.Flag |= 0x4;
                previous.Tid = previous.Pos = -1;
            }

            Single(previous);
            output.Add(previous);
        }

        return output;

        void Sanitize(SamRead read)
        {
            if (read.Tid < 0)
            {
                read.Pos = -1;
                read.Flag |= 0x4;
            }
            else if (!read.Unmapped)
            {
                int length = references[read.Tid].Length;
                if (read.Pos < 0)
                    read.Flag |= 0x4;
                else if (read.Pos >= length)
                {
                    read.Flag |= 0x4;
                    read.Tid = read.Pos = -1;
                }
                else if (read.End > length)
                    read.ReferenceSpan = length - read.Pos;
            }

            if (read.Unmapped)
            {
                read.ReferenceSpan = 0;
                read.Mapq = 0;
            }
        }

        static void Single(SamRead read)
        {
            read.MateTid = -1;
            read.Flag &= ~(0x1 | 0x20 | 0x2);
        }

        static void SyncUnmapped(SamRead source, SamRead target)
        {
            if (target.Unmapped && !source.Unmapped)
                (target.Tid, target.Pos) = (source.Tid, source.Pos);
        }

        static void SyncMate(SamRead source, SamRead target)
        {
            target.MateTid = source.Tid;
            target.Flag = source.Reverse ? target.Flag | 0x20 : target.Flag & ~0x20;
            if (source.Unmapped)
                target.Flag |= 0x8;
        }

        static bool ProperlyPaired(SamRead a, SamRead b)
        {
            if (a.Unmapped || b.Unmapped || a.Tid != b.Tid)
                return false;
            int aPos = a.Reverse ? a.End : a.Pos, bPos = b.Reverse ? b.End : b.Pos;
            var (first, second) = aPos > bPos ? (b, a) : (a, b);
            return !first.Reverse && second.Reverse;
        }
    }

    // bam_sort.c, coordinate order: (tid, position, strand), stable; reads without reference last.
    private static List<SamRead> SortByCoordinate(List<SamRead> reads)
        => [.. reads.OrderBy(r => (uint)r.Tid).ThenBy(r => r.Pos + 1).ThenBy(r => r.Reverse)];

    // bedtools genomecov -ibam (GetBamBlocks breaking on D, not on N): positions of depth > 0 and the reference length
    private static (int Covered, int Length) CoveredPositions(List<SamRead> placed, int length)
    {
        var blocks = new List<(long From, long To)>();
        foreach (var read in placed.Where(r => !r.Unmapped))
        {
            long at = read.Pos, from = read.Pos, run = 0;
            foreach (char c in read.Cigar)
            {
                if (char.IsAsciiDigit(c))
                {
                    run = (run * 10) + (c - '0');
                    continue;
                }

                if (c is 'M' or 'N' or '=' or 'X')
                    at += run;
                else if (c == 'D')
                {
                    blocks.Add((from, at));
                    at += run;
                    from = at;
                }

                run = 0;
            }

            blocks.Add((from, at));
        }

        long covered = 0, reached = 0;
        foreach (var (from, to) in blocks.OrderBy(b => b.From))
        {
            long start = Math.Max(from, reached), end = Math.Min(to, length);
            if (end > start)
            {
                covered += end - start;
                reached = end;
            }
        }

        return ((int)covered, length);
    }

    // bam_stat.c (samtools flagstat, default format)
    private static string SamtoolsFlagstat(List<SamRead> reads)
    {
        var total = new long[2];
        var primary = new long[2];
        var secondary = new long[2];
        var supplementary = new long[2];
        var duplicates = new long[2];
        var primaryDuplicates = new long[2];
        var mapped = new long[2];
        var primaryMapped = new long[2];
        var paired = new long[2];
        var read1 = new long[2];
        var read2 = new long[2];
        var proper = new long[2];
        var bothMapped = new long[2];
        var singletons = new long[2];
        var otherReference = new long[2];
        var otherReferenceHigh = new long[2];
        foreach (var r in reads)
        {
            int w = (r.Flag & 0x200) != 0 ? 1 : 0;
            bool isMapped = !r.Unmapped, duplicate = (r.Flag & 0x400) != 0;
            total[w]++;
            if ((r.Flag & 0x100) != 0)
                secondary[w]++;
            else if ((r.Flag & 0x800) != 0)
                supplementary[w]++;
            else
            {
                primary[w]++;
                if ((r.Flag & 0x1) != 0)
                {
                    paired[w]++;
                    if ((r.Flag & 0x2) != 0 && isMapped)
                        proper[w]++;
                    if ((r.Flag & 0x40) != 0)
                        read1[w]++;
                    if ((r.Flag & 0x80) != 0)
                        read2[w]++;
                    if ((r.Flag & 0x8) != 0 && isMapped)
                        singletons[w]++;
                    if (isMapped && (r.Flag & 0x8) == 0)
                    {
                        bothMapped[w]++;
                        if (r.MateTid != r.Tid)
                        {
                            otherReference[w]++;
                            if (r.Mapq >= 5)
                                otherReferenceHigh[w]++;
                        }
                    }
                }

                if (isMapped)
                    primaryMapped[w]++;
                if (duplicate)
                    primaryDuplicates[w]++;
            }

            if (isMapped)
                mapped[w]++;
            if (duplicate)
                duplicates[w]++;
        }

        static string Percent(long n, long of)
            => of != 0 ? ((float)n / of * 100.0).ToString("F2", CultureInfo.InvariantCulture) + "%" : "N/A";
        var text = new StringBuilder("**********************************************\nStats for Artifacts: \n")
            .Append("**********************************************\n\n");
        void Line(long[] values, string label)
            => text.Append(CultureInfo.InvariantCulture, $"{values[0]} + {values[1]} {label}\n");
        void Share(long[] values, string label, long[] of)
            => Line(values, $"{label} ({Percent(values[0], of[0])} : {Percent(values[1], of[1])})");
        Line(total, "in total (QC-passed reads + QC-failed reads)");
        Line(primary, "primary");
        Line(secondary, "secondary");
        Line(supplementary, "supplementary");
        Line(duplicates, "duplicates");
        Line(primaryDuplicates, "primary duplicates");
        Share(mapped, "mapped", total);
        Share(primaryMapped, "primary mapped", primary);
        Line(paired, "paired in sequencing");
        Line(read1, "read1");
        Line(read2, "read2");
        Share(proper, "properly paired", paired);
        Line(bothMapped, "with itself and mate mapped");
        Share(singletons, "singletons", paired);
        Line(otherReference, "with mate mapped to a different chr");
        Line(otherReferenceHigh, "with mate mapped to a different chr (mapQ>=5)");
        return text.ToString();
    }

    // bamtools_stats.cpp (bamtools stats)
    private static string BamtoolsStats(List<SamRead> reads)
    {
        int count = reads.Count;
        int Flagged(int bit) => reads.Count(r => (r.Flag & bit) != 0);
        // std::cout << float: six significant digits
        static string Share(int n, int of)
            => of == 0 ? "-nan" : ((float)n / of * 100).ToString("G6", CultureInfo.InvariantCulture);
        var text = new StringBuilder("\n**********************************************\nStats for BAM file(s): \n")
            .Append("**********************************************\n\n")
            .Append(CultureInfo.InvariantCulture, $"Total reads:       {count}\n");
        void Line(string label, int n, int of)
            => text.Append(CultureInfo.InvariantCulture, $"{label}{n}\t({Share(n, of)}%)\n");
        Line("Mapped reads:      ", count - Flagged(0x4), count);
        Line("Forward strand:    ", count - Flagged(0x10), count);
        Line("Reverse strand:    ", Flagged(0x10), count);
        Line("Failed QC:         ", Flagged(0x200), count);
        Line("Duplicates:        ", Flagged(0x400), count);
        int paired = Flagged(0x1);
        Line("Paired-end reads:  ", paired, count);
        if (paired != 0)
        {
            var pairs = reads.Where(r => (r.Flag & 0x1) != 0).ToList();
            Line("'Proper-pairs':    ", pairs.Count(r => (r.Flag & 0x2) != 0), paired);
            Line("Both pairs mapped: ", pairs.Count(r => !r.Unmapped && (r.Flag & 0x8) == 0), paired);
            text.Append(CultureInfo.InvariantCulture, $"Read 1:            {pairs.Count(r => (r.Flag & 0x40) != 0)}\n");
            text.Append(CultureInfo.InvariantCulture, $"Read 2:            {pairs.Count(r => (r.Flag & 0x80) != 0)}\n");
            Line("Singletons:        ", pairs.Count(r => !r.Unmapped && (r.Flag & 0x8) != 0), paired);
        }

        return text.Append('\n').ToString();
    }

    // sort -n: the number at the start of the field, else 0
    private static decimal LeadingNumber(string text)
    {
        int i = 0;
        while (i < text.Length && text[i] is ' ' or '\t')
            i++;
        int start = i;
        if (i < text.Length && text[i] == '-')
            i++;
        while (i < text.Length && char.IsAsciiDigit(text[i]))
            i++;
        if (i < text.Length && text[i] == '.')
        {
            i++;
            while (i < text.Length && char.IsAsciiDigit(text[i]))
                i++;
        }

        return decimal.TryParse(text.AsSpan(start, i - start), NumberStyles.AllowLeadingSign | NumberStyles.AllowDecimalPoint,
            CultureInfo.InvariantCulture, out decimal value) ? value : 0;
    }

    // ---- CARD data ----------------------------------------------------------------------------------------------------

    private sealed class RgiBwtModel
    {
        public required string Id, Accession, Name, Type;
        public required List<(string Class, List<string> Names)> Categories;
        public required List<string> Taxa;

        public List<string> Category(string name) => Categories.FirstOrDefault(c => c.Class == name).Names ?? [];
    }

    private sealed record RgiBwtModels(Dictionary<string, RgiBwtModel> ById, Dictionary<string, RgiBwtModel> ByAccession);

    // BWT.get_model_details
    private static RgiBwtModels ReadRgiBwtModels(string cardJson)
    {
        var byId = new Dictionary<string, RgiBwtModel>(StringComparer.Ordinal);
        var byAccession = new Dictionary<string, RgiBwtModel>(StringComparer.Ordinal);
        try
        {
            using var document = JsonDocument.Parse(cardJson);
            foreach (var entry in document.RootElement.EnumerateObject())
            {
                if (entry.Name.Length == 0 || !entry.Name.All(char.IsAsciiDigit))
                    continue;
                var data = entry.Value;
                var taxa = new List<string>();
                if (data.TryGetProperty("model_sequences", out var sequences))
                {
                    foreach (var item in sequences.GetProperty("sequence").EnumerateObject())
                    {
                        string taxon = string.Join(' ', item.Value.GetProperty("NCBI_taxonomy").GetProperty("NCBI_taxonomy_name")
                            .GetString()!.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries).Take(2));
                        if (!taxa.Contains(taxon))
                            taxa.Add(taxon);
                    }
                }

                var categories = new List<(string Class, List<string> Names)>();
                foreach (var category in data.GetProperty("ARO_category").EnumerateObject())
                {
                    string type = category.Value.GetProperty("category_aro_class_name").GetString()!;
                    string name = category.Value.GetProperty("category_aro_name").GetString()!;
                    var names = categories.FirstOrDefault(c => c.Class == type).Names;
                    if (names is null)
                    {
                        names = [];
                        categories.Add((type, names));
                    }

                    if (!names.Contains(name))
                        names.Add(name);
                }

                var model = new RgiBwtModel
                {
                    Id = data.GetProperty("model_id").GetString()!,
                    Accession = data.GetProperty("ARO_accession").GetString()!,
                    Name = data.GetProperty("model_name").GetString()!,
                    Type = data.GetProperty("model_type").GetString()!,
                    Categories = categories,
                    Taxa = taxa,
                };
                byId[model.Id] = model;
                byAccession[model.Accession] = model;
            }
        }
        catch (Exception e) when (e is JsonException or KeyNotFoundException or InvalidOperationException)
        {
            throw new FormatException($"card.json: {e.Message}", e);
        }

        return new RgiBwtModels(byId, byAccession);
    }

    // BWT.get_model_id and the model lookup of summary
    private static (RgiBwtModel? Model, string ModelId) FindRgiModel(RgiBwtModels models, string hit)
    {
        string[] parts = hit.Split('|');
        bool direct = hit.StartsWith("Prevalence_Sequence_ID", StringComparison.Ordinal) || hit.StartsWith("ARO:", StringComparison.Ordinal);
        int at = direct ? 1 : 4;
        string[] pair = parts.Length > at ? parts[at].Split(':') : [];
        if (pair.Length < 2)
            throw new FormatException($"'{hit}' is not a CARD reference name.");
        if (direct)
            return (models.ById.GetValueOrDefault(pair[1]), pair[1]);
        var model = models.ByAccession.GetValueOrDefault(pair[1]);
        return (model, model?.Id ?? string.Empty);
    }

    private sealed record RgiVariantRecord(string Species, string DataType, string Criteria, string Identity);

    // BWT.get_variant_details on index-for-model-sequences.txt: model id -> prevalence sequence id -> accession
    private static Dictionary<string, Dictionary<string, List<(string Accession, RgiVariantRecord Record)>>> ReadRgiWildcardIndex(string text)
    {
        string[] lines = text.Replace("\r", string.Empty, StringComparison.Ordinal).Split('\n', StringSplitOptions.RemoveEmptyEntries);
        string[] header = lines.Length > 0 ? lines[0].Split('\t') : [];
        string[] wanted = ["prevalence_sequence_id", "model_id", "species_name", "ncbi_accession", "data_type", "rgi_criteria", "percent_identity"];
        // dask keeps the file order of the selected columns
        int[] columns = [.. wanted.Select(w => Array.IndexOf(header, w)).Order()];
        if (columns[0] < 0)
            throw new FormatException("index-for-model-sequences.txt: a column is missing.");
        var variants = new Dictionary<string, Dictionary<string, List<(string, RgiVariantRecord)>>>(StringComparer.Ordinal);
        foreach (var line in lines.Skip(1))
        {
            string[] all = line.Split('\t');
            if (all.Length <= columns[^1])
                throw new FormatException($"index-for-model-sequences.txt: short row '{line}'.");
            string[] row = [.. columns.Select(c => all[c])];
            string prevalence = Integer(row[0], line), model = Integer(row[1], line);
            string identity = double.TryParse(row[6], NumberStyles.Float, CultureInfo.InvariantCulture, out double pct)
                ? PyFloat(pct) : row[6];
            if (!variants.TryGetValue(model, out var sequences))
                variants[model] = sequences = new Dictionary<string, List<(string, RgiVariantRecord)>>(StringComparer.Ordinal);
            if (!sequences.TryGetValue(prevalence, out var accessions))
                sequences[prevalence] = accessions = [];
            var record = new RgiVariantRecord(row[2], row[4], row[5], identity);
            int at = accessions.FindIndex(a => a.Item1 == row[3]);
            if (at < 0)
                accessions.Add((row[3], record));
            else
                accessions[at] = (row[3], record);
        }

        return variants;

        static string Integer(string value, string line)
            => double.TryParse(value, NumberStyles.Float, CultureInfo.InvariantCulture, out double number)
                ? ((long)number).ToString(CultureInfo.InvariantCulture)
                : throw new FormatException($"index-for-model-sequences.txt: bad id in '{line}'.");
    }

    private sealed record RgiOriginAnnotation(string Database, string Source, string Genomes, string Plasmids, List<string> Pathogens,
        double Identity);

    // The database / origin part of BWT.summary; null: an exception (the reference is skipped)
    private static RgiOriginAnnotation? RgiBwtOrigin(string hit, string modelId, RgiBwtModel model,
        Dictionary<string, Dictionary<string, List<(string Accession, RgiVariantRecord Record)>>>? variants)
    {
        if (!hit.Contains("Prevalence_Sequence_ID", StringComparison.Ordinal))
            return new RgiOriginAnnotation("CARD", "CARD curation", "no data", "no data", [.. model.Taxa], 100.0);
        if (variants is null || !variants.TryGetValue(modelId, out var sequences))
            return new RgiOriginAnnotation("Resistomes & Variants", "CARD curation", "no data", "no data", [.. model.Taxa], 100.0);
        string prevalence = hit.Split('|')[0].Split(':')[^1];
        if (!sequences.TryGetValue(prevalence, out var accessions))
            return null;
        var dataTypes = new HashSet<string>(StringComparer.Ordinal);
        var pathogens = new List<string>();
        foreach (var (_, record) in accessions)
        {
            dataTypes.Add(record.DataType);
            // BWT.py tests the name with its quotes and adds it without them
            if (!pathogens.Contains(record.Species))
                pathogens.Add(record.Species.Replace("\"", string.Empty, StringComparison.Ordinal));
        }

        var last = accessions[^1].Record;
        // BWT.py empties the source when the identity is not a number
        bool numeric = double.TryParse(last.Identity, NumberStyles.Float, CultureInfo.InvariantCulture, out double identity);
        return new RgiOriginAnnotation("Resistomes & Variants",
            numeric ? $"In silico {last.Criteria} {last.Identity}% identity" : string.Empty,
            dataTypes.Contains("ncbi_chromosome") ? "YES" : "NO", dataTypes.Contains("ncbi_plasmid") ? "YES" : "NO", pathogens,
            numeric ? identity : 0.0);
    }

    // ---- KMA files ----------------------------------------------------------------------------------------------------

    private static Dictionary<string, List<string>> ReadRgiVcf(string vcf)
    {
        var calls = new Dictionary<string, List<string>>(StringComparer.Ordinal);
        foreach (var raw in vcf.Split('\n'))
        {
            string[] f = raw.TrimEnd('\r').Split('\t');
            if (f[0].Length == 0 || f[0].Contains('#'))
                continue;
            if (f.Length < 5)
                throw new FormatException($"VCF: short row '{raw}'.");
            if (!calls.TryGetValue(f[0], out var list))
                calls[f[0]] = list = [];
            list.Add(f[3].Trim() + f[1].Trim() + f[4].Trim());
        }

        return calls;
    }

    private static Dictionary<string, string> ReadRgiRes(string res)
    {
        var depths = new Dictionary<string, string>(StringComparer.Ordinal);
        foreach (var raw in res.Split('\n'))
        {
            string[] f = raw.TrimEnd('\r').Split('\t');
            if (f[0] == "#Template" || f[0].Length == 0)
                continue;
            if (f.Length < 9)
                throw new FormatException($".res: short row '{raw}'.");
            depths[f[0]] = f[8].Trim();
        }

        return depths;
    }

    // SeqIO.to_dict(SeqIO.parse(...)): the record id is the first word of the defline
    private static Dictionary<string, string> ReadRgiConsensus(string fsa)
    {
        var records = new Dictionary<string, string>(StringComparer.Ordinal);
        string? id = null;
        var sequence = new StringBuilder();
        foreach (var raw in fsa.Split('\n'))
        {
            string line = raw.Trim();
            if (line.StartsWith('>'))
            {
                Add();
                id = line[1..].Split((char[]?)null, 2, StringSplitOptions.RemoveEmptyEntries).FirstOrDefault() ?? string.Empty;
                sequence.Clear();
            }
            else if (id is not null)
                sequence.Append(line);
        }

        Add();
        return records;

        void Add()
        {
            if (id is not null && !records.TryAdd(id, sequence.ToString()))
                throw new FormatException($".fsa: duplicate record '{id}'.");
        }
    }

    // BWT.summary: pad with N, Biopython translate(table=11, cds=True), else cds=False; drop the padded residue.
    // Null when Biopython raises (a codon that is not IUPAC, e.g. with a gap).
    private static string? TranslateRgiConsensus(string consensus)
    {
        int trailing = consensus.Length % 3;
        string padded = trailing switch { 1 => consensus + "NN", 2 => consensus + "N", _ => consensus };
        string protein;
        try
        {
            var code = GeneticCode.GetByTableNumber(11);
            protein = Translator.Translate(padded, code).Sequence;
            if (protein.Length > 1 && protein[^1] == '*' && protein.IndexOf('*') == protein.Length - 1
                && code.IsStartCodon(padded[..3].ToUpperInvariant()))
                protein = "M" + protein[1..^1];
        }
        catch (ArgumentException)
        {
            return null;
        }

        return trailing != 0 && protein.Length > 0 ? protein[..^1] : protein;
    }

    // ---- baits --------------------------------------------------------------------------------------------------------

    private sealed record RgiBaitRow(string Name, string Term, int Baits, int WithReads, int Reads, string Mean, string Variation);

    // BWT.run (--include_baits) and probes_stats
    private static (List<RgiBaitRow> Rows, string Text) RgiBaitStats(RgiBwtBaits baits)
    {
        // samtools fixmate | view -F4 | cut -f 1,2,3 | sort -s -n -k 1,1
        static List<(string Name, int Flag, string Reference)> Mapped(string sam)
        {
            var (references, records) = ReadRgiSam(sam);
            return [.. FixMates(records, references).Where(r => !r.Unmapped)
                .OrderBy(r => LeadingNumber(r.Name))
                .Select(r => (r.Name, r.Flag, r.Tid < 0 ? "*" : references[r.Tid].Name))];
        }

        var genes = new Dictionary<string, List<string>>(StringComparer.Ordinal);
        foreach (var (name, flag, reference) in Mapped(baits.BaitsToGenesSam))
        {
            if (!genes.TryGetValue(reference, out var list))
                genes[reference] = list = [];
            list.Add(string.Create(CultureInfo.InvariantCulture, $"{name}|{flag}"));
        }

        var reads = Mapped(baits.ReadsToBaitsSam).Where(r => r.Reference.Contains("ARO", StringComparison.Ordinal)).ToList();
        var readsOfBait = new Dictionary<string, HashSet<string>>(StringComparer.Ordinal);
        foreach (var (name, flag, reference) in reads)
        {
            if (!readsOfBait.TryGetValue(reference, out var set))
                readsOfBait[reference] = set = new HashSet<string>(StringComparer.Ordinal);
            set.Add(string.Create(CultureInfo.InvariantCulture, $"{name}|{flag}"));
        }

        var terms = new List<(string Term, string Name)>();
        foreach (var (_, _, probe) in reads)
        {
            string[] parts = probe.Split('|');
            if (parts.Length < 6)
                throw new FormatException($"'{probe}' is not a CARD bait name.");
            string term = parts[4];
            bool ok = genes.Any(g => g.Key.Contains(term, StringComparison.Ordinal)
                && g.Value.Any(s => s.Contains(probe, StringComparison.Ordinal)));
            if (ok && !terms.Any(t => t.Term == term))
                terms.Add((term, parts[5]));
        }

        var rows = new List<RgiBaitRow>();
        var text = new StringBuilder(CsvLine(["ARO Term", "ARO Accession", "Number of Baits", "Number of Mapped Baits with Reads",
            "Number of Reads Mapped to Baits", "Average Number of reads per Bait", "Number of reads per Bait Coefficient of Variation (%)"]));
        foreach (var (term, name) in terms)
        {
            var gene = genes.First(g => g.Key.Contains(term, StringComparison.Ordinal));
            // data_out: one entry per distinct "bait|flag" of the gene, with the number of reads of that bait
            var sample = gene.Value.Distinct(StringComparer.Ordinal)
                .Select(k => readsOfBait.TryGetValue(k[..k.LastIndexOf('|')], out var set) ? set.Count : 0).ToList();
            double mean = sample.Average();
            double deviation = sample.Count < 2 ? 0 : Math.Sqrt(sample.Sum(x => (x - mean) * (x - mean)) / (sample.Count - 1));
            var row = new RgiBaitRow(name, term, sample.Count, sample.Count(x => x > 0), sample.Sum(),
                mean.ToString("F2", CultureInfo.InvariantCulture),
                (mean > 0 ? deviation / mean * 100 : 0).ToString("F2", CultureInfo.InvariantCulture));
            rows.Add(row);
            text.Append(CsvLine([row.Name, row.Term, Count(row.Baits), Count(row.WithReads), Count(row.Reads), row.Mean, row.Variation]));
        }

        return (rows, text.ToString());
    }

    private static string Count(int value) => value.ToString(CultureInfo.InvariantCulture);

    // BWT.baits_reads_counts: columns 2, 3, 4 and 6 of the first bait row whose term contains the accession
    private static (object Baits, object WithReads, object Coverage, object Variation) BaitCounts(List<RgiBaitRow>? rows, string accession)
    {
        var row = rows?.FirstOrDefault(r => r.Term.Contains(accession, StringComparison.Ordinal));
        return row is null ? (0, 0, 0, 0) : (Count(row.Baits), Count(row.WithReads), Count(row.Reads), row.Variation);
    }

    // ---- reports ------------------------------------------------------------------------------------------------------

    // csv.writer(dialect="excel", delimiter="\t")
    private static string CsvLine(IEnumerable<string> fields)
        => string.Join('\t', fields.Select(f => f.AsSpan().IndexOfAny("\t\"\r\n") < 0 ? f
            : "\"" + f.Replace("\"", "\"\"", StringComparison.Ordinal) + "\"")) + "\r\n";

    private static IEnumerable<string> LowerSorted(IEnumerable<string> values)
        => values.OrderBy(v => v.ToLowerInvariant(), StringComparer.Ordinal);

    private static string RgiAlleleTable(List<RgiBwtAllele> alleles)
    {
        var text = new StringBuilder(CsvLine(["Reference Sequence", "ARO Term", "ARO Accession", "Reference Model Type", "Reference DB",
            "Reference Allele Source", "Resistomes & Variants: Observed in Genome(s)", "Resistomes & Variants: Observed in Plasmid(s)",
            "Resistomes & Variants: Observed Pathogen(s)", "Completely Mapped Reads", "Mapped Reads with Flanking Sequence",
            "All Mapped Reads", "Percent Coverage", "Length Coverage (bp)", "Average MAPQ (Completely Mapped Reads)", "Mate Pair Linkage",
            "Reference Length", "AMR Gene Family", "Drug Class", "Resistance Mechanism", "Depth", "SNPs", "Consensus Sequence DNA",
            "Consensus Sequence Protein"]));
        foreach (var a in alleles)
        {
            text.Append(CsvLine([a.ReferenceSequence, a.AroTerm, a.AroAccession, a.ModelType, a.Database, a.ReferenceAlleleSource,
                a.ObservedInGenomes, a.ObservedInPlasmids, string.Join("; ", a.ObservedInPathogens), Count(a.MappedReads),
                Count(a.UnmappedReads), Count(a.MappedReads + a.UnmappedReads), a.PercentCoverage, Count(a.CoveredLength), a.AverageMapq,
                string.Join("; ", a.MatePairs), Count(a.ReferenceLength), string.Join("; ", LowerSorted(a.GeneFamilies)),
                string.Join("; ", LowerSorted(a.DrugClasses)), string.Join("; ", LowerSorted(a.Mechanisms)), a.Depth, a.Snps,
                a.ConsensusDna, a.ConsensusProtein]));
        }

        return text.ToString();
    }

    private static string RgiGeneTable(List<RgiBwtAllele> alleles, bool includeOtherModels, List<RgiBaitRow>? baits)
    {
        var text = new StringBuilder(CsvLine(["ARO Term", "ARO Accession", "Reference Model Type", "Reference DB", "Alleles with Mapped Reads",
            "Reference Allele(s) Identity to CARD Reference Protein (%)", "Resistomes & Variants: Observed in Genome(s)",
            "Resistomes & Variants: Observed in Plasmid(s)", "Resistomes & Variants: Observed Pathogen(s)", "Completely Mapped Reads",
            "Mapped Reads with Flanking Sequence", "All Mapped Reads", "Average Percent Coverage", "Average Length Coverage (bp)",
            "Average MAPQ (Completely Mapped Reads)", "Number of Mapped Baits", "Number of Mapped Baits with Reads",
            "Average Number of reads per Bait", "Number of reads per Bait Coefficient of Variation (%)",
            "Number of reads mapping to baits and mapping to complete gene",
            "Number of reads mapping to baits and mapping to complete gene (%)", "Mate Pair Linkage (# reads)", "Reference Length",
            "AMR Gene Family", "Drug Class", "Resistance Mechanism"]));
        foreach (var gene in alleles.GroupBy(a => a.AroAccession, StringComparer.Ordinal))
        {
            var rows = gene.ToList();
            var first = rows[0];
            List<string> types = Distinct(rows.Select(r => r.ModelType));
            if (!includeOtherModels && !types.Contains("protein homolog model"))
                continue;

            var pathogens = new List<string>(first.ObservedInPathogens);
            foreach (string p in rows.Skip(1).SelectMany(r => r.ObservedInPathogens))
            {
                if (!pathogens.Contains(p))
                    pathogens.Add(p);
            }

            var linked = new List<string>();
            var counts = new Dictionary<string, int>(StringComparer.Ordinal);
            foreach (string mate in rows.SelectMany(r => r.MatePairs).Where(m => m != "*"))
            {
                string? key = MatePairKey(mate);
                if (key is null)
                    continue;
                if (!counts.ContainsKey(key))
                    linked.Add(key);
                counts[key] = counts.GetValueOrDefault(key) + 1;
            }

            var matePairs = linked.Where(k => k != gene.Key.Replace(' ', '_') && k != first.AroTerm)
                .Select(k => string.Create(CultureInfo.InvariantCulture, $"{k} ({counts[k]})"));

            double lowest = rows.Min(r => r.ReferenceAlleleIdentity), highest = rows.Max(r => r.ReferenceAlleleIdentity);
            string range = IdentityRange(lowest, highest);
            var bait = BaitCounts(baits, gene.Key);

            static string Sum(IEnumerable<int> values) => values.Sum(v => (double)v).ToString("F2", CultureInfo.InvariantCulture);
            static string Mean(IEnumerable<string> values)
                => values.Average(v => double.Parse(v, CultureInfo.InvariantCulture)).ToString("F2", CultureInfo.InvariantCulture);
            string Join(Func<RgiBwtAllele, IReadOnlyList<string>> get) => string.Join("; ", LowerSorted(Distinct(rows.SelectMany(get))));

            text.Append(CsvLine([first.AroTerm, gene.Key, string.Join("; ", types), string.Join("; ", Distinct(rows.Select(r => r.Database))),
                Count(rows.Count), range, Observed(rows.Select(r => r.ObservedInGenomes)), Observed(rows.Select(r => r.ObservedInPlasmids)),
                string.Join("; ", pathogens), Sum(rows.Select(r => r.MappedReads)), Sum(rows.Select(r => r.UnmappedReads)),
                Sum(rows.Select(r => r.MappedReads + r.UnmappedReads)), Mean(rows.Select(r => r.PercentCoverage)),
                Mean(rows.Select(r => Count(r.CoveredLength))), Mean(rows.Select(r => r.AverageMapq)),
                string.Create(CultureInfo.InvariantCulture, $"{bait.Baits}"), string.Create(CultureInfo.InvariantCulture, $"{bait.WithReads}"),
                string.Create(CultureInfo.InvariantCulture, $"{bait.Coverage}"), string.Create(CultureInfo.InvariantCulture, $"{bait.Variation}"),
                "N/A", "N/A", string.Join("; ", matePairs), string.Join("; ", rows.Select(r => Count(r.ReferenceLength))),
                Join(r => r.GeneFamilies), Join(r => r.DrugClasses), Join(r => r.Mechanisms)]));
        }

        return text.ToString();

        static List<string> Distinct(IEnumerable<string> values) => [.. values.Distinct(StringComparer.Ordinal)];

        static string Observed(IEnumerable<string> values)
        {
            var list = values.ToList();
            if (list.Contains("YES"))
                return "YES";
            return list.Contains("no data") ? "no data" : "NO";
        }

        static string IdentityRange(double lowest, double highest)
        {
            if (highest <= 0.0)
                return string.Empty;
            return lowest > 0.0 && highest > lowest ? $"{PyFloat(lowest)} - {PyFloat(highest)}" : PyFloat(highest);
        }

        static string? MatePairKey(string mate)
        {
            string[] parts = mate.Split('|');
            if (parts.Length == 7)
                return parts[5];
            if (parts.Length != 4)
                return null;
            string[] pair = parts[2].Split(':');
            return pair.Length > 1 ? pair[1] : null;
        }
    }

    // One entry of allele_mapping_data.json
    private static SortedDictionary<string, object?> AlleleJson(RgiBwtAllele a, RgiBwtModel model, List<SamRead> placed,
        IReadOnlyList<(string Name, int Length)> references, (object Baits, object WithReads, object Coverage, object Variation) bait,
        double uncoveredPercent)
    {
        static SortedDictionary<string, object?> Object(params (string Key, object? Value)[] members)
        {
            var result = new SortedDictionary<string, object?>(StringComparer.Ordinal);
            foreach (var (key, value) in members)
                result[key] = value;
            return result;
        }

        var resistomes = Object([.. model.Categories.Select(c => (c.Class, (object?)c.Names.Cast<object?>().ToList()))]);
        foreach (string required in new[] { "AMR Gene Family", "Drug Class", "Resistance Mechanism" })
            resistomes.TryAdd(required, new List<object?>());

        var alignments = placed.Select(r => (object?)Object(("qname", r.Name), ("flag", Count(r.Flag)),
            ("rname", r.Tid < 0 ? "*" : references[r.Tid].Name), ("pos", Count(r.Pos + 1)), ("mapq", Count(r.Mapq)),
            ("mrnm", r.MateName(references)))).ToList();
        return Object(("id", a.ReferenceSequence), ("cvterm_name", a.AroTerm), ("aro_accession", a.AroAccession),
            ("model_type", a.ModelType), ("database", a.Database), ("reference_allele_source", a.ReferenceAlleleSource),
            ("observed_in_genomes", a.ObservedInGenomes), ("observed_in_plasmids", a.ObservedInPlasmids),
            ("observed_in_pathogens", a.ObservedInPathogens.Cast<object?>().ToList()),
            ("range_of_reference_allele_source", a.ReferenceAlleleIdentity),
            ("reads", Object(("mapped", Count(a.MappedReads)), ("unmapped", Count(a.UnmappedReads)),
                ("all", Count(a.MappedReads + a.UnmappedReads)))),
            ("alignments", alignments), ("mapq_average", a.AverageMapq), ("number_of_mapped_baits", bait.Baits),
            ("number_of_mapped_baits_with_reads", bait.WithReads), ("average_bait_coverage", bait.Coverage),
            ("bait_coverage_coefficient_of_variation", bait.Variation), ("mate_pair", a.MatePairs.Cast<object?>().ToList()),
            ("percent_coverage", Object(("covered", a.PercentCoverage),
                ("uncovered", uncoveredPercent.ToString("F2", CultureInfo.InvariantCulture)))),
            ("length_coverage", Object(("covered", Count(a.CoveredLength)), ("uncovered", Count(a.ReferenceLength - a.CoveredLength)))),
            ("reference", Object(("sequence_length", Count(a.ReferenceLength)))), ("mutation", "N/A"), ("resistomes", resistomes),
            ("predicted_pathogen", "N/A"), ("depth", a.Depth), ("snps", a.Snps), ("consensus_sequence_dna", a.ConsensusDna),
            ("consensus_sequence_protein", a.ConsensusProtein));
    }

    // json.dumps(value, sort_keys=True) for strings, numbers, lists and dictionaries
    private static string PyJson(object? value)
    {
        var text = new StringBuilder();
        Write(value);
        return text.ToString();

        void Write(object? item)
        {
            switch (item)
            {
                case null:
                    text.Append("null");
                    break;
                case string s:
                    String(s);
                    break;
                case int i:
                    text.Append(i.ToString(CultureInfo.InvariantCulture));
                    break;
                case double d:
                    text.Append(PyFloat(d));
                    break;
                case SortedDictionary<string, object?> map:
                    text.Append('{');
                    bool firstMember = true;
                    foreach (var (key, member) in map)
                    {
                        if (!firstMember)
                            text.Append(", ");
                        firstMember = false;
                        String(key);
                        text.Append(": ");
                        Write(member);
                    }

                    text.Append('}');
                    break;
                case List<object?> list:
                    text.Append('[');
                    for (int k = 0; k < list.Count; k++)
                    {
                        if (k > 0)
                            text.Append(", ");
                        Write(list[k]);
                    }

                    text.Append(']');
                    break;
                default:
                    throw new InvalidOperationException($"No JSON form for {item.GetType()}.");
            }
        }

        void String(string s)
        {
            text.Append('"');
            foreach (char c in s)
            {
                _ = c switch
                {
                    '"' => text.Append("\\\""),
                    '\\' => text.Append("\\\\"),
                    '\n' => text.Append("\\n"),
                    '\r' => text.Append("\\r"),
                    '\t' => text.Append("\\t"),
                    '\b' => text.Append("\\b"),
                    '\f' => text.Append("\\f"),
                    < ' ' or > '~' => text.Append(CultureInfo.InvariantCulture, $"\\u{(int)c:x4}"),
                    _ => text.Append(c),
                };
            }

            text.Append('"');
        }
    }
}
