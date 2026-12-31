using System.Globalization;
using System.Text;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Annotation;

// EPIGEN-CHROM-001 — `macs3 callvar` (MACS3 3.1.0, the SAPPER variant caller of Tao Liu): SNVs and small indels in peak regions from a ChIP-seq / ATAC-seq
// treatment alignment and an optional control alignment, `--fermi auto|on|off` (the local assembly is in EpigeneticsAnalyzer.CallVariants.Fermi.cs / FermiLiteAssembler*.cs).
//   Commands/callvar_cmd.py           : run (peak loop, header, VCF rows), call_variants_at_range
//   IO/BAM.py                         : BAMaccessor.get_reads_in_region, __fw_binary_parse (read filters, MD tag, duplicate cap -D)
//   Signal/ReadAlignment.py           : get_REFSEQ, get_n_edits, get_variant_bq_by_ref_pos
//   Signal/RACollection.py            : RACollection (reference reconstruction from MD, remove_outliers, get_PosReadsInfo_ref_pos)
//   Signal/PosReadsInfo.py            : add_T / add_C, update_top_alleles, call_GT, toVariant
//   Signal/VariantStat.py             : CalModel_Homo, CalModel_Heter_noAS, CalModel_Heter_AS, GreedyMaxFunction*, calculate_ln
//   Signal/PeakVariants.py            : Variant.toVCF, PeakVariants.fix_indels / toVCF
// Single precision follows the Cython declarations: -Q, --top2alleles-mratio and --max-ar reach the C++-style kernels as `float`, the stored
// BIC / DBIC / AR members of Variant are `float`, GQ / PL are truncated to `int` when a Variant is built.
public static partial class EpigeneticsAnalyzer
{
    /// <summary>Options of <see cref="CallVariantsInPeaks"/>; the defaults are those of <c>macs3 callvar</c> 3.1.0.</summary>
    public sealed record CallVariantsOptions
    {
        /// <summary><c>-Q</c>: only bases with a quality strictly above this value are counted (default 20).</summary>
        public int MinBaseQuality { get; init; } = 20;

        /// <summary><c>-D</c>: at most this many consecutive reads with the same start, end, strand and CIGAR are kept per peak (default 1).</summary>
        public int MaxDuplicates { get; init; } = 1;

        /// <summary><c>-g</c>: genotype quality cut-off of heterozygous calls (default 0 = none); MACS3 passes it to a C <c>int</c> (truncated).</summary>
        public double MinHeterozygousGenotypeQuality { get; init; }

        /// <summary><c>-G</c>: genotype quality cut-off of homozygous alternative calls (default 0 = none); truncated to an integer like <c>-g</c>.</summary>
        public double MinHomozygousGenotypeQuality { get; init; }

        /// <summary><c>--top2alleles-mratio</c>: the two most frequent alleles must hold at least this fraction of all reads (default 0.8; single precision).</summary>
        public double Top2AllelesMinRatio { get; init; } = 0.8;

        /// <summary><c>--altallele-count</c>: minimal number of reads (not at the read tips) of a non-reference allele (default 2).</summary>
        public int MinAlternativeAlleleCount { get; init; } = 2;

        /// <summary><c>--max-ar</c>: maximal allele ratio of the allele-specific model (default 0.95; single precision).</summary>
        public double MaxAlleleRatio { get; init; } = 0.95;

        /// <summary><c>-F / --fermi</c>: when to assemble the reads of a peak locally with fermi-lite (default <see cref="CallVariantsFermiMode.Auto"/>).</summary>
        public CallVariantsFermiMode Fermi { get; init; } = CallVariantsFermiMode.Auto;

        /// <summary><c>--fermi-overlap</c>: the minimal overlap of two reads in the first assembly round (default 30); the second round uses half of it.</summary>
        public int FermiMinimumOverlap { get; init; } = 30;
    }

    /// <summary>
    /// One variant row of <c>macs3 callvar</c> (a MACS3 <c>Variant</c> plus its position). The quantities MACS3 keeps in single precision are <see cref="float"/>.
    /// </summary>
    /// <param name="Chromosome">Reference name.</param>
    /// <param name="Position">0-based position of the first reference base of <see cref="ReferenceAllele"/> (VCF POS − 1).</param>
    /// <param name="ReferenceAllele">REF (several bases for a merged deletion).</param>
    /// <param name="AlternateAllele">ALT (<c>*</c> for a deleted base, <c>A,C</c> for 1/2).</param>
    /// <param name="Quality">QUAL and GQ: the genotype quality score truncated to an integer.</param>
    /// <param name="Filter">FILTER (always <c>.</c>).</param>
    /// <param name="Model">INFO <c>M</c>: <c>homo</c>, <c>heter_noAS</c>, <c>heter_AS</c> or <c>heter_unsure</c>.</param>
    /// <param name="MutationType">INFO <c>MT</c>: <c>SNV</c>, <c>Insertion</c>, <c>Deletion</c>, comma-joined for 1/2.</param>
    /// <param name="Top1Allele">Most frequent allele in the treatment.</param>
    /// <param name="Top2Allele">Second most frequent allele in the treatment.</param>
    /// <param name="DepthTreatment">DPT: treatment reads kept.</param>
    /// <param name="DepthControl">DPC: control reads kept.</param>
    /// <param name="Top1Treatment">DP1T.</param>
    /// <param name="Top2Treatment">DP2T.</param>
    /// <param name="Top1Control">DP1C.</param>
    /// <param name="Top2Control">DP2C.</param>
    /// <param name="Top1PlusStrand">First field of SB: top1 on the plus strand.</param>
    /// <param name="Top2PlusStrand">Second field of SB.</param>
    /// <param name="Top1MinusStrand">Third field of SB.</param>
    /// <param name="Top2MinusStrand">Fourth field of SB.</param>
    /// <param name="DeltaBic">DBIC.</param>
    /// <param name="BicHomoMajor">BICHOMOMAJOR.</param>
    /// <param name="BicHomoMinor">BICHOMOMINOR.</param>
    /// <param name="BicHeterNoAs">BICHETERNOAS.</param>
    /// <param name="BicHeterAs">BICHETERAS.</param>
    /// <param name="AlleleRatio">AR: top1 / (top1 + top2) in the treatment.</param>
    /// <param name="Genotype">GT: <c>0/1</c>, <c>1/1</c> or <c>1/2</c>.</param>
    /// <param name="Depth">DP: treatment plus control reads kept.</param>
    /// <param name="PhredLikelihood00">PL of 0/0 (integer, truncated).</param>
    /// <param name="PhredLikelihood01">PL of 0/1.</param>
    /// <param name="PhredLikelihood11">PL of 1/1.</param>
    public sealed record PeakVariant(
        string Chromosome, int Position, string ReferenceAllele, string AlternateAllele, int Quality, string Filter, string Model, string MutationType,
        string Top1Allele, string Top2Allele, int DepthTreatment, int DepthControl, int Top1Treatment, int Top2Treatment, int Top1Control, int Top2Control,
        int Top1PlusStrand, int Top2PlusStrand, int Top1MinusStrand, int Top2MinusStrand, float DeltaBic, float BicHomoMajor, float BicHomoMinor,
        float BicHeterNoAs, float BicHeterAs, float AlleleRatio, string Genotype, int Depth, int PhredLikelihood00, int PhredLikelihood01, int PhredLikelihood11)
    {
        internal bool IsIndel => MutationType.Contains("Insertion", StringComparison.Ordinal) || MutationType.Contains("Deletion", StringComparison.Ordinal);

        internal bool IsOnlyDeletion => MutationType == "Deletion";

        internal bool IsOnlyInsertion => MutationType == "Insertion";

        // PeakVariants.is_refer_biased_01 with its default ar = 0.85 (a single precision argument)
        internal bool IsReferBiased01 => AlleleRatio >= 0.85f && ReferenceAllele == Top1Allele;
    }

    /// <summary>
    /// <c>macs3 callvar -b PEAKS -t TREAT -c CTRL --fermi auto|on|off</c>: SNVs and small indels inside the peak regions from coordinate-sorted SAM text with
    /// <c>MD</c> tags (what <c>samtools calmd</c> adds; <see cref="AddMdTags"/> computes them). With <see cref="CallVariantsFermiMode.Off"/> the variants are those of MACS3's first pass (no local
    /// assembly); <see cref="CallVariantsFermiMode.Auto"/> (default) and <see cref="CallVariantsFermiMode.On"/> add the fermi-lite assembly of the reads of a peak. First pass: reads of a peak come from the alignments overlapping it (at most <see cref="CallVariantsOptions.MaxDuplicates"/> identical consecutive
    /// ones, the top 5 % of reads by edit count removed), the reference sequence is rebuilt from the reads' CIGAR and MD, every position gets its allele
    /// counts and Phred-scaled base qualities (treatment and control), the two most frequent alleles are scored by four binomial-quality likelihood models
    /// (homozygous major / minor, heterozygous without / with allele preference) with a BIC penalty, and the genotype of the best model is reported when
    /// its genotype quality passes the cut-offs. Deletions of neighbouring bases are merged and a deletion whose preceding base is homozygous reference gets
    /// that base as anchor (<c>PeakVariants.fix_indels</c>).
    /// </summary>
    /// <param name="peaks">Peak regions (0-based, end-exclusive); sorted by start per chromosome as MACS3 does.</param>
    /// <param name="treatmentSam">Treatment alignment lines (<c>@SQ</c> header lines give the reference order and lengths; records must be coordinate sorted).</param>
    /// <param name="controlSam">Optional control alignment lines; a peak whose chromosome is missing from the control header is skipped (MACS3 raises inside its peak loop and continues).</param>
    /// <param name="options">Options (<c>null</c> = defaults).</param>
    /// <param name="referenceSequences">Reference sequences by name: when given, the MD tags of both inputs are (re)computed from them (<see cref="AddMdTags"/>) instead of read from the records.</param>
    /// <returns>The variants in VCF order: chromosomes in ordinal order of the treatment references, positions ascending.</returns>
    /// <remarks>
    /// Read selection follows <c>__fw_binary_parse</c>: FLAG 4/256/512/2048 dropped, paired reads need FLAG 2 and no FLAG 8, MAPQ 0 and 255 dropped; the
    /// MD tag is required (a kept read without it, with SEQ <c>*</c>, or with a <c>=</c> base makes MACS3 skip every peak whose scan reaches that read;
    /// the same rule is applied here to the reads of the peak's chromosome up to the first read starting after the peak end). Local assembly (<c>--fermi</c>): <see cref="FermiLiteAssembler"/> (a port of fermi-lite, flag <c>MAG_F_NO_SIMPL</c>
    /// as MACS3 passes it), unitig alignment with the Smith-Waterman of <c>swalign.c</c>, <c>RACollection.build_unitig_collection</c> and
    /// <c>UnitigRAs.get_variant_bq_by_ref_pos</c>; <c>--fermi on</c> on a peak without any unitig makes MACS3 fail with a TypeError (here an
    /// <see cref="InvalidOperationException"/>). Not ported: the reads of a BGZF block that holds several chromosomes (MACS3 does not compare
    /// the chromosome of a record while scanning from the first block of the region, so it can return reads of the neighbouring chromosome or stop at them):
    /// reads are taken from the peak's chromosome only. <c>fix_indels</c> reproduces the MACS3 expressions as written (see <c>F135</c> of the audit report):
    /// the anchor base of a deletion is read from <c>str(bytes)</c>, i.e. from the text <c>b'ACGT…'</c>, so it is the base two positions to the left of the
    /// intended one (or <c>b</c> / <c>'</c> at the first two), and <c>top1isreference</c> / <c>top2isreference</c> are tested as methods (always true), so the
    /// first branch is always taken.
    /// </remarks>
    /// <exception cref="FormatException">A SAM record with fewer than 11 fields, a non-integer FLAG/POS/MAPQ, an invalid CIGAR, an unknown reference name or unsorted records.</exception>
    public static IReadOnlyList<PeakVariant> CallVariantsInPeaks(
        IEnumerable<PeakRegion> peaks, IEnumerable<string> treatmentSam, IEnumerable<string>? controlSam = null, CallVariantsOptions? options = null,
        IReadOnlyDictionary<string, string>? referenceSequences = null)
    {
        ArgumentNullException.ThrowIfNull(peaks);
        ArgumentNullException.ThrowIfNull(treatmentSam);
        options ??= new CallVariantsOptions();
        if (referenceSequences != null)
        {
            treatmentSam = AddMdTags(treatmentSam, referenceSequences);
            controlSam = controlSam == null ? null : AddMdTags(controlSam, referenceSequences);
        }

        if (options.MinAlternativeAlleleCount < 0)
            throw new ArgumentOutOfRangeException(nameof(options), "The alternative allele count must not be negative.");
        if (!double.IsFinite(options.MinHeterozygousGenotypeQuality) || !double.IsFinite(options.MinHomozygousGenotypeQuality)
            || !double.IsFinite(options.Top2AllelesMinRatio) || !double.IsFinite(options.MaxAlleleRatio))
            throw new ArgumentOutOfRangeException(nameof(options), "The genotype-quality and allele-ratio thresholds must be finite.");

        var treatment = CallvarAlignments.Parse(treatmentSam);
        var control = controlSam == null ? null : CallvarAlignments.Parse(controlSam);
        if (control != null && treatment.References.Count > 0 && control.References.Count > 0
            && !control.References.Contains(treatment.References[0]) && !treatment.References.Contains(control.References[0]))
            throw new ArgumentException("Treatment and control use different chromosome names.", nameof(controlSam));

        var byChromosome = peaks.GroupBy(p => p.Chromosome, StringComparer.Ordinal)
            .ToDictionary(g => g.Key, g => g.OrderBy(p => p.Start).ToList(), StringComparer.Ordinal);
        var settings = new CallvarSettings(options);
        var variants = new List<PeakVariant>();
        foreach (string chromosome in treatment.References.Order(StringComparer.Ordinal))
        {
            if (!byChromosome.TryGetValue(chromosome, out var chromosomePeaks))
                continue;
            foreach (var peak in chromosomePeaks)
            {
                CallvarCollection collection;
                try
                {
                    var t = treatment.ReadsInRegion(chromosome, peak.Start, peak.End, options.MaxDuplicates);
                    var c = control == null ? [] : control.ReadsInRegion(chromosome, peak.Start, peak.End, options.MaxDuplicates);
                    if (t.Count == 0)
                        continue;
                    collection = new CallvarCollection(chromosome, peak.Start, peak.End, t, c);
                }
                catch (InvalidDataException)
                {
                    continue;
                }

                collection.RemoveOutliers(5);
                var found = new SortedDictionary<int, PeakVariant>();
                try
                {
                    if (options.Fermi != CallVariantsFermiMode.On)
                        CallRange(collection, (i, reference) => collection.GetPosReadsInfo(i, reference, settings.MinBaseQuality), settings, chromosome, found);
                    bool hasIndel = found.Values.Any(v => v.IsIndel), hasBiased = found.Values.Any(v => v.IsReferBiased01);
                    CallvarUnitigCollection? unitigs = null;
                    if ((options.Fermi == CallVariantsFermiMode.Auto && (hasIndel || hasBiased)) || options.Fermi == CallVariantsFermiMode.On)
                    {
                        var (status, built) = BuildUnitigCollection(collection, options.FermiMinimumOverlap);
                        if (status == UnitigStatus.TooManyMismatches)
                            continue;
                        unitigs = built;
                        if (status == UnitigStatus.NoUnitigs && found.Count > 0)
                        {
                            FixIndels(found, peak.Start, collection.PeakReference);
                            variants.AddRange(found.Values);
                            continue;
                        }
                    }
                    else if (found.Count > 0)
                    {
                        FixIndels(found, peak.Start, collection.PeakReference);
                        variants.AddRange(found.Values);
                        continue;
                    }

                    if (options.Fermi == CallVariantsFermiMode.Auto && !hasIndel && hasBiased)
                    {
                        foreach (var pair in found.Where(kv => kv.Value.IsReferBiased01).ToList())
                            ReviseWithUnitigs(collection, unitigs!, settings, chromosome, pair.Key, found);
                        if (found.Count > 0)
                        {
                            FixIndels(found, peak.Start, collection.PeakReference);
                            variants.AddRange(found.Values);
                            continue;
                        }
                    }

                    if (options.Fermi == CallVariantsFermiMode.On || (options.Fermi == CallVariantsFermiMode.Auto && hasIndel))
                    {
                        found = [];
                        if (unitigs == null)
                            throw new InvalidOperationException("macs3 callvar stops here: the local assembly produced no unitigs ('TypeError' on the missing unitig collection).");
                        CallRange(collection, (i, reference) => unitigs.GetPosReadsInfo(i, reference, settings.MinBaseQuality), settings, chromosome, found);
                    }
                }
                catch (InvalidDataException ex)
                {
                    throw new FormatException(ex.Message, ex);
                }

                if (found.Count > 0)
                {
                    FixIndels(found, peak.Start, collection.PeakReference);
                    variants.AddRange(found.Values);
                }
            }
        }

        return variants;
    }

    // call_variants_at_range over the whole peak: every position of [left, right) with the allele statistics of `reads`.
    private static void CallRange(
        CallvarCollection collection, Func<int, string, CallvarPosInfo> reads, CallvarSettings settings, string chromosome, SortedDictionary<int, PeakVariant> found)
    {
        for (int i = collection.Left; i < collection.Right; i++)
        {
            if (i - collection.Left >= collection.PeakReference.Length)
                throw new FormatException("The reference of the peak rebuilt from CIGAR and MD is shorter than the peak (reads with N operations are not supported by macs3 callvar either: IndexError).");
            char reference = (char)collection.PeakReference[i - collection.Left];
            if (reference == 'N')
                continue;
            var info = reads(i, reference.ToString());
            if (info.TreatmentDepth == 0)
                continue;
            info.UpdateTopAlleles(settings);
            if (!info.FilterOut)
            {
                info.CallGenotype(settings.MaxAlleleRatio);
                info.ApplyGenotypeQualityCutoff(settings.MinHomozygousGq, settings.MinHeterozygousGq);
            }

            if (!info.FilterOut)
                found[i] = info.ToVariant(chromosome, i);
        }
    }

    // the `--fermi auto` revisit of a reference-biased 0/1 call (no indel in the peak): the position is called again from the unitigs and replaced or removed.
    private static void ReviseWithUnitigs(
        CallvarCollection collection, CallvarUnitigCollection unitigs, CallvarSettings settings, string chromosome, int position, SortedDictionary<int, PeakVariant> found)
    {
        char reference = (char)collection.PeakReference[position - collection.Left];
        if (reference == 'N')
        {
            found.Remove(position);
            return;
        }

        var info = unitigs.GetPosReadsInfo(position, reference.ToString(), settings.MinBaseQuality);
        if (info.TreatmentDepth == 0)
        {
            found.Remove(position);
            return;
        }

        info.UpdateTopAlleles(settings);
        info.CallGenotype(settings.MaxAlleleRatio);
        info.ApplyGenotypeQualityCutoff(settings.MinHomozygousGq, settings.MinHeterozygousGq);
        if (!info.FilterOut)
            found[position] = info.ToVariant(chromosome, position);
        else
            found.Remove(position);
    }

    /// <summary><see cref="CallVariantsInPeaks(IEnumerable{PeakRegion},IEnumerable{string},IEnumerable{string},CallVariantsOptions)"/> over file texts.</summary>
    public static IReadOnlyList<PeakVariant> CallVariantsInPeaks(
        string peaksBed, string treatmentSam, string? controlSam = null, CallVariantsOptions? options = null, IReadOnlyDictionary<string, string>? referenceSequences = null)
    {
        ArgumentNullException.ThrowIfNull(peaksBed);
        ArgumentNullException.ThrowIfNull(treatmentSam);
        return CallVariantsInPeaks(ParseCallVariantPeaks(peaksBed), treatmentSam.Split('\n'), controlSam?.Split('\n'), options, referenceSequences);
    }

    /// <summary>
    /// <see cref="CallVariantsInPeaks(IEnumerable{PeakRegion},IEnumerable{string},IEnumerable{string},CallVariantsOptions,IReadOnlyDictionary{string,string})"/> over binary BAM files (<c>macs3 callvar -t x.bam -c y.bam</c>):
    /// each file is decoded by <see cref="BamReader"/> and processed as the SAM lines <c>samtools view -h</c> prints for it (<see cref="BamFile.ToSamLines"/>).
    /// </summary>
    /// <param name="peaksBed">The peak file text.</param>
    /// <param name="treatmentBam">The treatment BAM bytes (coordinate sorted; MD tags unless <paramref name="referenceSequences"/> is given).</param>
    /// <param name="controlBam">The control BAM bytes, or null.</param>
    /// <param name="options">Options; null = MACS3 defaults.</param>
    /// <param name="referenceSequences">Reference sequences by name: when given the MD tags are computed from them (<c>samtools calmd</c>).</param>
    /// <exception cref="InvalidDataException">An input is not a BAM file.</exception>
    public static IReadOnlyList<PeakVariant> CallVariantsInPeaks(
        string peaksBed, byte[] treatmentBam, byte[]? controlBam, CallVariantsOptions? options = null, IReadOnlyDictionary<string, string>? referenceSequences = null)
    {
        ArgumentNullException.ThrowIfNull(peaksBed);
        ArgumentNullException.ThrowIfNull(treatmentBam);
        return CallVariantsInPeaks(ParseCallVariantPeaks(peaksBed), BamReader.Read(treatmentBam).ToSamLines(), controlBam is null ? null : BamReader.Read(controlBam).ToSamLines(), options, referenceSequences);
    }

    /// <summary>The peak file of <c>macs3 callvar -b</c>: whitespace-separated <c>chrom start end</c> per line (further columns ignored, no header lines).</summary>
    /// <exception cref="FormatException">A row with fewer than 3 fields or a non-integer coordinate.</exception>
    public static IReadOnlyList<PeakRegion> ParseCallVariantPeaks(string text)
    {
        ArgumentNullException.ThrowIfNull(text);
        var peaks = new List<PeakRegion>();
        foreach (var line in text.Split('\n'))
        {
            var f = line.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
            if (f.Length == 0)
                continue;
            if (f.Length < 3 || !int.TryParse(f[1], NumberStyles.Integer, CultureInfo.InvariantCulture, out int start)
                || !int.TryParse(f[2], NumberStyles.Integer, CultureInfo.InvariantCulture, out int end))
                throw new FormatException($"Peak row is not 'chrom start end': '{line}'.");
            peaks.Add(new PeakRegion(f[0], start, end, f.Length > 3 ? f[3] : string.Empty));
        }

        return peaks;
    }

    #region VCF text

    /// <summary>
    /// The text <c>macs3 callvar</c> writes: the header (<c>VCFHEADER</c>, one <c>##contig</c> line per treatment reference) and one row per variant,
    /// <c>CHROM POS . REF ALT QUAL FILTER INFO GT:DP:GQ:PL SAMPLE</c> with Python's <c>%.2f</c> (exact binary value, half to even) on the single-precision values.
    /// </summary>
    /// <param name="variants">Variants of <see cref="CallVariantsInPeaks(IEnumerable{PeakRegion},IEnumerable{string},IEnumerable{string},CallVariantsOptions)"/>.</param>
    /// <param name="contigs">Reference names and lengths for the <c>##contig</c> lines (<c>null</c> = none).</param>
    /// <param name="fileDate"><c>##fileDate</c> value (<c>yyyyMMdd</c>); <c>null</c> = today.</param>
    /// <param name="programArguments"><c>##Program_Args</c> value (default: the effective options of the command).</param>
    /// <param name="includeHeader">False writes the rows only.</param>
    public static string FormatVariantsAsVcf(
        IEnumerable<PeakVariant> variants, IEnumerable<KeyValuePair<string, int>>? contigs = null, string? fileDate = null, string? programArguments = null, bool includeHeader = true)
    {
        ArgumentNullException.ThrowIfNull(variants);
        var sb = new StringBuilder();
        if (includeHeader)
        {
            sb.Append(VcfHeaderText.Replace("{date}", fileDate ?? DateTime.Today.ToString("yyyyMMdd", CultureInfo.InvariantCulture), StringComparison.Ordinal)
                .Replace("{args}", programArguments ?? string.Empty, StringComparison.Ordinal)).Append('\n');
            foreach (var contig in contigs ?? [])
                sb.Append(CultureInfo.InvariantCulture, $"##contig=<ID={contig.Key},length={contig.Value},assembly=NA>\n");
            sb.Append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n");
        }

        foreach (var v in variants)
            sb.Append(VariantVcfRow(v)).Append('\n');
        return sb.ToString();
    }

    private static string VariantVcfRow(PeakVariant v)
    {
        string info = string.Create(CultureInfo.InvariantCulture,
            $"M={v.Model};MT={v.MutationType};DPT={v.DepthTreatment};DPC={v.DepthControl};DP1T={v.Top1Treatment}{v.Top1Allele};DP2T={v.Top2Treatment}{v.Top2Allele};"
            + $"DP1C={v.Top1Control}{v.Top1Allele};DP2C={v.Top2Control}{v.Top2Allele};SB={v.Top1PlusStrand},{v.Top2PlusStrand},{v.Top1MinusStrand},{v.Top2MinusStrand};"
            + $"DBIC={PythonFixed(v.DeltaBic, 2)};BICHOMOMAJOR={PythonFixed(v.BicHomoMajor, 2)};BICHOMOMINOR={PythonFixed(v.BicHomoMinor, 2)};"
            + $"BICHETERNOAS={PythonFixed(v.BicHeterNoAs, 2)};BICHETERAS={PythonFixed(v.BicHeterAs, 2)};AR={PythonFixed(v.AlleleRatio, 2)}");
        string sample = string.Create(CultureInfo.InvariantCulture,
            $"{v.Genotype}:{v.Depth}:{v.Quality}:{v.PhredLikelihood00},{v.PhredLikelihood01},{v.PhredLikelihood11}");
        return string.Create(CultureInfo.InvariantCulture,
            $"{v.Chromosome}\t{v.Position + 1}\t.\t{v.ReferenceAllele}\t{v.AlternateAllele}\t{v.Quality}\t{v.Filter}\t{info}\tGT:DP:GQ:PL\t{sample}");
    }

    private const string VcfHeaderText =
        "##fileformat=VCFv4.1\n##fileDate={date}\n##source=MACS_V3.1.0\n##Program_Args={args}\n"
        + "##INFO=<ID=M,Number=.,Type=String,Description=\"MACS Model with minimum BIC value\">\n"
        + "##INFO=<ID=MT,Number=.,Type=String,Description=\"Mutation type: SNV/Insertion/Deletion\">\n"
        + "##INFO=<ID=DPT,Number=1,Type=Integer,Description=\"Depth Treatment: Read depth in ChIP-seq data\">\n"
        + "##INFO=<ID=DPC,Number=1,Type=Integer,Description=\"Depth Control: Read depth in control data\">\n"
        + "##INFO=<ID=DP1T,Number=.,Type=String,Description=\"Read depth of top1 allele in ChIP-seq data\">\n"
        + "##INFO=<ID=DP2T,Number=.,Type=String,Description=\"Read depth of top2 allele in ChIP-seq data\">\n"
        + "##INFO=<ID=DP1C,Number=.,Type=String,Description=\"Read depth of top1 allele in control data\">\n"
        + "##INFO=<ID=DP2C,Number=.,Type=String,Description=\"Read depth of top2 allele in control data\">\n"
        + "##INFO=<ID=DBIC,Number=.,Type=Float,Description=\"Difference of BIC of selected model vs second best alternative model\">\n"
        + "##INFO=<ID=BICHOMOMAJOR,Number=1,Type=Integer,Description=\"BIC of homozygous with major allele model\">\n"
        + "##INFO=<ID=BICHOMOMINOR,Number=1,Type=Integer,Description=\"BIC of homozygous with minor allele model\">\n"
        + "##INFO=<ID=BICHETERNOAS,Number=1,Type=Integer,Description=\"BIC of heterozygous with no allele-specific model\">\n"
        + "##INFO=<ID=BICHETERAS,Number=1,Type=Integer,Description=\"BIC of heterozygous with allele-specific model\">\n"
        + "##INFO=<ID=AR,Number=1,Type=Float,Description=\"Estimated allele ratio of heterozygous with allele-specific model\">\n"
        + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        + "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth after filtering bad reads\">\n"
        + "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality score\">\n"
        + "##FORMAT=<ID=PL,Number=3,Type=Integer,Description=\"Normalized, Phred-scaled genotype likelihoods for 00, 01, 11 genotype\">";

    /// <summary>The reference names and lengths (<c>@SQ</c> header lines) of SAM text, in header order; used for the <c>##contig</c> lines of <see cref="FormatVariantsAsVcf"/>.</summary>
    public static IReadOnlyList<KeyValuePair<string, int>> ReadSamReferences(IEnumerable<string> samLines)
    {
        ArgumentNullException.ThrowIfNull(samLines);
        var references = new List<KeyValuePair<string, int>>();
        foreach (var raw in samLines)
        {
            var line = raw.TrimEnd('\r');
            if (!line.StartsWith("@SQ", StringComparison.Ordinal))
            {
                if (line.StartsWith('@') || line.Length == 0)
                    continue;
                break;
            }

            string? name = null;
            int length = 0;
            foreach (var field in line.Split('\t').Skip(1))
            {
                if (field.StartsWith("SN:", StringComparison.Ordinal))
                    name = field[3..];
                else if (field.StartsWith("LN:", StringComparison.Ordinal))
                    length = int.Parse(field[3..], CultureInfo.InvariantCulture);
            }

            if (name != null)
                references.Add(new KeyValuePair<string, int>(name, length));
        }

        return references;
    }

    #endregion

    #region MD tags (samtools calmd)

    /// <summary>
    /// The MD:Z tag of every mapped record computed from the reference, as <c>samtools calmd</c> (htslib <c>bam_fillmd1_core</c>) writes it: matches are counted between the
    /// read base and the upper-cased reference base (<c>=</c> in the read always matches; <c>N</c> never does), a mismatch writes the count so far and the reference base,
    /// a deletion writes the count, <c>^</c> and the deleted reference bases; insertions and soft clips are skipped, <c>N</c> skips reference. An existing MD tag is replaced
    /// (the tag is appended as the last field), NM is not touched; unmapped records and records with CIGAR <c>*</c> pass unchanged.
    /// </summary>
    /// <param name="samLines">SAM lines (header lines pass unchanged).</param>
    /// <param name="referenceSequences">Reference sequences by RNAME.</param>
    /// <exception cref="ArgumentException">A mapped record names a reference that is not given.</exception>
    public static IReadOnlyList<string> AddMdTags(IEnumerable<string> samLines, IReadOnlyDictionary<string, string> referenceSequences)
    {
        ArgumentNullException.ThrowIfNull(samLines);
        ArgumentNullException.ThrowIfNull(referenceSequences);
        var result = new List<string>();
        foreach (var raw in samLines)
        {
            var line = raw.TrimEnd('\r');
            if (line.Length == 0 || line[0] == '@')
            {
                result.Add(line);
                continue;
            }

            var f = line.Split('\t');
            if (f.Length < 11 || (ParseInt(f[1], line) & 4) != 0 || f[5] == "*")
            {
                result.Add(line);
                continue;
            }

            if (!referenceSequences.TryGetValue(f[2], out string? reference))
                throw new ArgumentException($"Reference '{f[2]}' is not among the reference sequences.", nameof(referenceSequences));
            if (!Cigar.TryParse(f[5], out var operations, out string? error))
                throw new FormatException($"SAM record with an invalid CIGAR ({error}): '{line}'.");
            string md = MdTagOf(operations, f[9], reference, ParseInt(f[3], line) - 1);
            result.Add(string.Join('\t', f.Where(x => !x.StartsWith("MD:Z:", StringComparison.Ordinal)).Append("MD:Z:" + md)));
        }

        return result;
    }

    private static string MdTagOf(IReadOnlyList<CigarOperation> operations, string read, string reference, int start)
    {
        var md = new StringBuilder();
        int matches = 0, x = start, y = 0;
        bool outOfReference = false;
        foreach (var operation in operations)
        {
            if (outOfReference)
                break;
            int length = operation.Length;
            if (operation.Operation is 'M' or '=' or 'X')
            {
                int j = 0;
                for (; j < length && x + j < reference.Length && reference[x + j] != '\0'; j++)
                {
                    int readCode = Nt16Code(read[y + j]);
                    if ((readCode == Nt16Code(reference[x + j]) && readCode != 15) || read[y + j] == '=')
                    {
                        matches++;
                    }
                    else
                    {
                        md.Append(matches.ToString(CultureInfo.InvariantCulture)).Append(SequenceCase.ToUpperAscii(reference[x + j]));
                        matches = 0;
                    }
                }

                outOfReference = j < length;
                x += length;
                y += length;
            }
            else if (operation.Operation == 'D')
            {
                md.Append(matches.ToString(CultureInfo.InvariantCulture)).Append('^');
                int j = 0;
                for (; j < length && x + j < reference.Length && reference[x + j] != '\0'; j++)
                    md.Append(SequenceCase.ToUpperAscii(reference[x + j]));
                matches = 0;
                x += j;
                outOfReference = j < length;
            }
            else if (operation.Operation is 'I' or 'S')
            {
                y += length;
            }
            else if (operation.Operation == 'N')
            {
                x += length;
            }
        }

        return md.Append(matches.ToString(CultureInfo.InvariantCulture)).ToString();
    }

    #endregion

    #region fix_indels (PeakVariants.fix_indels)

    private static void FixIndels(SortedDictionary<int, PeakVariant> d, int start, byte[] peakReference)
    {
        // merge continuous deletions: keep the first, add the reference bases of the following ones
        int p0 = -1, p1 = -1;
        foreach (int p in d.Keys.ToList())
        {
            if (p == p1 + 1 && d[p].IsOnlyDeletion && d[p0].IsOnlyDeletion)
            {
                // top1isreference is a bound method in the Python source and therefore always true
                var first = d[p0];
                string top1 = first.Top1Allele == "*" ? string.Empty : first.Top1Allele;
                d[p0] = first with { Top1Allele = top1 + d[p].ReferenceAllele, ReferenceAllele = first.ReferenceAllele + d[p].ReferenceAllele };
                d.Remove(p);
                p1 = p;
            }
            else
            {
                p0 = p;
                p1 = p;
            }
        }

        // a deletion whose preceding position is homozygous reference gets the reference base in front of it
        string text = "b'" + Encoding.Latin1.GetString(peakReference) + "'";   // rs = str(self.refseq)
        foreach (int p in d.Keys.ToList())
        {
            if (!d[p].IsOnlyDeletion || d.ContainsKey(p - 1) || p <= start)
                continue;
            string anchor = text[p - start].ToString();
            var moved = d[p];
            string reference = anchor + moved.ReferenceAllele;
            d[p - 1] = moved with { Position = p - 1, ReferenceAllele = reference, AlternateAllele = anchor, Top1Allele = reference, Top2Allele = anchor };
            d.Remove(p);
        }

        // a deletion right after an insertion: a third genotype or an assembly artefact in a simple repeat
        foreach (int p in d.Keys.ToList())
        {
            if (d[p].IsOnlyDeletion && d.TryGetValue(p - 1, out var previous) && previous.IsOnlyInsertion)
            {
                d.Remove(p);
                d.Remove(p - 1);
            }
        }
    }

    #endregion
}
