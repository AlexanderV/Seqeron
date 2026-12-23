using System.Text;
using Seqeron.Genomics.Annotation;

namespace Seqeron.Genomics.Oncology;

public static partial class MutantProteinBuilder
{
    /// <summary>
    /// The coding layout of a transcript in transcript sense: the CDS parts (after the leading phase bases) followed by every exonic
    /// base 3' of the CDS (stop codon, then the 3'UTR), each as a genomic segment with the index of its first base.
    /// </summary>
    private sealed class CodingLayout
    {
        public readonly bool Minus;
        public readonly string Contig;
        public readonly int Phase;
        public readonly List<Segment> CdsSegments = new();
        public readonly List<Segment> DownstreamSegments = new();

        public readonly record struct Segment(int Start, int End, int Offset)
        {
            public int Length => End - Start + 1;
        }

        public CodingLayout(TranscriptModel model)
        {
            var transcript = model.Transcript;
            Minus = transcript.Strand == '-';
            Contig = transcript.Chromosome;
            var parts = Minus ? model.CdsParts.OrderByDescending(p => p.Start).ToList() : model.CdsParts.OrderBy(p => p.Start).ToList();
            Phase = parts[0].Phase;

            int offset = 0;
            for (int i = 0; i < parts.Count; i++)
            {
                var (start, end, _) = parts[i];
                int skip = i == 0 ? Phase : 0;
                if (Minus)
                    end -= skip;
                else
                    start += skip;
                if (start > end)
                    throw new ArgumentException($"CDS part {parts[i].Start}-{parts[i].End} of {transcript.TranscriptId} is shorter than its phase {Phase}.", nameof(model));

                CdsSegments.Add(new Segment(start, end, offset));
                offset += end - start + 1;
            }

            BuildDownstream(transcript, parts, offset);
        }

        private void BuildDownstream(VariantAnnotator.Transcript transcript, List<(int Start, int End, int Phase)> parts, int offset)
        {
            var exons = transcript.Exons is { Count: > 0 } ? transcript.Exons : transcript.CodingExons;
            int cdsEnd3 = Minus ? parts[^1].Start : parts[^1].End;
            foreach (var exon in Minus ? exons.OrderByDescending(e => e.Start) : exons.OrderBy(e => e.Start))
            {
                int start = Minus ? exon.Start : Math.Max(exon.Start, cdsEnd3 + 1);
                int end = Minus ? Math.Min(exon.End, cdsEnd3 - 1) : exon.End;
                if (start > end)
                    continue;
                DownstreamSegments.Add(new Segment(start, end, offset));
                offset += end - start + 1;
            }
        }

        /// <summary>Index (transcript sense, 0-based, from the first CDS base) of a genomic position, or -1 if it is not exonic downstream of the CDS start.</summary>
        public int IndexOf(int position)
        {
            foreach (var segments in new[] { CdsSegments, DownstreamSegments })
            {
                foreach (var s in segments)
                {
                    if (position >= s.Start && position <= s.End)
                        return Minus ? s.Offset + (s.End - position) : s.Offset + (position - s.Start);
                }
            }

            return -1;
        }
    }

    #region BuildWildType / BuildProteome

    /// <summary>
    /// Assembles the wild-type coding sequence, protein and 3'UTR of a transcript from the genome: the CDS parts are fetched one interval
    /// at a time, joined in transcript order (descending genomic order and reverse-complemented on the minus strand), the first
    /// <c>phase</c> bases of the first CDS part are skipped (GFF3 v1.26), the stop codon is taken from the <c>stop_codon</c> feature
    /// (GENCODE / Ensembl GTF: outside the CDS) or from the last codon of the CDS (GFF3: inside the CDS), and the protein is the
    /// translation of the complete codons with an annotated start codon read as Met (varcode / Biopython convention). A trailing partial codon is
    /// dropped (VEP translates only whole codons). Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="model">Transcript model (see <see cref="LoadTranscripts"/>).</param>
    /// <param name="fetch">Genome source <c>(contig, start, end) =&gt; forward-strand bases</c>, 1-based inclusive; must throw if the interval is not available. Bases are upper-cased.</param>
    /// <param name="code">Genetic code; null selects table 1, or table 2 for the contigs <c>MT</c>, <c>chrM</c>, <c>M</c> (NCBI genetic codes).</param>
    /// <returns>The wild-type sequences; <see cref="WildTypeTranscript.Complete"/> / <see cref="WildTypeTranscript.Warning"/> describe incomplete models.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="model"/> or <paramref name="fetch"/> is null.</exception>
    /// <exception cref="ArgumentException">The model has no CDS part.</exception>
    public static WildTypeTranscript BuildWildType(TranscriptModel model, Func<string, int, int, string> fetch, GeneticCode? code = null)
    {
        ArgumentNullException.ThrowIfNull(model);
        ArgumentNullException.ThrowIfNull(fetch);
        if (model.CdsParts.Count == 0)
            throw new ArgumentException($"Transcript {model.Transcript.TranscriptId} has no CDS part.", nameof(model));

        code ??= DefaultCode(model.Transcript.Chromosome);
        var layout = new CodingLayout(model);
        string body = Assemble(layout, layout.CdsSegments, fetch);

        bool separateStop = model.StopCodon is { } sc && !model.CdsParts.Any(p => p.Start <= sc.End && p.End >= sc.Start);
        string cds = body, cdsWithStop = body, utr = string.Empty;
        var warnings = new List<string>();
        if (separateStop)
        {
            string downstream = Assemble(layout, layout.DownstreamSegments, fetch);
            if (downstream.Length >= 3)
            {
                cdsWithStop = body + downstream[..3];
                utr = downstream[3..];
            }
            else
            {
                warnings.Add("the stop_codon feature has no exonic bases downstream of the CDS");
            }
        }
        else if (body.Length >= 3 && body.Length % 3 == 0 && !model.CdsEndNotFound && IsStop(code, body[^3..]))
        {
            cds = body[..^3];
            utr = Assemble(layout, layout.DownstreamSegments, fetch);
        }

        bool hasStop = cdsWithStop.Length > cds.Length;
        bool startKnown = StartKnown(model, cds, code);
        string protein = TranslateProtein(cds, code, startKnown);
        AddWarnings(warnings, model, layout, cds, cdsWithStop, hasStop, startKnown, protein, code);
        return new WildTypeTranscript(
            model.Transcript.TranscriptId, cds, cdsWithStop, protein, utr,
            warnings.Count == 0, warnings.Count == 0 ? null : string.Join("; ", warnings));
    }

    private static void AddWarnings(
        List<string> warnings, TranscriptModel model, CodingLayout layout, string cds, string cdsWithStop,
        bool hasStop, bool startKnown, string protein, GeneticCode code)
    {
        if (layout.Phase != 0)
            warnings.Add($"the first CDS part has phase {layout.Phase}; its first {layout.Phase} base(s) are skipped (cds_start_NF)");
        else if (model.CdsStartNotFound)
            warnings.Add("cds_start_NF: the coding region start could not be confirmed");
        else if (!startKnown)
            warnings.Add("the first codon is not a start codon of the genetic code");

        if (!hasStop)
            warnings.Add(model.CdsEndNotFound ? "cds_end_NF: no stop codon, the coding region end could not be confirmed" : "no stop codon is annotated or found at the end of the CDS");
        else if (!IsStop(code, cdsWithStop[^3..]))
            warnings.Add($"the annotated stop codon {cdsWithStop[^3..]} is not a stop codon of {code.Name}");

        if (cds.Length % 3 != 0)
            warnings.Add($"the CDS length {cds.Length} is not a multiple of 3; the trailing partial codon of {cds.Length % 3} nt is not translated");
        if (protein.Contains('*'))
            warnings.Add("the protein contains an internal stop codon");
        if (model.Tags.Contains("seleno"))
            warnings.Add("selenocysteine transcript (seleno tag): in-frame UGA codons are not modelled");
    }

    /// <summary>
    /// The wild-type proteins of many transcripts (gap item 41: genome + GTF/GFF3 to proteome). Transcripts without a CDS are skipped.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="models">Transcript models.</param>
    /// <param name="fetch">Genome source, see <see cref="BuildWildType"/>.</param>
    /// <param name="code">Genetic code or null (contig default).</param>
    /// <returns>Transcript id to protein (no terminal stop symbol).</returns>
    /// <exception cref="ArgumentNullException"><paramref name="models"/> or <paramref name="fetch"/> is null.</exception>
    public static IReadOnlyDictionary<string, string> BuildProteome(IEnumerable<TranscriptModel> models, Func<string, int, int, string> fetch, GeneticCode? code = null)
    {
        ArgumentNullException.ThrowIfNull(models);
        ArgumentNullException.ThrowIfNull(fetch);

        var proteome = new Dictionary<string, string>(StringComparer.Ordinal);
        foreach (var model in models.Where(m => m.CdsParts.Count > 0))
            proteome[model.Transcript.TranscriptId] = BuildWildType(model, fetch, code).Protein;
        return proteome;
    }

    #endregion

    #region Sequence helpers

    // Mitochondrial contigs use NCBI table 2 (varcode codon_tables, VEP codon table of the mitochondrial slice); others table 1.
    private static GeneticCode DefaultCode(string contig) =>
        contig.Equals("MT", StringComparison.OrdinalIgnoreCase) || contig.Equals("chrM", StringComparison.OrdinalIgnoreCase) || contig.Equals("M", StringComparison.OrdinalIgnoreCase)
            ? GeneticCode.VertebrateMitochondrial
            : GeneticCode.Standard;

    private static bool IsStop(GeneticCode code, string codon) => codon.Length == 3 && code.IsStopCodon(codon);

    private static string Assemble(CodingLayout layout, List<CodingLayout.Segment> segments, Func<string, int, int, string> fetch)
    {
        var sb = new StringBuilder();
        foreach (var segment in segments)
        {
            string bases = fetch(layout.Contig, segment.Start, segment.End)
                           ?? throw new InvalidOperationException($"The fetch delegate returned null for {layout.Contig}:{segment.Start}-{segment.End}.");
            if (bases.Length != segment.Length)
                throw new InvalidOperationException($"The fetch delegate returned {bases.Length} bases for {layout.Contig}:{segment.Start}-{segment.End} (expected {segment.Length}).");
            bases = SequenceExtensions.ToUpperAscii(bases)!;
            sb.Append(layout.Minus ? SequenceExtensions.ReverseComplementAcgt(bases) : bases);
        }

        return sb.ToString();
    }

    // The first codon is read as the initiator Met when the start is annotated (not cds_start_NF, phase 0) and the codon is a start
    // codon of the code (varcode translate(): non-AUG initiators are shown as M).
    private static bool StartKnown(TranscriptModel model, string cds, GeneticCode code) =>
        !model.CdsStartNotFound && model.CdsParts.OrderBy(p => model.Transcript.Strand == '-' ? -p.Start : p.Start).First().Phase == 0
        && cds.Length >= 3 && code.IsStartCodon(cds[..3]);

    private static string TranslateProtein(string cds, GeneticCode code, bool startKnown)
    {
        int whole = cds.Length - cds.Length % 3;
        if (whole == 0)
            return string.Empty;
        string protein = Translator.Translate(cds[..whole], code).Sequence;
        return startKnown ? "M" + protein[1..] : protein;
    }

    #endregion
}
