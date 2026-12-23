using System.Text;
using Seqeron.Genomics.Core;

namespace Seqeron.Genomics.Annotation;

// ACMG/AMP PVS1 strength by the ClinGen Sequence Variant Interpretation decision tree
// (Abou Tayoun et al. 2018, Hum. Mutat. 39:1517). Nonsense / frameshift and canonical splice branches follow
// the reference implementation AutoPVS1 (Xiang et al. 2020; JiguangPeng/autopvs1 pvs1.py, splicing.py):
// NMD boundary, >10 % rule, cryptic splice-site search. The initiation-codon branch follows the paper
// (AutoPVS1 replaces it with a ClinVar review-star score).
public static partial class VariantAnnotator
{
    // NMD is not predicted within the 3'-most 50 nt of the penultimate exon.
    private const int NmdBoundaryDistance = 50;
    // "Variant removes >10% of protein".
    private const double Pvs1ProteinFraction = 0.1;
    // AutoPVS1 cryptic splice site: within ±50 nt of the native junction, MaxEntScan > 1 and
    // (>= 3 or >= 70 % of the native score).
    private const int CrypticSearchDistance = 50;
    private const double CrypticMinScore = 1;
    private const double CrypticScoreThreshold = 3;
    private const double CrypticScoreRatio = 0.7;

    /// <summary>
    /// Gene- and variant-specific facts the PVS1 decision tree needs and sequence alone does not give.
    /// The defaults mean "nothing known".
    /// </summary>
    public sealed record Pvs1Evidence
    {
        /// <summary>Protein intervals (1-based, closed) that are critical to protein function (functional domain,
        /// pathogenic hotspot, curated region).</summary>
        public IReadOnlyList<(int Start, int End)> CriticalProteinRegions { get; init; } = [];

        /// <summary>Loss-of-function variants in the affected exon are frequent in the general population.</summary>
        public bool LofVariantsFrequentInExon { get; init; }

        /// <summary>The affected exon is absent from the biologically relevant transcripts.</summary>
        public bool ExonAbsentFromRelevantTranscripts { get; init; }

        /// <summary>Initiation codon: another functional transcript uses an alternative start codon.</summary>
        public bool AlternativeStartTranscript { get; init; }

        /// <summary>Initiation codon: protein positions of known pathogenic variants (only those upstream of the
        /// closest in-frame methionine count).</summary>
        public IReadOnlyList<int> PathogenicProteinPositions { get; init; } = [];
    }

    /// <summary>
    /// Outcome of the PVS1 decision tree.
    /// </summary>
    /// <param name="Strength">Strength at which PVS1 applies; null when it does not apply.</param>
    /// <param name="Path">The branch taken, in words.</param>
    /// <param name="NmdPredicted">The premature termination codon is predicted to trigger
    /// nonsense-mediated decay.</param>
    /// <param name="FractionOfProteinRemoved">Share of the reference protein lost or replaced; null when the
    /// branch does not use it.</param>
    public sealed record Pvs1Assessment(
        EvidenceStrength? Strength,
        string Path,
        bool NmdPredicted = false,
        double? FractionOfProteinRemoved = null);

    /// <summary>
    /// Walks the ClinGen SVI PVS1 decision tree (Abou Tayoun et al. 2018) for one variant on one transcript. It
    /// presupposes that loss of function is a disease mechanism of the gene (see
    /// <see cref="PredictPathogenicity"/>).
    /// <list type="bullet">
    /// <item>Transcript ablation: very strong.</item>
    /// <item>Initiation codon: not applicable with an alternative start in another functional transcript;
    /// otherwise moderate with a pathogenic variant upstream of the next in-frame methionine, else
    /// supporting.</item>
    /// <item>Premature termination predicted to undergo NMD (not in the last exon nor in the 3'-most 50 nt of
    /// the penultimate exon): very strong, not applicable if the exon is absent from relevant
    /// transcripts.</item>
    /// <item>Otherwise: strong if a critical region is removed or altered; not applicable if LoF variants are
    /// frequent in the exon or it is absent from relevant transcripts; strong if more than 10 % of the protein is
    /// removed, else moderate.</item>
    /// </list>
    /// For a canonical splice site (±1,2) the predicted transcript uses the nearest qualifying cryptic site
    /// (MaxEntScan, AutoPVS1 rule), otherwise skips the exon (a terminal exon cannot be skipped: its intron is
    /// retained). Exon deletions remove the deleted exons. NMD and the removed share are computed on that
    /// predicted messenger.
    /// RNA results, exon duplications and gene-specific VCEP rules are not modelled: construct a
    /// <see cref="Pvs1Assessment"/> directly for those.
    /// </summary>
    /// <param name="variant">1-based position; forward-strand alleles.</param>
    /// <param name="transcript">Transcript model with all exons and CDS bounds.</param>
    /// <param name="referenceSequence">Forward-strand reference covering every exon of the transcript.</param>
    /// <param name="evidence">Curated facts; null = nothing known.</param>
    /// <param name="sequenceStart">Genomic position (1-based) of <paramref name="referenceSequence"/>[0].</param>
    /// <param name="geneticCode">Translation table; the NCBI Standard code when null.</param>
    /// <exception cref="ArgumentException">The reference does not cover the exons, or a coding transcript cannot
    /// be built.</exception>
    public static Pvs1Assessment AssessPvs1(
        Variant variant,
        Transcript transcript,
        string referenceSequence,
        Pvs1Evidence? evidence = null,
        int sequenceStart = 1,
        GeneticCode? geneticCode = null)
    {
        if (string.IsNullOrEmpty(referenceSequence))
            throw new ArgumentException("Reference sequence must be provided.", nameof(referenceSequence));

        var facts = evidence ?? new Pvs1Evidence();
        var code = geneticCode ?? StandardCode;
        CheckReferenceAllele(variant, referenceSequence, sequenceStart);
        var model = new TranscriptModel(transcript, referenceSequence, sequenceStart, code);
        var effect = Evaluate(variant, model, code);
        var terms = effect.Terms;

        if (terms.Contains(ConsequenceType.TranscriptAblation))
            return new Pvs1Assessment(EvidenceStrength.VeryStrong, "Full gene deletion");

        bool splice = terms.Contains(ConsequenceType.SpliceDonorVariant) ||
                      terms.Contains(ConsequenceType.SpliceAcceptorVariant);
        bool startLost = terms.Contains(ConsequenceType.StartLost);
        // Truncation is read from the predicted protein, not from the terms: VEP reports, for instance, an inserted
        // stop codon behind an unchanged residue as inframe_insertion / stop_retained_variant.
        bool exonic = effect.CdsStart is not null || effect.CdsEnd is not null;
        if (!splice && !startLost && !exonic)
            return new Pvs1Assessment(null, "Not a null variant");

        if (!model.Coding || model.Peptide is null)
            return new Pvs1Assessment(null, "Transcript without a coding sequence");

        var gene = SenseGene.Create(variant, transcript, referenceSequence, sequenceStart);
        if (startLost && !splice)
            return AssessInitiationCodon(model.Peptide, facts);

        var (exons, mechanism) = splice
            ? gene.PredictSplicing()
            : (gene.ShiftedExons(), "Nonsense / frameshift");
        return AssessTranscript(gene, exons, model, facts, code, mechanism, splice);
    }

    // Initiation codon branch of the decision tree.
    private static Pvs1Assessment AssessInitiationCodon(string protein, Pvs1Evidence facts)
    {
        if (facts.AlternativeStartTranscript)
            return new Pvs1Assessment(null, "Initiation codon: another functional transcript uses an alternative start");

        int nextMethionine = protein.IndexOf('M', 1) + 1;
        int limit = nextMethionine > 0 ? nextMethionine : protein.Length + 1;
        return facts.PathogenicProteinPositions.Any(p => p >= 1 && p < limit)
            ? new Pvs1Assessment(EvidenceStrength.Moderate,
                "Initiation codon: pathogenic variant(s) upstream of the closest in-frame start codon")
            : new Pvs1Assessment(EvidenceStrength.Supporting,
                "Initiation codon: no pathogenic variant upstream of the closest in-frame start codon");
    }

    // Translates the predicted transcript and walks the nonsense / frameshift / splicing branches.
    private static Pvs1Assessment AssessTranscript(
        SenseGene gene,
        List<(int Start, int End)> exons,
        TranscriptModel model,
        Pvs1Evidence facts,
        GeneticCode code,
        string mechanism,
        bool splice)
    {
        string protein = model.Peptide!;
        int length = protein.Length;
        int padding = model.PhasePadding;
        string messenger = gene.Splice(exons);
        int startOffset = gene.MessengerOffset(exons, gene.CodingStart);
        int stopOffset = gene.MessengerOffset(exons, gene.StopCodonStart);

        if (startOffset < 0)
            return RegionBranch(1, length, 1, facts, $"{mechanism}: initiation codon removed");

        // An incomplete 5' end is read in the annotated frame: pad as the reference protein was padded.
        messenger = messenger.Insert(startOffset, new string('N', padding));
        if (stopOffset >= startOffset)
            stopOffset += padding;

        var peptide = new StringBuilder();
        int premature = -1; // 0-based offset of the last base of the first in-frame stop
        for (int i = startOffset; i + 3 <= messenger.Length; i += 3)
        {
            char residue = TranslateCodons(messenger.Substring(i, 3), code)[0];
            if (residue == '*')
            {
                premature = i + 2;
                break;
            }

            peptide.Append(i == startOffset ? protein[0] : residue);
        }

        string mutant = peptide.ToString();
        int prefix = 0;
        while (prefix < length && prefix < mutant.Length && protein[prefix] == mutant[prefix])
            prefix++;
        if (prefix == length && mutant.Length == length)
            return new Pvs1Assessment(null, $"{mechanism}: protein unchanged");

        // Frame disrupted: the original stop codon is lost or no longer in frame.
        bool frameDisrupted = stopOffset < 0 || (stopOffset - startOffset - (model.CdsLength - 3)) % 3 != 0;
        bool stopsEarly = premature >= 0 && (stopOffset < 0 || premature < stopOffset + 2);

        // An exonic variant is null only when it truncates (nonsense / frameshift).
        if (!splice && !frameDisrupted && !stopsEarly)
            return new Pvs1Assessment(null, "Not a null variant");

        if (frameDisrupted || stopsEarly)
        {
            bool nmd = premature >= 0 && PredictsNmd(exons, premature - padding);
            double removed = (length - prefix) / (double)length;
            if (nmd)
            {
                return facts.ExonAbsentFromRelevantTranscripts
                    ? new Pvs1Assessment(null, $"{mechanism}: NMD, exon absent from relevant transcripts", true)
                    : new Pvs1Assessment(EvidenceStrength.VeryStrong, $"{mechanism}: predicted to undergo NMD", true);
            }

            return RegionBranch(prefix + 1, length, removed, facts, $"{mechanism}: not predicted to undergo NMD");
        }

        int suffix = 0;
        while (suffix < length - prefix && suffix < mutant.Length - prefix &&
               protein[length - 1 - suffix] == mutant[mutant.Length - 1 - suffix])
        {
            suffix++;
        }

        // In frame: residues [prefix + 1, length - suffix] are removed or replaced.
        return RegionBranch(prefix + 1, Math.Max(prefix + 1, length - suffix),
            Math.Max(0, length - mutant.Length) / (double)length, facts, $"{mechanism}: reading frame preserved");
    }

    private static Pvs1Assessment RegionBranch(
        int first, int last, double removed, Pvs1Evidence facts, string path)
    {
        if (facts.CriticalProteinRegions.Any(r => Overlaps(first, last, r.Start, r.End)))
        {
            return new Pvs1Assessment(EvidenceStrength.Strong,
                $"{path}; removes or alters a region critical to protein function", false, removed);
        }

        if (facts.LofVariantsFrequentInExon || facts.ExonAbsentFromRelevantTranscripts)
        {
            return new Pvs1Assessment(null,
                $"{path}; LoF variants frequent in the exon or exon absent from relevant transcripts", false, removed);
        }

        return removed > Pvs1ProteinFraction
            ? new Pvs1Assessment(EvidenceStrength.Strong, $"{path}; removes more than 10% of the protein", false, removed)
            : new Pvs1Assessment(EvidenceStrength.Moderate, $"{path}; removes less than 10% of the protein", false, removed);
    }

    // NMD: the stop codon ends upstream of the 3'-most 50 nt of the penultimate exon.
    private static bool PredictsNmd(List<(int Start, int End)> exons, int stopLastBase)
    {
        if (exons.Count < 2)
            return false;

        int penultimate = exons[^2].End - exons[^2].Start;
        int junction = exons.Take(exons.Count - 1).Sum(e => e.End - e.Start);
        return stopLastBase + 1 <= junction - Math.Min(NmdBoundaryDistance, penultimate);
    }

    // The gene in transcript sense: 0-based half-open exons on the reference, plus the edited sequence.
    private sealed class SenseGene
    {
        private readonly string _reference;
        private readonly int _start;      // variant start on _reference
        private readonly int _refLength;
        private readonly int _altLength;
        private readonly (int Start, int End)[] _exons;

        public string Mutated { get; }

        /// <summary>Reference index of the first coding base.</summary>
        public int CodingStart { get; }

        /// <summary>Reference index of the first base of the stop codon.</summary>
        public int StopCodonStart { get; }

        private SenseGene(
            string reference, int start, string refAllele, string altAllele,
            (int Start, int End)[] exons, int codingStart, int stopCodonStart)
        {
            _reference = reference;
            _start = start;
            _refLength = refAllele.Length;
            _altLength = altAllele.Length;
            _exons = exons;
            CodingStart = codingStart;
            StopCodonStart = stopCodonStart;
            Mutated = string.Concat(reference.AsSpan(0, start), altAllele, reference.AsSpan(start + refAllele.Length));
        }

        public static SenseGene Create(Variant variant, Transcript transcript, string referenceSequence, int sequenceStart)
        {
            var (position, refAllele, altAllele) = MinimiseAlleles(variant);
            var genomic = (transcript.Exons is { Count: > 0 } ? transcript.Exons : transcript.CodingExons)
                .OrderBy(e => e.Start)
                .ToArray();
            int last = sequenceStart + referenceSequence.Length - 1;
            if (genomic[0].Start < sequenceStart || genomic[^1].End > last)
                throw new ArgumentException("The reference sequence must cover every exon.", nameof(referenceSequence));
            if (position < sequenceStart || position + refAllele.Length - 1 > last)
                throw new ArgumentException("The reference sequence must cover the variant.", nameof(referenceSequence));

            string forward = referenceSequence.ToUpperInvariant();
            int n = forward.Length;
            bool minus = transcript.Strand == '-';
            int offset = position - sequenceStart;
            var exons = genomic
                .Select(e => (Start: e.Start - sequenceStart, End: e.End - sequenceStart + 1))
                .Select(e => minus ? (Start: n - e.End, End: n - e.Start) : e)
                .OrderBy(e => e.Start)
                .ToArray();

            string sense = forward;
            if (minus)
            {
                sense = ReverseComplement(forward);
                offset = n - offset - refAllele.Length;
                refAllele = ReverseComplement(refAllele);
                altAllele = ReverseComplement(altAllele);
            }

            int cdsStart = transcript.CdsStart!.Value - sequenceStart;
            int cdsEnd = transcript.CdsEnd!.Value - sequenceStart;
            int codingStart = minus ? n - 1 - cdsEnd : cdsStart;
            int codingLast = minus ? n - 1 - cdsStart : cdsEnd;

            // Walk back three exonic bases from the last coding base to the first base of the stop codon.
            int stop = codingLast;
            for (int i = 0; i < 2; i++)
            {
                stop--;
                if (!exons.Any(e => stop >= e.Start && stop < e.End))
                    stop = exons.Last(e => e.End <= stop).End - 1;
            }

            return new SenseGene(sense, offset, refAllele, altAllele, exons, codingStart, stop);
        }

        // Reference index of an unedited base on the mutated sequence; -1 when the variant replaced it.
        private int ToMutated(int index)
        {
            if (index < _start)
                return index;
            if (index >= _start + _refLength)
                return index + _altLength - _refLength;
            return _altLength == _refLength ? index : -1;
        }

        public string Splice(List<(int Start, int End)> exons) =>
            string.Concat(exons.Select(e => Mutated[e.Start..e.End]));

        /// <summary>Position in the spliced messenger of a reference base; -1 when it is not in it.</summary>
        public int MessengerOffset(List<(int Start, int End)> exons, int referenceIndex)
        {
            int index = ToMutated(referenceIndex);
            if (index < 0)
                return -1;

            int before = 0;
            foreach (var (start, end) in exons)
            {
                if (index >= start && index < end)
                    return before + index - start;
                before += end - start;
            }

            return -1;
        }

        // Exonic variant: splicing unchanged, the exon holding the variant grows or shrinks.
        public List<(int Start, int End)> ShiftedExons()
        {
            int delta = _altLength - _refLength;
            int holder = Array.FindIndex(_exons, e => _start >= e.Start && _start + _refLength <= e.End);
            return _exons.Select((e, i) =>
                {
                    if (holder < 0 || i < holder)
                        return e;
                    return i == holder ? (e.Start, e.End + delta) : (e.Start + delta, e.End + delta);
                })
                .ToList();
        }

        // Predicted transcript for a variant that destroys a canonical splice site.
        public (List<(int Start, int End)> Exons, string Mechanism) PredictSplicing()
        {
            int end = _start + _refLength;
            var exons = new List<(int Start, int End)>();

            // Whole exons deleted: they are simply absent.
            bool exonDeleted = _altLength < _refLength && _exons.Any(e => e.Start >= _start && e.End <= end);
            if (exonDeleted)
            {
                foreach (var exon in _exons)
                {
                    int from = exon.Start < _start ? exon.Start : Math.Max(exon.Start, end) - _refLength + _altLength;
                    int to = exon.End <= end ? Math.Min(exon.End, _start) : exon.End - _refLength + _altLength;
                    if (to > from)
                        exons.Add((from, to));
                }

                return (exons, "Exon deletion");
            }

            for (int i = 0; i + 1 < _exons.Length; i++)
            {
                int donor = _exons[i].End;          // first intron base
                int acceptor = _exons[i + 1].Start; // first base of the next exon
                bool donorHit = Touches(donor, donor + 2);
                bool acceptorHit = !donorHit && Touches(acceptor - 2, acceptor);
                if (!donorHit && !acceptorHit)
                    continue;

                int affected = donorHit ? i : i + 1;
                int? cryptic = donorHit ? CrypticDonor(donor, _exons[i]) : CrypticAcceptor(acceptor, _exons[i + 1]);
                // A terminal exon cannot be skipped: without a cryptic site the intron is retained.
                bool retention = cryptic is null && (affected == 0 || affected == _exons.Length - 1);
                string mechanism = cryptic is not null ? "Splice site, cryptic site"
                    : RetentionOrSkipping(retention);
                for (int k = 0; k < _exons.Length; k++)
                {
                    if (retention && (k == i || k == i + 1))
                    {
                        if (k == i)
                            exons.Add((_exons[i].Start, _exons[i + 1].End + _altLength - _refLength));
                        continue;
                    }

                    // Boundaries of exons beyond the variant move with the edited sequence.
                    int shift = _exons[k].Start >= end ? _altLength - _refLength : 0;
                    if (k != affected)
                        exons.Add((_exons[k].Start + shift, _exons[k].End + shift));
                    else if (cryptic is int junction)
                        exons.Add(donorHit
                            ? (_exons[k].Start + shift, junction)
                            : (junction, _exons[k].End + _altLength - _refLength));
                }

                return (exons, mechanism);
            }

            // A splice term without a canonical dinucleotide hit (frameshift intron): splicing as annotated.
            return (ShiftedExons(), "Splice site");
        }

        private static string RetentionOrSkipping(bool retention) =>
            retention ? "Splice site, intron retention" : "Splice site, exon skipping";

        // The variant changes a base of [from, to); an insertion must fall strictly inside.
        private bool Touches(int from, int to) =>
            _refLength == 0 ? _start > from && _start < to : _start < to && _start + _refLength > from;

        // Junction offsets -1, +1, -2, +2, … around the native one on the edited sequence.
        private static IEnumerable<int> Around(int native) =>
            Enumerable.Range(1, CrypticSearchDistance).SelectMany(d => new[] { native - d, native + d });

        // Index on the edited sequence of the native junction.
        private int NativeOnMutated(int junction) =>
            junction >= _start + _refLength ? junction + _altLength - _refLength : Math.Min(junction, _start + _altLength);

        private int? CrypticDonor(int donor, (int Start, int End) exon)
        {
            string motif = _reference.Substring(donor, Math.Min(2, _reference.Length - donor));
            double reference = DonorScore(_reference, donor);
            foreach (int junction in Around(NativeOnMutated(donor)))
            {
                if (junction <= exon.Start || junction + 6 > Mutated.Length || junction < 3)
                    continue;
                string dinucleotide = Mutated.Substring(junction, 2);
                if ((dinucleotide == "GT" || dinucleotide == motif) &&
                    Qualifies(DonorScore(Mutated, junction), reference))
                {
                    return junction;
                }
            }

            return null;
        }

        private int? CrypticAcceptor(int acceptor, (int Start, int End) exon)
        {
            string motif = acceptor >= 2 ? _reference.Substring(acceptor - 2, 2) : "AG";
            double reference = AcceptorScore(_reference, acceptor);
            int exonEnd = exon.End + _altLength - _refLength;
            foreach (int junction in Around(NativeOnMutated(acceptor)))
            {
                if (junction >= exonEnd || junction - 20 < 0 || junction + 3 > Mutated.Length)
                    continue;
                string dinucleotide = Mutated.Substring(junction - 2, 2);
                if ((dinucleotide == "AG" || dinucleotide == motif) &&
                    Qualifies(AcceptorScore(Mutated, junction), reference))
                {
                    return junction;
                }
            }

            return null;
        }

        private static bool Qualifies(double score, double reference) =>
            score > CrypticMinScore &&
            (score >= CrypticScoreThreshold || (reference > 0 && score / reference >= CrypticScoreRatio));

        // MaxEntScan windows: score5ss = 3 exonic + 6 intronic nt, score3ss = 20 intronic + 3 exonic nt.
        private static double DonorScore(string sequence, int junction) =>
            Score(sequence, junction - 3, 9, SpliceSitePredictor.ScoreDonorMaxEnt);

        private static double AcceptorScore(string sequence, int junction) =>
            Score(sequence, junction - 20, 23, SpliceSitePredictor.ScoreAcceptorMaxEnt);

        private static double Score(string sequence, int from, int length, Func<string, double> score)
        {
            if (from < 0 || from + length > sequence.Length)
                return double.NegativeInfinity;
            string window = sequence.Substring(from, length);
            return IsUnambiguous(window) ? score(window) : double.NegativeInfinity;
        }
    }
}
