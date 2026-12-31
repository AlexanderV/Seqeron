namespace Seqeron.Genomics.Analysis;

// hmmsearch reporting / inclusion thresholds and search-space sizes (B10 R16-WP18, F1530-F1534): p7_pipeline.c (p7_pli_TargetReportable, p7_pli_DomainReportable,
// p7_pli_TargetIncludable, p7_pli_DomainIncludable, p7_pli_NewModelThresholds) and p7_tophits.c (p7_tophits_Threshold): the sequence score and domains come from
// the filter cascade (RunHmmerFilters) and SearchSequence (p7_pli_postDomainDef); this partial adds the options -E -T --domE --domT --incE --incT --incdomE --incdomT
// -Z --domZ --cut_ga --cut_tc --cut_nc over a whole target set (Z and domZ depend on the set).
public sealed partial class Plan7ProfileHmm
{
    /// <summary>Which model-specific bit cutoff line replaces the E-value / score thresholds (<c>--cut_ga</c>, <c>--cut_tc</c>, <c>--cut_nc</c>).</summary>
    public enum ModelCutoff { None, Gathering, Trusted, Noise }

    /// <summary>
    /// <c>hmmsearch</c> threshold options. Defaults are those of the program: <c>-E 10 --domE 10 --incE 0.01 --incdomE 0.01</c>, Z = number of target sequences,
    /// domZ = number of reported sequences. A non-null <c>T</c> (<c>-T</c>) switches that threshold from E-value to bit score.
    /// </summary>
    /// <param name="E">Sequence reporting E-value (<c>-E</c>).</param>
    /// <param name="T">Sequence reporting bit score (<c>-T</c>), overrides <paramref name="E"/> when set.</param>
    /// <param name="DomE">Domain reporting E-value (<c>--domE</c>).</param>
    /// <param name="DomT">Domain reporting bit score (<c>--domT</c>).</param>
    /// <param name="IncE">Sequence inclusion E-value (<c>--incE</c>).</param>
    /// <param name="IncT">Sequence inclusion bit score (<c>--incT</c>).</param>
    /// <param name="IncDomE">Domain inclusion E-value (<c>--incdomE</c>).</param>
    /// <param name="IncDomT">Domain inclusion bit score (<c>--incdomT</c>).</param>
    /// <param name="Z">Fixed database size (<c>-Z</c>); null = number of targets.</param>
    /// <param name="DomZ">Fixed domain search space (<c>--domZ</c>); null = number of reported sequences.</param>
    /// <param name="Cutoff">Model cutoff (<c>--cut_ga</c> / <c>--cut_tc</c> / <c>--cut_nc</c>): T = incT = sequence cutoff, domT = incdomT = domain cutoff.</param>
    /// <param name="Filters">Filter cascade (<c>--F1 --F2 --F3 --nobias --max</c>).</param>
    /// <param name="Null2">false = <c>--nonull2</c> (no biased-composition score correction).</param>
    public sealed record HmmSearchOptions(
        double E = 10.0, double? T = null, double DomE = 10.0, double? DomT = null,
        double IncE = 0.01, double? IncT = null, double IncDomE = 0.01, double? IncDomT = null,
        double? Z = null, double? DomZ = null, ModelCutoff Cutoff = ModelCutoff.None, Plan7SearchOptions? Filters = null, bool Null2 = true);

    /// <summary>One domain of a <see cref="HmmSearchHit"/> with its E-values and flags.</summary>
    /// <param name="Hit">Envelope, alignment and null2-corrected score of the domain.</param>
    /// <param name="ConditionalEValue">c-Evalue: P × domZ.</param>
    /// <param name="IndependentEValue">i-Evalue: P × Z.</param>
    /// <param name="Reported">Domain passes the domain reporting threshold (sequence reported).</param>
    /// <param name="Included">Domain passes the domain inclusion threshold ('!' in the text output).</param>
    public sealed record HmmSearchDomain(DomainHit Hit, double ConditionalEValue, double IndependentEValue, bool Reported, bool Included);

    /// <summary>A target that passed the filter cascade and the sequence reporting threshold.</summary>
    /// <param name="Name">Target name.</param>
    /// <param name="Hit">Sequence score, bias and domains.</param>
    /// <param name="EValue">Full-sequence E-value: P × Z.</param>
    /// <param name="BestDomain">Index into <paramref name="Domains"/> of the best-scoring domain (first on ties).</param>
    /// <param name="Domains">All domains, ascending in the sequence.</param>
    /// <param name="Included">Sequence passes the inclusion threshold.</param>
    public sealed record HmmSearchHit(string Name, SequenceHit Hit, double EValue, int BestDomain, IReadOnlyList<HmmSearchDomain> Domains, bool Included);

    /// <summary>Reported hits (best first) with the search-space sizes used.</summary>
    /// <param name="Z">Database size used for sequence E-values and i-Evalues.</param>
    /// <param name="DomZ">Domain search space used for c-Evalues.</param>
    /// <param name="Hits">Reported sequences, descending by bit score (E-value order).</param>
    public sealed record HmmSearchResult(double Z, double DomZ, IReadOnlyList<HmmSearchHit> Hits);

    /// <summary>
    /// <c>hmmsearch</c> of this profile against <paramref name="targets"/> (<c>p7_Pipeline</c> per target, then <c>p7_tophits_Threshold</c>).
    /// </summary>
    /// <param name="targets">Target name and sequence pairs.</param>
    /// <param name="options">Thresholds and filters; null = the defaults of <c>hmmsearch</c>.</param>
    /// <param name="domainCache">Optional memo of the (threshold-independent) domain definition per target sequence, keyed by the sequence text: searches of the same profile with
    /// different options reuse it (only targets that pass the filter cascade are looked up or added).</param>
    /// <exception cref="ArgumentOutOfRangeException">A threshold, search-space size or filter limit of <paramref name="options"/> is NaN.</exception>
    /// <exception cref="InvalidOperationException">Profile not calibrated, or the requested cutoff line is absent (<c>GA bit thresholds unavailable</c>).</exception>
    public HmmSearchResult HmmSearch(IReadOnlyList<(string Name, string Sequence)> targets, HmmSearchOptions? options = null, IDictionary<string, SequenceHit>? domainCache = null)
        => HmmSearch(targets, options, domainCache, rng: null);

    /// <summary>
    /// Searches over successive target batches with one pipeline random generator that is never re-seeded (<c>pli-&gt;do_reseeding = FALSE</c>): the stochastic
    /// tracebacks of a multi-domain region continue the sequence of the previous ones, as in SPAdes' <c>hmmer::HMMMatcher</c>, whose results therefore depend
    /// on the order of the targets.
    /// </summary>
    internal sealed class UnreseededSearch(Plan7ProfileHmm profile)
    {
        private readonly EslLcgRandom _rng = new(EnsembleSeed);

        public HmmSearchResult Search(IReadOnlyList<(string Name, string Sequence)> targets, HmmSearchOptions options)
            => profile.HmmSearch(targets, options, null, _rng);
    }

    private HmmSearchResult HmmSearch(
        IReadOnlyList<(string Name, string Sequence)> targets, HmmSearchOptions? options, IDictionary<string, SequenceHit>? domainCache, EslLcgRandom? rng)
    {
        ArgumentNullException.ThrowIfNull(targets);
        var o = options ?? new HmmSearchOptions();
        foreach (double? value in new[] { o.E, o.T, o.DomE, o.DomT, o.IncE, o.IncT, o.IncDomE, o.IncDomT, o.Z, o.DomZ })
        {
            if (value is { } v && double.IsNaN(v))
                throw new ArgumentOutOfRangeException(nameof(options), "Thresholds, Z and domZ must be numbers.");
        }

        var st = RequireStatistics();

        double? t = o.T, domT = o.DomT, incT = o.IncT, incDomT = o.IncDomT;
        bool byE = o.T is null, domByE = o.DomT is null, incByE = o.IncT is null, incDomByE = o.IncDomT is null;
        if (o.Cutoff != ModelCutoff.None)
        {
            var c = o.Cutoff switch { ModelCutoff.Gathering => GatheringCutoff, ModelCutoff.Trusted => TrustedCutoff, _ => NoiseCutoff }
                ?? throw new InvalidOperationException($"{o.Cutoff} bit thresholds unavailable on model {Name}");
            t = incT = c.Sequence; domT = incDomT = c.Domain;
            byE = domByE = incByE = incDomByE = false;
        }

        double z = o.Z ?? targets.Count;
        var filters = o.Filters ?? new Plan7SearchOptions();
        double P(double bits) => ExponentialSurvival((float)bits, st.ForwardTau, st.ForwardLambda);
        bool Rep(double score, double p, double zz, bool e, double eMax, double? tMin)
            => e ? p * zz <= eMax : (float)score >= (float)tMin!.Value;

        var raw = new List<(string Name, SequenceHit Hit, double P)>();
        foreach (var (name, seq) in targets)
        {
            if (!RunHmmerFilters(seq, filters).Passed) continue;
            SequenceHit? hit;
            string key = o.Null2 ? seq : "\0nonull2\0" + seq; // the cache holds scores, which depend on null2
            if (domainCache is not null && domainCache.TryGetValue(key, out var cached)) hit = cached;
            else
            {
                hit = SearchSequence(seq, o.Null2, rng);
                if (hit is not null && domainCache is not null) domainCache[key] = hit;
            }

            if (hit is null) continue;
            double p = P(hit.BitScore);
            if (Rep(hit.BitScore, p, z, byE, o.E, t)) raw.Add((name, hit, p));
        }

        double domZ = o.DomZ ?? raw.Count;
        var hits = new List<HmmSearchHit>();
        foreach (var (name, hit, p) in raw)
        {
            bool included = Rep(hit.BitScore, p, z, incByE, o.IncE, incT);
            var doms = new List<HmmSearchDomain>();
            int best = 0;
            for (int d = 0; d < hit.Domains.Count; d++)
            {
                double bits = hit.Domains[d].Envelope.BitScore;
                double dp = P(bits);
                bool rep = Rep(bits, dp, domZ, domByE, o.DomE, domT);
                // with model cutoffs HMMER includes a domain by score even if the sequence is not included (p7_Pipeline); with general thresholds the sequence must be included (p7_tophits_Threshold)
                bool inc = rep && (o.Cutoff != ModelCutoff.None || included) && Rep(bits, dp, domZ, incDomByE, o.IncDomE, incDomT);
                doms.Add(new HmmSearchDomain(hit.Domains[d], dp * domZ, dp * z, rep, inc));
                if (bits > hit.Domains[best].Envelope.BitScore) best = d;
            }
            hits.Add(new HmmSearchHit(name, hit, p * z, best, doms, included));
        }

        // p7_tophits_SortBySortkey: inclusion by E-value sorts on -lnP, i.e. ascending P; otherwise descending bit score.
        var sorted = (incByE ? hits.OrderBy(h => h.EValue) : hits.OrderByDescending(h => h.Hit.BitScore)).ToList();
        return new HmmSearchResult(z, domZ, sorted);
    }
}
