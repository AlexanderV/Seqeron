using System.IO.Compression;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Analysis;

/// <summary>
/// The profile search of the SPAdes HMM stage (<c>spades.py --custom-hmms</c>, <c>--corona</c>, <c>--bio</c>) on the Plan7 <c>hmmsearch</c> port,
/// with the pipeline settings of <c>hmmer::HMMMatcher</c> (ablab/spades 3.15.5, <c>common/hmm/hmmmatcher.cpp</c>): gathering cutoffs, F1 0.02,
/// F2 0.001 and F3 = F2 (the reference passes <c>cfg.F2</c> as F3). The models are read from files supplied by the caller (for example the ones a
/// SPAdes installation ships under <c>share/spades</c>); the library embeds none.
/// </summary>
/// <remarks>
/// Only amino-acid <c>.hmm</c> / <c>.hmm.gz</c> profiles are read; the reference also accepts <c>.aa</c> / <c>.fa</c> / <c>.fna</c> query sequences,
/// which it turns into single-sequence models (not ported). The reference does not reseed the stochastic traceback per target; this port does,
/// as <c>hmmsearch</c> does.
/// </remarks>
public sealed class Plan7SpadesDomainMatcher : ISpadesDomainMatcher
{
    private static readonly Plan7ProfileHmm.Plan7SearchOptions Filters = new(true, 0.02, 1e-3, 1e-3, true);

    private readonly IReadOnlyList<Plan7ProfileHmm> _profiles;

    /// <summary>Creates a matcher over parsed profiles, searched in the given order.</summary>
    public Plan7SpadesDomainMatcher(IEnumerable<Plan7ProfileHmm> profiles)
    {
        ArgumentNullException.ThrowIfNull(profiles);
        _profiles = profiles.ToList();
        if (_profiles.Count == 0) throw new ArgumentException("At least one profile HMM is needed.", nameof(profiles));
        Models = _profiles.Select(p => new SpadesDomainModel(p.Name, p.Description, p.Length)).ToList();
    }

    /// <inheritdoc/>
    public IReadOnlyList<SpadesDomainModel> Models { get; }

    /// <summary>Reads the profiles of HMMER3 ASCII texts (each may hold several).</summary>
    public static Plan7SpadesDomainMatcher FromTexts(IEnumerable<string> hmmTexts)
    {
        ArgumentNullException.ThrowIfNull(hmmTexts);
        var profiles = new List<Plan7ProfileHmm>();
        foreach (string text in hmmTexts)
        {
            ArgumentNullException.ThrowIfNull(text);
            using var reader = new StringReader(text);
            profiles.AddRange(Plan7ProfileHmm.ParseAll(reader));
        }

        return new Plan7SpadesDomainMatcher(profiles);
    }

    /// <summary>
    /// <c>--custom-hmms PATH</c>: an HMM file, or a directory whose files ending in <c>hmm</c> / <c>hmm.gz</c> are read (in ordinal name order; the
    /// reference takes the file-system order of <c>os.listdir</c>).
    /// </summary>
    public static Plan7SpadesDomainMatcher FromPath(string path)
    {
        ArgumentException.ThrowIfNullOrEmpty(path);
        static bool IsHmm(string f) => f.EndsWith("hmm", StringComparison.Ordinal) || f.EndsWith("hmm.gz", StringComparison.Ordinal);
        List<string> files;
        if (Directory.Exists(path)) files = Directory.GetFiles(path).Where(IsHmm).OrderBy(f => f, StringComparer.Ordinal).ToList();
        else if (!File.Exists(path)) throw new FileNotFoundException("No such HMM file or directory.", path);
        else files = IsHmm(path) ? new List<string> { path } : new List<string>();
        if (files.Count == 0) throw new ArgumentException("Custom HMM folder does not contain any HMMs. They should have .hmm or .hmm.gz extension.", nameof(path));

        var profiles = new List<Plan7ProfileHmm>();
        foreach (string file in files)
        {
            using Stream raw = File.OpenRead(file);
            using Stream stream = file.EndsWith(".gz", StringComparison.Ordinal) ? new GZipStream(raw, CompressionMode.Decompress) : raw;
            using var reader = new StreamReader(stream);
            profiles.AddRange(Plan7ProfileHmm.ParseAll(reader));
        }

        return new Plan7SpadesDomainMatcher(profiles);
    }

    /// <inheritdoc/>
    public IReadOnlyList<SpadesDomainHit> Match(int model, IReadOnlyList<string> frames, double z)
    {
        ArgumentNullException.ThrowIfNull(frames);
        var profile = _profiles[model];
        var targets = frames.Select((f, i) => (Name: i.ToString(System.Globalization.CultureInfo.InvariantCulture), Sequence: f)).ToList();
        // --cut_ga; without a GA line p7_pli_NewModelThresholds leaves T = domT = incT = incdomT = 0
        var options = profile.GatheringCutoff is null
            ? new Plan7ProfileHmm.HmmSearchOptions(T: 0, DomT: 0, IncT: 0, IncDomT: 0, Z: z, DomZ: z, Filters: Filters)
            : new Plan7ProfileHmm.HmmSearchOptions(Z: z, DomZ: z, Cutoff: Plan7ProfileHmm.ModelCutoff.Gathering, Filters: Filters);
        return profile.HmmSearch(targets, options).Hits
            .Where(h => h.Included)
            .Select(h => new SpadesDomainHit(int.Parse(h.Name, System.Globalization.CultureInfo.InvariantCulture),
                h.Domains.Select(d => new SpadesDomainAlignment(d.Hit.AlignmentStart, d.Hit.AlignmentEnd, d.Hit.HmmFrom, d.Hit.HmmTo)).ToList()))
            .ToList();
    }
}
