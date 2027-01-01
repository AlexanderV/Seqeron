using System.Collections.Generic;
using System.Globalization;
using Seqeron.Genomics.Analysis;

namespace Seqeron.Genomics.Chromosome;

// Profile-HMM completeness (BUSCO-style; A11-1 of the B10 audit): BUSCO profile HMMs searched with Plan7ProfileHmm
// (hmmsearch-parity per-sequence score and domain table with HMM coordinates) against the ORF segments of the six-frame
// translation of the assembly; the domain table is classified by a line-by-line port of BUSCO's busco_tools/hmmer.py
// (parse_hmmer_output, sum_hmm_len, _sort_matches [odb10 / odb12 / odb12.2, BUSCO 6.1.0], _remove_duplicates, _remove_low_scoring_matches,
// consolidate_busco_lists).
//
// Route difference (documented): this route searches the stop-delimited ORF segments of the six-frame translation (gene id
// contig:start-end, 1-based inclusive nucleotide coordinates of the segment, strand-agnostic overlap rule as in BUSCO); introns are
// not modelled: a multi-exon gene is a set of ORF segments, hence typically Fragmented. BUSCO's default genome mode for eukaryotes
// (Miniprot: protein-to-genome mapping of the lineage reference proteins, hmmsearch on the translated hits, exon-level
// validate_output) is the separate pipeline of GenomeAssemblyAnalyzer.BuscoGenome.cs (AssessBuscoGenomeCompleteness), which reuses
// the search (SearchProfileTargets) and the classification state of this file.
public static partial class GenomeAssemblyAnalyzer
{
    /// <summary>hmmsearch default sequence E-value reporting threshold (<c>-E 10</c>).</summary>
    public const double ProfileReportEValue = 10.0;

    /// <summary>hmmsearch default Forward-filter P-value threshold (<c>--F3 1e-5</c>); the default of <see cref="Plan7ProfileHmm.Plan7SearchOptions.F3"/>.</summary>
    public const double ProfileForwardFilterP = 1e-5;

    /// <summary>
    /// BUSCO dataset generation, which selects the length rule of <c>hmmer.py</c> <c>_sort_matches</c> (BUSCO 6.1.0, <c>datasets_version</c>).
    /// </summary>
    public enum BuscoDatasetVersion
    {
        /// <summary>odb10: <c>zeta = (mean − matched HMM length) / sd</c>; −2 ≤ zeta ≤ 2 complete, zeta &lt; −2 very large, else fragment.</summary>
        Odb10,

        /// <summary>
        /// Legacy odb12 (no <c>lengths_cutoff</c> file, <c>hmmer.py</c> final <c>else</c>): complete when the matched HMM length ≥ 0.8 × profile length,
        /// else fragment; there is no very-large class.
        /// </summary>
        Odb12,

        /// <summary>
        /// odb12.2 and later (<c>lengths_cutoff</c> = id, median length, scaled MAD): the <b>target</b> length <c>tlen</c> is compared with
        /// <c>lower = min(0.9·median, median − min(25, 2·smad), 0.8·profile length)</c> and <c>upper = 1.5·median</c>: complete inside, very large
        /// above, fragment below.
        /// </summary>
        Odb12_2,
    }

    /// <summary>
    /// BUSCO release whose <c>hmmer.py</c> row handling is ported (the odb10 length rule is the same; the domain-row bookkeeping differs).
    /// </summary>
    public enum BuscoRelease
    {
        /// <summary>
        /// BUSCO 6.1.0 (default): rows of a target are grouped, the matched HMM length is the union of the HMM ranges of the rows
        /// (<c>sum_hmm_len</c>, +1 inclusive), targets are visited in order of decreasing matched length then score.
        /// </summary>
        Busco6,

        /// <summary>
        /// BUSCO 5.x (checked against 5.5.0, odb10 and protein mode only): every domain row at or above the score cut-off is one record in domtblout order and the
        /// size of a target is the plain sum of <c>hmm_to - hmm_from</c> over its rows (no +1, overlapping or repeated domains count twice); protein ids of the
        /// form <c>sequence:start-end</c> (optionally <c>_suffix</c>) go through <c>remove_overlaps</c>.
        /// </summary>
        Busco5,
    }

    /// <summary>
    /// BUSCO cut-offs of one profile: <c>scores_cutoff</c> score; <c>lengths_cutoff</c> mean and sd (odb10) or median and scaled MAD (odb12.2,
    /// kept in <paramref name="MeanLength"/> / <paramref name="Sigma"/>; unused by legacy odb12).
    /// </summary>
    /// <param name="ScoreCutoff">Minimum hmmsearch sequence bit score (scores_cutoff column 2).</param>
    /// <param name="MeanLength">Mean BUSCO protein length (odb10 lengths_cutoff column 4) or the median length (odb12.2 column 2).</param>
    /// <param name="Sigma">Standard deviation of the length (odb10 column 3; 0 becomes 1 as in BUSCO) or the scaled MAD (odb12.2 column 3, kept as is).</param>
    public readonly record struct BuscoProfileCutoff(double ScoreCutoff, double MeanLength, double Sigma);

    /// <summary>One <c>hmmsearch --domtblout</c> domain row, the fields BUSCO's parser uses.</summary>
    /// <param name="TargetName">Target name; in genome mode <c>x|gene_id|y</c> (gene id = parts[1..-1], BUSCO <c>get_gene_id</c>).</param>
    /// <param name="TargetLength">tlen.</param>
    /// <param name="QueryLength">qlen (profile length).</param>
    /// <param name="SequenceScore">Full-sequence score (domtblout column 8).</param>
    /// <param name="HmmFrom">hmm coord from.</param>
    /// <param name="HmmTo">hmm coord to.</param>
    /// <param name="EnvFrom">env coord from.</param>
    /// <param name="EnvTo">env coord to.</param>
    public readonly record struct HmmerDomainRow(
        string TargetName, int TargetLength, int QueryLength, double SequenceScore,
        int HmmFrom, int HmmTo, int EnvFrom, int EnvTo);

    /// <summary>Final BUSCO class of one profile.</summary>
    public enum BuscoProfileClass { Single, Duplicated, Fragmented, Missing }

    /// <summary>The call for one profile.</summary>
    /// <param name="ProfileId">Profile (BUSCO) id.</param>
    /// <param name="Class">Single / Duplicated / Fragmented / Missing.</param>
    /// <param name="GeneIds">Gene ids (contig:start-end) kept for the profile after the BUSCO filters.</param>
    /// <param name="BestScore">Best bit score among the kept matches (NaN when Missing).</param>
    public sealed record ProfileBuscoCall(string ProfileId, BuscoProfileClass Class, IReadOnlyList<string> GeneIds, double BestScore);

    /// <summary>Summary plus the per-profile calls.</summary>
    public sealed record ProfileCompletenessReport(CompletenessResult Summary, IReadOnlyList<ProfileBuscoCall> Calls);

    /// <summary>A profile with its BUSCO cut-offs.</summary>
    public sealed record BuscoProfile(string Id, Plan7ProfileHmm Profile, BuscoProfileCutoff Cutoff);

    /// <summary>Parses a BUSCO <c>scores_cutoff</c> file (<c>id score</c> per line; blank lines skipped).</summary>
    public static IReadOnlyDictionary<string, double> ParseBuscoScoreCutoffs(string text)
    {
        ArgumentNullException.ThrowIfNull(text);
        var d = new Dictionary<string, double>(StringComparer.Ordinal);
        foreach (var line in text.Split('\n'))
        {
            var f = line.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
            if (f.Length == 0) continue;
            if (f.Length < 2) throw new FormatException($"scores_cutoff line '{line.Trim()}' has fewer than 2 columns.");
            d[f[0]] = double.Parse(f[1], CultureInfo.InvariantCulture);
        }
        return d;
    }

    /// <summary>
    /// Parses a BUSCO odb10 <c>lengths_cutoff</c> file: <c>id ? sd length</c>; column 3 is the standard deviation
    /// (0 → 1, BUSCO <c>_load_length</c>) and column 4 the mean length.
    /// </summary>
    public static IReadOnlyDictionary<string, (double MeanLength, double Sigma)> ParseBuscoLengthCutoffs(string text)
    {
        ArgumentNullException.ThrowIfNull(text);
        var d = new Dictionary<string, (double, double)>(StringComparer.Ordinal);
        foreach (var line in text.Split('\n'))
        {
            var f = line.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
            if (f.Length == 0) continue;
            if (f.Length < 4) throw new FormatException($"lengths_cutoff line '{line.Trim()}' has fewer than 4 columns.");
            double sd = double.Parse(f[2], CultureInfo.InvariantCulture);
            d[f[0]] = (double.Parse(f[3], CultureInfo.InvariantCulture), sd == 0.0 ? 1.0 : sd);
        }
        return d;
    }

    /// <summary>
    /// Parses a BUSCO odb12.2 <c>lengths_cutoff</c> file: <c>id median scaled_MAD</c> (<c>hmmer.py</c> <c>_load_length</c>, non-odb10 branch:
    /// <c>line[1]</c> = median, <c>line[2]</c> = scaled MAD; no 0 → 1 replacement). The tuple order matches <see cref="ParseBuscoLengthCutoffs"/>
    /// (length, sigma).
    /// </summary>
    public static IReadOnlyDictionary<string, (double MeanLength, double Sigma)> ParseBuscoLengthCutoffsOdb12_2(string text)
    {
        ArgumentNullException.ThrowIfNull(text);
        var d = new Dictionary<string, (double, double)>(StringComparer.Ordinal);
        foreach (var line in text.Split('\n'))
        {
            var f = line.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
            if (f.Length == 0) continue;
            if (f.Length < 3) throw new FormatException($"lengths_cutoff line '{line.Trim()}' has fewer than 3 columns.");
            d[f[0]] = (double.Parse(f[1], CultureInfo.InvariantCulture), double.Parse(f[2], CultureInfo.InvariantCulture));
        }
        return d;
    }

    /// <summary>
    /// BUSCO-style completeness with profile HMMs given as HMMER3 text (<c>.hmm</c>) and the BUSCO cut-off files.
    /// </summary>
    /// <param name="assembly">Assembly sequences (id, nucleotides).</param>
    /// <param name="profileHmmTexts">Profiles (id = BUSCO id = .hmm file name stem, HMMER3 text of one model).</param>
    /// <param name="scoresCutoffText">BUSCO <c>scores_cutoff</c> content.</param>
    /// <param name="lengthsCutoffText">BUSCO <c>lengths_cutoff</c> content (odb10: id, ?, sd, mean; odb12.2: id, median, scaled MAD; may be null for legacy <see cref="BuscoDatasetVersion.Odb12"/>, which has no such file).</param>
    /// <param name="minOrfLength">Shortest ORF segment (residues) searched (default 1 = all segments).</param>
    /// <param name="geneticCode">Genetic code of the six-frame translation (default Standard; BUSCO translates with the code of the clade).</param>
    /// <param name="datasetVersion">BUSCO length rule (default <see cref="BuscoDatasetVersion.Odb10"/>, the behaviour before odb12 support).</param>
    /// <param name="filters">hmmsearch filter cascade (default null = <c>hmmsearch</c> defaults: MSV, bias, Viterbi, Forward filters on; <see cref="Plan7ProfileHmm.Plan7SearchOptions.Max"/> = <c>--max</c>).</param>
    public static CompletenessResult AssessProfileCompleteness(
        IEnumerable<(string Id, string Sequence)> assembly,
        IEnumerable<(string Id, string HmmText)> profileHmmTexts,
        string scoresCutoffText, string? lengthsCutoffText, int minOrfLength = 1, GeneticCode? geneticCode = null,
        BuscoDatasetVersion datasetVersion = BuscoDatasetVersion.Odb10, Plan7ProfileHmm.Plan7SearchOptions? filters = null)
    {
        var profiles = ParseBuscoProfiles(profileHmmTexts, scoresCutoffText, lengthsCutoffText, datasetVersion);
        return AssessProfileCompleteness(assembly, profiles, minOrfLength, geneticCode, datasetVersion, filters).Summary;
    }

    /// <summary>
    /// Builds the <see cref="BuscoProfile"/>s of a lineage from the HMMER3 texts and the <c>scores_cutoff</c> / <c>lengths_cutoff</c> files
    /// (the <c>lengths_cutoff</c> layout follows <paramref name="datasetVersion"/>; legacy odb12 has none).
    /// </summary>
    /// <exception cref="ArgumentException">A profile has no cut-off entry.</exception>
    public static IReadOnlyList<BuscoProfile> ParseBuscoProfiles(
        IEnumerable<(string Id, string HmmText)> profileHmmTexts, string scoresCutoffText, string? lengthsCutoffText,
        BuscoDatasetVersion datasetVersion = BuscoDatasetVersion.Odb10)
    {
        ArgumentNullException.ThrowIfNull(profileHmmTexts);
        var scores = ParseBuscoScoreCutoffs(scoresCutoffText);
        IReadOnlyDictionary<string, (double MeanLength, double Sigma)>? lengths = datasetVersion switch
        {
            BuscoDatasetVersion.Odb12 => null,
            BuscoDatasetVersion.Odb12_2 => ParseBuscoLengthCutoffsOdb12_2(lengthsCutoffText ?? throw new ArgumentNullException(nameof(lengthsCutoffText))),
            _ => ParseBuscoLengthCutoffs(lengthsCutoffText ?? throw new ArgumentNullException(nameof(lengthsCutoffText))),
        };
        var profiles = new List<BuscoProfile>();
        foreach (var (id, text) in profileHmmTexts)
        {
            if (!scores.TryGetValue(id, out double sc)) throw new ArgumentException($"No scores_cutoff entry for profile '{id}'.", nameof(scoresCutoffText));
            (double MeanLength, double Sigma) len = (0.0, 1.0);
            if (lengths is not null && !lengths.TryGetValue(id, out len)) throw new ArgumentException($"No lengths_cutoff entry for profile '{id}'.", nameof(lengthsCutoffText));
            profiles.Add(new BuscoProfile(id, Plan7ProfileHmm.Parse(text), new BuscoProfileCutoff(sc, len.MeanLength, len.Sigma)));
        }
        return profiles;
    }

    /// <summary>
    /// BUSCO-style completeness with parsed profiles: every profile is searched against the ORF segments of the
    /// six-frame translation; classification follows BUSCO <c>hmmer.py</c>.
    /// </summary>
    /// <remarks>
    /// Search (hmmsearch parity): the filter cascade of <c>p7_Pipeline</c> (<see cref="Plan7ProfileHmm.RunHmmerFilters"/>: MSV P ≤ F1 0.02,
    /// bias filter, Viterbi P ≤ F2 1e-3, Forward P ≤ F3 1e-5; <paramref name="filters"/> = null is the <c>hmmsearch</c> default, <c>Max</c> = <c>--max</c>;
    /// needs a calibrated profile, otherwise all segments are scored), then <see cref="Plan7ProfileHmm.SearchSequence(string)"/>; sequences are reported when E = P·Z ≤
    /// <see cref="ProfileReportEValue"/> (Z = number of searched segments), domains when i-Evalue·domZ ≤ 10 (domZ = number of
    /// reported sequences). Complete / Duplicated / Fragmented / Missing counts as in BUSCO <c>consolidate_busco_lists</c>.
    /// </remarks>
    public static ProfileCompletenessReport AssessProfileCompleteness(
        IEnumerable<(string Id, string Sequence)> assembly, IReadOnlyList<BuscoProfile> profiles, int minOrfLength = 1, GeneticCode? geneticCode = null,
        BuscoDatasetVersion datasetVersion = BuscoDatasetVersion.Odb10, Plan7ProfileHmm.Plan7SearchOptions? filters = null)
    {
        ArgumentNullException.ThrowIfNull(assembly);
        ArgumentNullException.ThrowIfNull(profiles);
        if (minOrfLength < 1) throw new ArgumentOutOfRangeException(nameof(minOrfLength), minOrfLength, "The minimum ORF length must be at least 1.");
        var seqs = MaterializeAssembly(assembly, nameof(assembly));
        if (profiles.Count == 0)
            return new ProfileCompletenessReport(new CompletenessResult(0, 0, 0, 0, 0, 0, 0, 0), []);
        if (profiles.Select(p => p.Id).Distinct(StringComparer.Ordinal).Count() != profiles.Count)
            throw new ArgumentException("Profile ids must be unique.", nameof(profiles));
        foreach (var p in profiles)
            if (datasetVersion == BuscoDatasetVersion.Odb10 && !(p.Cutoff.Sigma > 0)) throw new ArgumentException($"Profile '{p.Id}' needs a positive length sigma.", nameof(profiles));

        var segments = FindOrfSegments(seqs, minOrfLength, geneticCode);
        var cutoffs = new Dictionary<string, BuscoProfileCutoff>(StringComparer.Ordinal);
        var perProfile = new List<(string Id, IReadOnlyList<HmmerDomainRow> Rows)>();
        foreach (var p in profiles)
        {
            cutoffs[p.Id] = p.Cutoff;
            perProfile.Add((p.Id, SearchProfileSegments(p.Profile, segments, filters)));
        }
        return ClassifyProfileDomainRows(perProfile, cutoffs, profiles.Select(p => p.Id).ToList(), proteinsMode: false, datasetVersion);
    }

    /// <summary>
    /// BUSCO protein mode (<c>busco -m proteins</c>): the profiles are searched directly against the given protein sequences
    /// (<c>hmmsearch --domtblout</c>, Z = number of proteins) and the domain tables are classified by <c>hmmer.py</c>; the gene id of a hit is
    /// the protein id (no overlap check).
    /// </summary>
    /// <param name="proteins">Proteins (id = first header token, unique; amino-acid letters, a trailing or inner '*' is not accepted).</param>
    /// <param name="profiles">Profiles with their cut-offs.</param>
    /// <param name="datasetVersion">Length rule (default odb10).</param>
    /// <param name="release">BUSCO release of the row handling (default <see cref="BuscoRelease.Busco6"/>; the 5.5.0 behaviour is <see cref="BuscoRelease.Busco5"/>).</param>
    /// <param name="filters">hmmsearch filter cascade (default null = <c>hmmsearch</c> defaults).</param>
    public static ProfileCompletenessReport AssessProfileProteinCompleteness(
        IEnumerable<(string Id, string Sequence)> proteins, IReadOnlyList<BuscoProfile> profiles,
        BuscoDatasetVersion datasetVersion = BuscoDatasetVersion.Odb10, BuscoRelease release = BuscoRelease.Busco6,
        Plan7ProfileHmm.Plan7SearchOptions? filters = null)
    {
        ArgumentNullException.ThrowIfNull(proteins);
        ArgumentNullException.ThrowIfNull(profiles);
        var targets = new List<(string Name, string Protein)>();
        var names = new HashSet<string>(StringComparer.Ordinal);
        foreach (var (id, seq) in proteins)
        {
            if (string.IsNullOrEmpty(id) || id.Any(char.IsWhiteSpace)) throw new ArgumentException($"Protein id '{id}' must be a non-empty token without whitespace.", nameof(proteins));
            if (!names.Add(id)) throw new ArgumentException($"Duplicate protein id '{id}'.", nameof(proteins));
            if (string.IsNullOrEmpty(seq)) throw new ArgumentException($"Protein '{id}' is empty.", nameof(proteins));
            targets.Add((id, SequenceCase.ToUpperAscii(seq)));
        }
        if (profiles.Count == 0)
            return new ProfileCompletenessReport(new CompletenessResult(0, 0, 0, 0, 0, 0, 0, 0), []);
        if (profiles.Select(p => p.Id).Distinct(StringComparer.Ordinal).Count() != profiles.Count)
            throw new ArgumentException("Profile ids must be unique.", nameof(profiles));
        foreach (var p in profiles)
            if (datasetVersion == BuscoDatasetVersion.Odb10 && !(p.Cutoff.Sigma > 0)) throw new ArgumentException($"Profile '{p.Id}' needs a positive length sigma.", nameof(profiles));

        var cutoffs = new Dictionary<string, BuscoProfileCutoff>(StringComparer.Ordinal);
        var perProfile = new List<(string Id, IReadOnlyList<HmmerDomainRow> Rows)>();
        foreach (var p in profiles)
        {
            cutoffs[p.Id] = p.Cutoff;
            perProfile.Add((p.Id, SearchProfileTargets(p.Profile, targets, filters)));
        }
        return ClassifyProfileDomainRows(perProfile, cutoffs, profiles.Select(p => p.Id).ToList(), proteinsMode: true, datasetVersion, release);
    }

    /// <summary>A stop-delimited ORF segment of the six-frame translation.</summary>
    /// <param name="ContigId">Assembly sequence id.</param>
    /// <param name="Start">1-based inclusive nucleotide start on the forward strand.</param>
    /// <param name="End">1-based inclusive nucleotide end on the forward strand.</param>
    /// <param name="Strand">'+' or '-'.</param>
    /// <param name="Frame">Translation frame (+1..+3, −1..−3).</param>
    /// <param name="Protein">Amino-acid sequence of the segment (no '*').</param>
    public readonly record struct OrfSegment(string ContigId, int Start, int End, char Strand, int Frame, string Protein)
    {
        /// <summary>BUSCO genome-mode target name <c>|contig:start-end|strand</c> (gene id = <c>contig:start-end</c>).</summary>
        public string TargetName => $"|{ContigId}:{Start}-{End}|{Strand}";
    }

    /// <summary>
    /// Splits the six-frame translation (<see cref="Translator.TranslateSixFrames(string, GeneticCode?)"/>) at '*' into
    /// ORF segments with their nucleotide coordinates.
    /// </summary>
    /// <param name="assembly">Assembly sequences.</param>
    /// <param name="minLength">Shortest segment kept, in residues (default 1).</param>
    /// <param name="geneticCode">Genetic code whose stop codons delimit the segments (default Standard = NCBI table 1).</param>
    public static IReadOnlyList<OrfSegment> FindOrfSegments(IEnumerable<(string Id, string Sequence)> assembly, int minLength = 1, GeneticCode? geneticCode = null)
    {
        ArgumentNullException.ThrowIfNull(assembly);
        if (minLength < 1) throw new ArgumentOutOfRangeException(nameof(minLength), minLength, "The minimum ORF length must be at least 1.");
        var result = new List<OrfSegment>();
        foreach (var (id, raw) in MaterializeAssembly(assembly, nameof(assembly)))
        {
            int len = raw.Length;
            foreach (var (frame, prot) in Translator.TranslateSixFrames(raw, geneticCode).OrderByDescending(f => f.Key).Select(f => (f.Key, f.Value.Sequence)))
            {
                int off = Math.Abs(frame) - 1;
                int a = 0;
                while (a <= prot.Length)
                {
                    int b = prot.IndexOf('*', a);
                    if (b < 0) b = prot.Length;
                    if (b - a >= minLength)
                    {
                        int fs, fe; // 0-based forward-strand nucleotide span of residues [a, b)
                        if (frame > 0) { fs = off + 3 * a; fe = off + 3 * b - 1; }
                        else { fs = len - (off + 3 * b); fe = len - 1 - (off + 3 * a); }
                        result.Add(new OrfSegment(id, fs + 1, fe + 1, frame > 0 ? '+' : '-', frame, prot.Substring(a, b - a)));
                    }
                    a = b + 1;
                }
            }
        }
        return result;
    }

    // hmmsearch of one profile against the ORF segments → domtblout-like rows (reported sequences, reported domains).
    private static IReadOnlyList<HmmerDomainRow> SearchProfileSegments(
        Plan7ProfileHmm profile, IReadOnlyList<OrfSegment> segments, Plan7ProfileHmm.Plan7SearchOptions? filters)
        => SearchProfileTargets(profile, segments.Select(s => (s.TargetName, s.Protein)).ToList(), filters);

    /// <summary>
    /// The sequence score as <c>hmmsearch --domtblout</c> prints it (<c>%6.1f</c>, one decimal): BUSCO's <c>parse_hmmer_output</c> reads this printed value,
    /// so the score cut-off, the 85 % rule of <c>_remove_low_scoring_matches</c> and the full_table score all work on the rounded score.
    /// </summary>
    public static double DomtblScore(double bitScore)
        => double.Parse(bitScore.ToString("F1", CultureInfo.InvariantCulture), CultureInfo.InvariantCulture);

    // hmmsearch of one profile against a target file (name, protein): Z = number of target sequences of the file.
    internal static IReadOnlyList<HmmerDomainRow> SearchProfileTargets(
        Plan7ProfileHmm profile, IReadOnlyList<(string Name, string Protein)> targets, Plan7ProfileHmm.Plan7SearchOptions? filters)
    {
        double z = targets.Count;
        var hits = new List<(string Name, string Protein, Plan7ProfileHmm.SequenceHit Hit)>();
        foreach (var (name, protein) in targets)
        {
            if (!profile.RunHmmerFilters(protein, filters).Passed) continue;
            var hit = profile.SearchSequence(protein);
            if (hit is null) continue;
            if (profile.Statistics is not null && hit.PValue * z > ProfileReportEValue) continue;
            hits.Add((name, protein, hit));
        }
        double domZ = hits.Count;
        var rows = new List<HmmerDomainRow>();
        foreach (var (name, protein, hit) in hits)
        {
            foreach (var d in hit.Domains)
            {
                if (profile.Statistics is not null && d.Envelope.IndependentEValue * domZ > ProfileReportEValue) continue;
                rows.Add(new HmmerDomainRow(name, protein.Length, profile.Length, DomtblScore(hit.BitScore),
                    d.HmmFrom, d.HmmTo, d.Envelope.EnvelopeStart, d.Envelope.EnvelopeEnd));
            }
        }
        return rows;
    }

    /// <summary>
    /// BUSCO <c>hmmer.py</c> classification of per-profile domain tables (port; length rule of <paramref name="datasetVersion"/>).
    /// </summary>
    /// <param name="perProfileRows">For each profile id (in BUSCO's sorted-file order) its domain rows.</param>
    /// <param name="cutoffs">Score / length cut-offs per profile id.</param>
    /// <param name="allProfileIds">All profile ids (Missing = not Complete / Fragmented).</param>
    /// <param name="proteinsMode">True = BUSCO "proteins" mode (gene id = target name, no overlap check).</param>
    /// <param name="datasetVersion">Length rule (default odb10, as before).</param>
    /// <param name="release">BUSCO release of the row handling (default <see cref="BuscoRelease.Busco6"/>; <see cref="BuscoRelease.Busco5"/> needs odb10).</param>
    public static ProfileCompletenessReport ClassifyProfileDomainRows(
        IReadOnlyList<(string Id, IReadOnlyList<HmmerDomainRow> Rows)> perProfileRows,
        IReadOnlyDictionary<string, BuscoProfileCutoff> cutoffs, IReadOnlyList<string> allProfileIds, bool proteinsMode,
        BuscoDatasetVersion datasetVersion = BuscoDatasetVersion.Odb10, BuscoRelease release = BuscoRelease.Busco6)
    {
        if (release == BuscoRelease.Busco5 && datasetVersion != BuscoDatasetVersion.Odb10)
            throw new ArgumentException("The BUSCO 5 row handling exists for odb10 datasets only.", nameof(release));
        if (release == BuscoRelease.Busco5 && !proteinsMode)
            throw new ArgumentException("The BUSCO 5 row handling is ported for protein mode (gene id = target name) only.", nameof(release));
        ArgumentNullException.ThrowIfNull(perProfileRows);
        ArgumentNullException.ThrowIfNull(cutoffs);
        ArgumentNullException.ThrowIfNull(allProfileIds);
        var st = new BuscoState();
        foreach (var (id, rows) in perProfileRows)
        {
            var cut = cutoffs[id];
            st.Add(id, SortMatches(ParseHmmerRows(rows, cut, proteinsMode, release), cut, datasetVersion));
        }
        st.RemoveDuplicates();
        BuscoState.RemoveLowScoring(st.Complete, st.MatchedComplete);
        BuscoState.RemoveLowScoring(st.VeryLarge, st.MatchedVeryLarge);
        BuscoState.RemoveLowScoring(st.Fragment, st.MatchedFragment);

        var calls = new Dictionary<string, ProfileBuscoCall>(StringComparer.Ordinal);
        foreach (var dict in new[] { st.Complete, st.VeryLarge })
            foreach (var (id, genes) in dict)
                calls[id] = new ProfileBuscoCall(id, genes.Count == 1 ? BuscoProfileClass.Single : BuscoProfileClass.Duplicated,
                    genes.Keys.ToList(), genes.Values.SelectMany(l => l).Max(m => m.BitScore));
        foreach (var (id, genes) in st.Fragment)
        {
            var best = genes.SelectMany(g => g.Value.Select(m => (Gene: g.Key, m.BitScore))).MaxBy(x => x.BitScore);
            calls[id] = new ProfileBuscoCall(id, BuscoProfileClass.Fragmented, [best.Gene], best.BitScore);
        }
        var all = new List<ProfileBuscoCall>();
        int single = 0, dup = 0, frag = 0, missing = 0;
        foreach (string id in allProfileIds)
        {
            if (!calls.TryGetValue(id, out var c)) { c = new ProfileBuscoCall(id, BuscoProfileClass.Missing, [], double.NaN); }
            switch (c.Class)
            {
                case BuscoProfileClass.Single: single++; break;
                case BuscoProfileClass.Duplicated: dup++; break;
                case BuscoProfileClass.Fragmented: frag++; break;
                default: missing++; break;
            }
            all.Add(c);
        }
        int n = allProfileIds.Count, complete = single + dup;
        var summary = n == 0 ? new CompletenessResult(0, 0, 0, 0, 0, 0, 0, 0)
            : new CompletenessResult(n, complete, single, dup, frag, missing, complete / (double)n * 100, dup / (double)n * 100);
        return new ProfileCompletenessReport(summary, all);
    }

    private sealed class BuscoMatch
    {
        public double BitScore;
        public double Length;
        public string OrigGeneId = "";
        public int MatchedLength;
        public int ProfileLength;
        public double Score;
        public int TargetLength;
        // genome-mode (miniprot) bookkeeping of hmmer.py: "ref gene ID" and the envelope coordinates of all domain rows of the target
        public string RefGeneId = "";
        public List<(int From, int To)> EnvCoords = [];
    }

    // parse_hmmer_output (domtblout rows of ONE profile) → gene id → records (insertion ordered).
    private static OrderedDictionary<string, List<BuscoMatch>> ParseHmmerRows(
        IReadOnlyList<HmmerDomainRow> rows, BuscoProfileCutoff cut, bool proteinsMode, BuscoRelease release = BuscoRelease.Busco6)
    {
        if (release == BuscoRelease.Busco5)
            return RemoveOverlapsBusco5(ParseHmmerRowsBusco5(rows, cut));
        var byTarget = new OrderedDictionary<string, List<HmmerDomainRow>>(StringComparer.Ordinal);
        foreach (var r in rows)
        {
            if (!byTarget.TryGetValue(r.TargetName, out var l)) byTarget[r.TargetName] = l = [];
            l.Add(r);
        }
        // sort_hmmer_results: per target the domain rows with the maximal score (= all rows), matched length = union.
        var lengths = new Dictionary<string, int>(StringComparer.Ordinal);
        var scores = new Dictionary<string, double>(StringComparer.Ordinal);
        foreach (var (t, l) in byTarget)
        {
            double max = l.Max(x => x.SequenceScore);
            lengths[t] = SumHmmLen(l.Where(x => x.SequenceScore == max).Select(x => (x.HmmFrom, x.HmmTo)).ToList());
            scores[t] = max;
        }
        // Python sorted() is stable; np.unique orders matches alphabetically before the sort.
        var alphabetical = byTarget.Keys.OrderBy(k => k, StringComparer.Ordinal).ToList();
        var sorted = alphabetical.OrderBy(k => -lengths[k]).ThenBy(k => -scores[k]).ToList();

        var records = new OrderedDictionary<string, List<BuscoMatch>>(StringComparer.Ordinal);
        var matchedGenes = new List<string>();
        var processed = new HashSet<string>(StringComparer.Ordinal);
        foreach (string target in sorted)
        {
            var hits = byTarget[target];
            string geneId = GetGeneId(target, proteinsMode);
            double score = hits[0].SequenceScore;
            if (!proteinsMode && !processed.Contains(target) && CheckOverlap(matchedGenes, geneId)) continue;
            if (score < cut.ScoreCutoff) continue;
            if (!records.TryGetValue(geneId, out var list)) records[geneId] = list = [];
            list.Add(new BuscoMatch
            {
                MatchedLength = lengths[target], ProfileLength = hits[0].QueryLength, Score = score,
                TargetLength = hits[0].TargetLength, OrigGeneId = target, RefGeneId = target,
                EnvCoords = hits.Select(h => (h.EnvFrom, h.EnvTo)).ToList(),
            });
            if (!matchedGenes.Contains(geneId)) { matchedGenes.Add(geneId); processed.Add(target); }
        }
        return records;
    }

    // BUSCO 5.5.0 parse_hmmer_output (protein / non-miniprot path): rows in domtblout order; a row below the score cut-off is dropped, every other row
    // is appended to its target's records with hmm_len = hmm_end - hmm_start; _sort_matches then sums hmm_len over the records of the target and takes
    // the score of the first record. No overlap check (proteins mode and the ':'-less ids of remove_overlaps' ValueError path).
    private static OrderedDictionary<string, List<BuscoMatch>> ParseHmmerRowsBusco5(IReadOnlyList<HmmerDomainRow> rows, BuscoProfileCutoff cut)
    {
        var perTarget = new OrderedDictionary<string, List<HmmerDomainRow>>(StringComparer.Ordinal);
        foreach (var r in rows)
        {
            if (r.SequenceScore < cut.ScoreCutoff) continue;
            if (!perTarget.TryGetValue(r.TargetName, out var l)) perTarget[r.TargetName] = l = [];
            l.Add(r);
        }
        var records = new OrderedDictionary<string, List<BuscoMatch>>(StringComparer.Ordinal);
        foreach (var (target, l) in perTarget)
        {
            records[target] =
            [
                new BuscoMatch
                {
                    MatchedLength = l.Sum(r => r.HmmTo - r.HmmFrom), ProfileLength = l[0].QueryLength, Score = l[0].SequenceScore,
                    TargetLength = l[0].TargetLength, OrigGeneId = target, RefGeneId = target, EnvCoords = l.Select(h => (h.EnvFrom, h.EnvTo)).ToList(),
                },
            ];
        }
        return records;
    }

    // BUSCO 5.5.0 HMMERRunner.remove_overlaps (pandas): applies when EVERY record id is 'sequence:low-high[_suffix]' (any id that does not split into exactly
    // two ':' parts, or whose coordinates are not two integers, makes the ValueError handler return all records unfiltered). Per sequence and per record
    // i (sorted by low coordinate), every other record j whose low coordinate lies in [low_i, high_i) loses against i when score_i >= score_j, else i is
    // removed (the 'overlaps with removed entries' skip never fires: its key is formatted from a pandas row). Equal coordinates and equal scores remove both.
    private static OrderedDictionary<string, List<BuscoMatch>> RemoveOverlapsBusco5(OrderedDictionary<string, List<BuscoMatch>> records)
    {
        var parsed = new List<(string Id, string Seq, long Low, long High, double Score)>();
        foreach (var (id, list) in records)
        {
            var parts = id.Split(':');
            if (parts.Length != 2) return records;
            var range = parts[1].Split('_')[0].Split('-');
            if (range.Length != 2 || !TryPythonInt(range[0], out long a) || !TryPythonInt(range[1], out long b)) return records;
            parsed.Add((id, parts[0], Math.Min(a, b), Math.Max(a, b), list[0].Score));
        }
        var remove = new HashSet<string>(StringComparer.Ordinal);
        foreach (var group in parsed.GroupBy(r => r.Seq, StringComparer.Ordinal))
        {
            var rows = group.OrderBy(r => r.Low).ToList();
            foreach (var r1 in rows)
            {
                foreach (var r2 in rows)
                {
                    if (r1.Id == r2.Id || r2.Low < r1.Low || r2.Low >= r1.High) continue;
                    remove.Add(r1.Score >= r2.Score ? r2.Id : r1.Id);
                }
            }
        }
        if (remove.Count == 0) return records;
        var kept = new OrderedDictionary<string, List<BuscoMatch>>(StringComparer.Ordinal);
        foreach (var (id, list) in records)
            if (!remove.Contains(id)) kept[id] = list;
        return kept;
    }

    // Python int() of an ASCII token: optional sign and digits.
    private static bool TryPythonInt(string t, out long value)
        => long.TryParse(t, NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out value) && t.Length > 0 && !t.Contains(' ');

    private static string GetGeneId(string target, bool proteinsMode)
    {
        if (proteinsMode) return target;
        var parts = target.Split('|');
        if (parts.Length < 2)
            throw new ArgumentException($"Target name '{target}' has no '|': genome mode reads the gene id from 'x|contig:start-end|strand' (set proteinsMode for protein targets).", nameof(target));
        return parts.Length > 2 ? string.Join("|", parts[1..^1]) : parts[^2];
    }

    private static bool CheckOverlap(List<string> matchedGenes, string gene2)
    {
        var (contig2, s2, e2) = SplitGeneId(gene2);
        foreach (var gene1 in matchedGenes)
        {
            var (contig1, s1, e1) = SplitGeneId(gene1);
            if (contig1 != contig2) continue;
            long a1 = s1, b1 = e1, a2 = s2, b2 = e2;
            if (b2 - a2 > b1 - a1) (a1, b1, a2, b2) = (a2, b2, a1, b1);
            if ((a1 <= a2 && a2 <= b1) || (a1 <= b2 && b2 <= b1)) return true;
        }
        return false;
    }

    private static (string Contig, long Start, long End) SplitGeneId(string gene)
    {
        int c = gene.LastIndexOf(':');
        string coords = gene[(c + 1)..];
        int d = coords.IndexOf('-');
        if (c < 0 || d < 0 || !long.TryParse(coords[..d], NumberStyles.Integer, CultureInfo.InvariantCulture, out long start)
            || !long.TryParse(coords[(d + 1)..], NumberStyles.Integer, CultureInfo.InvariantCulture, out long end))
            throw new ArgumentException($"Gene id '{gene}' of a genome-mode target name is not 'contig:start-end'.", nameof(gene));
        return (gene[..c], start, end);
    }

    // sum_hmm_len: regions sorted by start; a region starting inside a used one extends it (first match only).
    /// <summary>BUSCO <c>sum_hmm_len</c>: total length of the union of HMM coordinate ranges (first-containing-region merge).</summary>
    public static int SumHmmLen(IReadOnlyList<(int From, int To)> coords)
    {
        var used = new List<int[]>();
        foreach (var r in coords.OrderBy(c => c.From))
        {
            bool merged = false;
            foreach (var u in used)
            {
                if (u[0] <= r.From && r.From <= u[1])
                {
                    if (r.To > u[1]) u[1] = r.To;
                    merged = true;
                    break;
                }
            }
            if (!merged) used.Add([r.From, r.To]);
        }
        return used.Sum(u => u[1] - u[0] + 1);
    }

    private sealed record SortedMatches(
        OrderedDictionary<string, List<BuscoMatch>> Complete, OrderedDictionary<string, List<BuscoMatch>> VeryLarge,
        OrderedDictionary<string, List<BuscoMatch>> Fragment,
        OrderedDictionary<string, List<string>> MatchedComplete, OrderedDictionary<string, List<string>> MatchedVeryLarge,
        OrderedDictionary<string, List<string>> MatchedFragment);

    // _sort_matches (BUSCO 6.1.0). odb10: zeta = (mean - size) / sigma; -2 <= zeta <= 2 complete, zeta < -2 very large, else fragment.
    // odb12.2 (lengths_cutoff present): size = tlen; lower = min(0.9 med, med - min(25, 2 smad), 0.8 profile length), upper = 1.5 med.
    // legacy odb12 (no lengths_cutoff): complete iff matched HMM length >= 0.8 profile length, else fragment.
    private static SortedMatches SortMatches(
        OrderedDictionary<string, List<BuscoMatch>> records, BuscoProfileCutoff cut, BuscoDatasetVersion version)
    {
        var s = new SortedMatches([], [], [], [], [], []);
        foreach (var (geneId, record) in records)
        {
            foreach (string orig in record.Select(r => r.OrigGeneId).Distinct(StringComparer.Ordinal))
            {
                var sub = record.First(r => r.OrigGeneId == orig);
                double size = sub.MatchedLength;
                OrderedDictionary<string, List<BuscoMatch>> type;
                OrderedDictionary<string, List<string>> mtype;
                bool complete, veryLarge;
                switch (version)
                {
                    case BuscoDatasetVersion.Odb12_2:
                    {
                        size = sub.TargetLength; // hmmer.py: size = subrecord[0]["tlen"] (also the reported length)
                        double margin = Math.Min(25.0, 2 * cut.Sigma);
                        double lower = Math.Min(Math.Min(0.9 * cut.MeanLength, cut.MeanLength - margin), 0.8 * sub.ProfileLength);
                        double upper = 1.5 * cut.MeanLength;
                        complete = lower <= size && size <= upper;
                        veryLarge = size > upper;
                        break;
                    }
                    case BuscoDatasetVersion.Odb12:
                        complete = size >= 0.8 * sub.ProfileLength;
                        veryLarge = false;
                        break;
                    default:
                    {
                        double zeta = (cut.MeanLength - size) / cut.Sigma;
                        complete = zeta >= -2 && zeta <= 2;
                        veryLarge = zeta < -2;
                        break;
                    }
                }

                if (complete) { type = s.Complete; mtype = s.MatchedComplete; }
                else if (veryLarge) { type = s.VeryLarge; mtype = s.MatchedVeryLarge; }
                else { type = s.Fragment; mtype = s.MatchedFragment; }
                if (!type.TryGetValue(geneId, out var l)) type[geneId] = l = [];
                l.Add(new BuscoMatch
                {
                    BitScore = sub.Score, Length = size, OrigGeneId = orig, Score = sub.Score, RefGeneId = sub.RefGeneId, EnvCoords = sub.EnvCoords,
                    MatchedLength = sub.MatchedLength, ProfileLength = sub.ProfileLength, TargetLength = sub.TargetLength,
                });
                if (!mtype.TryGetValue(geneId, out var ml)) mtype[geneId] = ml = [];
                ml.Add("\0");
            }
        }
        return s;
    }

    // State of BUSCO's hmmer.py after unpack_hmmer_records: is_complete / is_very_large / is_fragment (busco → gene → matches)
    // and matched_genes_* (gene → buscos), with _remove_duplicates and _remove_low_scoring_matches.
    private sealed class BuscoState
    {
        public readonly OrderedDictionary<string, OrderedDictionary<string, List<BuscoMatch>>> Complete = [];
        public readonly OrderedDictionary<string, OrderedDictionary<string, List<BuscoMatch>>> VeryLarge = [];
        public readonly OrderedDictionary<string, OrderedDictionary<string, List<BuscoMatch>>> Fragment = [];
        public readonly OrderedDictionary<string, List<string>> MatchedComplete = [];
        public readonly OrderedDictionary<string, List<string>> MatchedVeryLarge = [];
        public readonly OrderedDictionary<string, List<string>> MatchedFragment = [];
        private readonly HashSet<string> _used = new(StringComparer.Ordinal);

        public void Add(string busco, SortedMatches s)
        {
            if (s.Complete.Count > 0) Complete[busco] = s.Complete;
            if (s.VeryLarge.Count > 0) VeryLarge[busco] = s.VeryLarge;
            if (s.Fragment.Count > 0) Fragment[busco] = s.Fragment;
            Merge(MatchedComplete, s.MatchedComplete, busco);
            Merge(MatchedVeryLarge, s.MatchedVeryLarge, busco);
            Merge(MatchedFragment, s.MatchedFragment, busco);
        }

        private static void Merge(OrderedDictionary<string, List<string>> big, OrderedDictionary<string, List<string>> small, string busco)
        {
            foreach (var (gene, marks) in small)
            {
                if (!big.TryGetValue(gene, out var l)) big[gene] = l = [];
                l.AddRange(marks.Select(_ => busco));
            }
        }

        public void RemoveDuplicates()
        {
            UpdateUsed(Complete);
            RemoveLowerRanked(VeryLarge, MatchedVeryLarge, Complete.Keys.ToHashSet(StringComparer.Ordinal));
            UpdateUsed(VeryLarge);
            RemoveLowerRanked(Fragment, MatchedFragment, Complete.Keys.Concat(VeryLarge.Keys).ToHashSet(StringComparer.Ordinal));
            RemoveRemaining(Complete, MatchedComplete);
            RemoveRemaining(VeryLarge, MatchedVeryLarge);
            RemoveRemaining(Fragment, MatchedFragment);
        }

        private void UpdateUsed(OrderedDictionary<string, OrderedDictionary<string, List<BuscoMatch>>> d)
        {
            foreach (var genes in d.Values) foreach (var g in genes.Keys) _used.Add(g);
        }

        private void RemoveLowerRanked(
            OrderedDictionary<string, OrderedDictionary<string, List<BuscoMatch>>> d,
            OrderedDictionary<string, List<string>> matched, HashSet<string> higher)
        {
            foreach (string busco in d.Keys.ToList())
            {
                var matches = d[busco];
                if (higher.Contains(busco))
                {
                    d.Remove(busco);
                    foreach (var g in matches.Keys) DropBusco(matched, g, busco, all: true);
                    continue;
                }
                foreach (var g in matches.Keys.ToList())
                {
                    if (!_used.Contains(g)) continue;
                    d[busco].Remove(g);
                    DropBusco(matched, g, busco, all: true);
                    if (d.TryGetValue(busco, out var left) && left.Count == 0) d.Remove(busco);
                }
            }
        }

        // matched_genes[gene] = [x for x in ... if x != busco]; delete the gene when no busco is left.
        private static void DropBusco(OrderedDictionary<string, List<string>> matched, string gene, string busco, bool all)
        {
            if (!matched.TryGetValue(gene, out var l)) return;
            if (all) l.RemoveAll(x => x == busco); else l.Remove(busco);
            if (l.Count == 0) matched.Remove(gene);
        }

        private static void RemoveRemaining(
            OrderedDictionary<string, OrderedDictionary<string, List<BuscoMatch>>> d, OrderedDictionary<string, List<string>> matched)
        {
            var toRemove = new List<(string Gene, string Busco)>();
            foreach (var (gene, buscos0) in matched)
            {
                if (buscos0.Count <= 1) continue;
                var scores = new List<double>();
                var seen = new List<string>();
                foreach (string b in buscos0)
                {
                    if (seen.Contains(b)) continue;
                    foreach (var m in d[b][gene]) scores.Add(m.BitScore);
                    seen.Add(b);
                }
                if (buscos0.Distinct(StringComparer.Ordinal).Count() == 1) continue;
                int best = 0;
                for (int i = 1; i < scores.Count; i++) if (scores[i] > scores[best]) best = i;
                // BUSCO indexes busco_matches (one entry per busco) with the index into the per-match score list.
                string keep = seen[Math.Min(best, seen.Count - 1)];
                foreach (string dupe in buscos0.Where(x => x != keep).Distinct(StringComparer.Ordinal).ToList())
                {
                    d[dupe].Remove(gene);
                    if (d[dupe].Count == 0) d.Remove(dupe);
                    toRemove.Add((gene, dupe));
                }
            }
            foreach (var (gene, busco) in toRemove) DropBusco(matched, gene, busco, all: false);
        }

        public static void RemoveLowScoring(
            OrderedDictionary<string, OrderedDictionary<string, List<BuscoMatch>>> d, OrderedDictionary<string, List<string>> matched)
        {
            var empty = new List<(string Busco, string Gene)>();
            foreach (var (busco, genes) in d)
            {
                if (genes.Count <= 1) continue;
                double max = genes.Values.SelectMany(l => l).Max(m => m.BitScore);
                foreach (var (gene, ms) in genes)
                {
                    ms.RemoveAll(m => m.BitScore < 0.85 * max);
                    if (ms.Count == 0) empty.Add((busco, gene));
                }
            }
            foreach (var (busco, gene) in empty)
            {
                d[busco].Remove(gene);
                DropBusco(matched, gene, busco, all: false);
            }
        }
    }
}
