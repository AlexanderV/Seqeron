namespace Seqeron.Genomics.Metagenomics;

/// <summary>
/// The resistance profile of ResFinder 4.7.3 (<c>ResProfile</c> of <c>phenotype2genotype/res_profile.py</c>), shared
/// by the acquired genes and the point mutations.
/// </summary>
public static partial class MetagenomicsAnalyzer
{
    private const string ResFinderDb = "ResFinder", DisinFinderDb = "DisinFinder", PointFinderDb = "PointFinder";

    /// <summary>A gene or variation found in the sample (<c>ResGene</c> / <c>ResMutation</c>).</summary>
    internal sealed record ResFinderFeature
    {
        /// <summary>Key of the phenotype tables (<c>unique_id</c>).</summary>
        public required string Id { get; init; }

        /// <summary>Id the result file is searched for: the gene's header, or the variation's <c>ref_id</c>.</summary>
        public required string RefId { get; init; }

        public bool IsMutation { get; init; }

        /// <summary>Contig of a gene (null for read input), or the region keys of a variation.</summary>
        public string? SeqRegion { get; init; }

        /// <summary>Gene name of the hit (genes only).</summary>
        public string? HitName { get; init; }

        /// <summary><c>DBHit.match_category</c> (genes only).</summary>
        public int MatchCategory { get; init; }

        public string? RefAa { get; init; }

        public int Position { get; init; }

        public string? VarAa { get; init; }

        /// <summary><c>ref_id</c> of a variation in the result file.</summary>
        public string Variant { get; init; } = string.Empty;
    }

    /// <summary>The features behind one entry of an antibiotic: a feature, or a feature with its required
    /// mutations (<c>FeatureGroup</c>).</summary>
    internal sealed record ResFinderEntry(string Id, IReadOnlyList<ResFinderFeature> Features, bool IsGroup);

    /// <summary>Evidence of one antibiotic.</summary>
    internal sealed class ResFinderEvidence
    {
        /// <summary>Entry id (<c>unique_id</c>) → the entries added under it, in insertion order.</summary>
        public OrderedDictionary<string, List<ResFinderEntry>> Entries { get; } = new(StringComparer.Ordinal);

        public List<string> Pmids { get; } = new();
    }

    internal sealed class ResFinderProfile
    {
        /// <summary>Antibiotic → evidence.</summary>
        public Dictionary<string, ResFinderEvidence> Resistance { get; } = new(StringComparer.Ordinal);

        /// <summary>Features without a row in the phenotype tables.</summary>
        public List<ResFinderFeature> Missing { get; } = new();

        /// <summary>Features whose row names no antibiotic.</summary>
        public List<ResFinderFeature> Unknown { get; } = new();

        /// <param name="features">The isolate's features in insertion order.</param>
        /// <param name="rows">Phenotype rows of an id (null when the id is unknown).</param>
        /// <param name="matchAllRequired">Required mutations may follow the dependent one (corrected behaviour).</param>
        public static ResFinderProfile Build(
            IReadOnlyList<ResFinderFeature> features, Func<string, IReadOnlyList<ResFinderPhenotypeRow>?> rows,
            bool matchAllRequired)
        {
            var profile = new ResFinderProfile();
            var seen = new List<ResFinderFeature>();
            if (matchAllRequired)
                seen.AddRange(features.Where(f => rows(f.Id) is not null));

            foreach (var feature in features)
            {
                var found = rows(feature.Id);
                if (found is null)
                {
                    profile.Missing.Add(feature);
                    continue;
                }

                if (!matchAllRequired)
                    seen.Add(feature);

                // Rows of another database than the feature's are skipped.
                string database = rows(feature.Id)![0].Database;
                foreach (var row in found)
                {
                    if (row.Database != database)
                        continue;
                    if (row.Antibiotics.Count == 0)
                        profile.Unknown.Add(feature);
                    else
                        profile.Add(feature, row, seen);
                }
            }

            return profile;
        }

        // ResProfile.add_phenotype.
        private void Add(ResFinderFeature feature, ResFinderPhenotypeRow row, List<ResFinderFeature> seen)
        {
            var entry = new ResFinderEntry(feature.Id, [feature], false);
            if (row.Required is not null)
            {
                var group = RequiredGroup(feature, row.Required, seen);
                if (group is null)
                    return;
                entry = group;
            }

            foreach (var antibiotic in row.Antibiotics)
            {
                if (!Resistance.TryGetValue(antibiotic, out var evidence))
                    Resistance[antibiotic] = evidence = new();
                if (!evidence.Entries.TryGetValue(entry.Id, out var list))
                    evidence.Entries[entry.Id] = list = new();
                list.Add(entry);
                foreach (var pmid in row.Pmids)
                {
                    if (!evidence.Pmids.Contains(pmid))
                        evidence.Pmids.Add(pmid);
                }
            }
        }

        // The first group of required mutations that is complete.
        private static ResFinderEntry? RequiredGroup(
            ResFinderFeature feature, IReadOnlyList<IReadOnlyList<PointFinderRequiredMutation>> groups,
            List<ResFinderFeature> seen)
        {
            foreach (var group in groups)
            {
                var members = new List<ResFinderFeature> { feature };
                var id = new System.Text.StringBuilder(feature.Id);
                bool complete = true;
                foreach (var required in group)
                {
                    var match = seen.FirstOrDefault(f => f.IsMutation && f.SeqRegion == required.Region
                        && f.RefAa == required.RefAa && f.Position == required.Position
                        && f.VarAa is not null && required.Alternatives.Contains(f.VarAa));
                    if (match is null)
                    {
                        complete = false;
                        break;
                    }

                    id.Append('_').Append(match.Id);
                    if (members.All(m => m.Id != match.Id))
                        members.Add(match);
                }

                if (complete)
                    return new ResFinderEntry(id.ToString(), members, true);
            }

            return null;
        }
    }
}
