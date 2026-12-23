namespace Seqeron.Genomics.IO;

public static partial class GffParser
{
    #region GTF identifiers from the GFF3 ID/Parent hierarchy

    /// <summary>The GTF identifiers of one output line.</summary>
    private readonly record struct GtfIds(string GeneId, string TranscriptId, string? GeneName);

    // Features that belong to a transcript and are never transcripts themselves.
    private static bool IsGtfPart(string type) =>
        IsPart(type) ||
        type.Equals("start_codon", StringComparison.OrdinalIgnoreCase) ||
        type.Equals("stop_codon", StringComparison.OrdinalIgnoreCase) ||
        type.Equals("Selenocysteine", StringComparison.OrdinalIgnoreCase) ||
        type.Equals("intron", StringComparison.OrdinalIgnoreCase);

    /// <summary>
    /// <c>gene_id</c> / <c>transcript_id</c> / <c>gene_name</c> of GFF3 records, following <c>gffread -T</c>:
    /// <c>transcript_id</c> is the transcript's <c>ID</c>; <c>gene_id</c> is the transcript's explicit
    /// <c>geneID</c> / <c>gene_id</c> attribute, else its gene (<c>ID</c> of the gene-level ancestor, else the
    /// <c>Parent</c> value, else its own <c>ID</c>); exons, CDS and other parts take both from their
    /// transcript; direct parts of a gene use the gene's <c>ID</c> as <c>transcript_id</c> and, for a gene
    /// without transcripts, its explicit <c>gene_id</c> when it has one.
    /// <c>gene_name</c> is <c>gene_name</c> / <c>geneName</c> / <c>gene_sym</c> / <c>gene</c>, inherited from the
    /// parent. A record outside any hierarchy keeps its own attributes.
    /// </summary>
    private sealed class GtfHierarchy
    {
        private static readonly string[] GeneNameTags = { "gene_name", "geneName", "gene_sym", "gene" };

        private readonly Dictionary<string, GffRecord> _byId = new(StringComparer.Ordinal);
        private readonly HashSet<string> _parentsOfFeatures = new(StringComparer.Ordinal);
        private readonly HashSet<string> _parentsOfTranscripts = new(StringComparer.Ordinal);

        public GtfHierarchy(IReadOnlyList<GffRecord> records)
        {
            foreach (var record in records)
            {
                if (Value(record, "ID") is { } id)
                    _byId.TryAdd(id, record);
                if (!GeneTypes.Contains(record.Type))
                    _parentsOfFeatures.UnionWith(ParentsOf(record));
            }

            foreach (var record in records)
            {
                if (!IsGtfPart(record.Type) && Value(record, "ID") is { } id &&
                    (TranscriptTypes.Contains(record.Type) || _parentsOfFeatures.Contains(id)))
                    _parentsOfTranscripts.UnionWith(ParentsOf(record));
            }
        }

        public IReadOnlyList<GtfIds> Resolve(GffRecord record) =>
            Resolve(record, new HashSet<string>(StringComparer.Ordinal)).Distinct().ToList();

        private static string? Value(GffRecord record, string tag) =>
            record.Attributes is not null && record.Attributes.TryGetValue(tag, out var value) && value.Length > 0
                ? value
                : null;

        private static string? OwnGeneName(GffRecord record) =>
            GeneNameTags.Select(tag => Value(record, tag)).FirstOrDefault(v => v is not null);

        private IEnumerable<GtfIds> Resolve(GffRecord record, HashSet<string> path)
        {
            string? id = Value(record, "ID");
            var parents = ParentsOf(record).Where(p => p.Length > 0 && p != id).ToList();
            string? explicitGene = Value(record, "geneID") ?? Value(record, "gene_id");
            string? explicitTranscript = Value(record, "transcript_id");

            if (GeneTypes.Contains(record.Type) && id is not null)
            {
                // A gene without transcripts is itself the transcript of its parts (gffread): its explicit
                // gene identifier then applies; a gene with transcripts is named by its ID.
                string geneId = _parentsOfTranscripts.Contains(id) ? id : explicitGene ?? id;
                return new[] { new GtfIds(geneId, "", OwnGeneName(record)) };
            }

            bool hasFeatures = id is not null && _parentsOfFeatures.Contains(id);
            if (parents.Count == 0)
            {
                if (id is not null && hasFeatures)
                    return new[] { new GtfIds(explicitGene ?? id, id, OwnGeneName(record)) };
                if (id is not null && (TranscriptTypes.Contains(record.Type) || IsGtfPart(record.Type)))
                    return new[] { new GtfIds(explicitGene ?? id, explicitTranscript ?? id, OwnGeneName(record)) };
                return new[] { new GtfIds(explicitGene ?? "", explicitTranscript ?? "", null) };
            }

            bool isTranscript = !IsGtfPart(record.Type) && id is not null &&
                (TranscriptTypes.Contains(record.Type) || hasFeatures ||
                 parents.Any(p => _byId.TryGetValue(p, out var parent) && GeneTypes.Contains(parent.Type)));
            if (isTranscript)
            {
                return parents.Select(p => new GtfIds(
                    explicitGene ?? GeneOf(p), id!, OwnGeneName(record) ?? InheritedGeneName(p)));
            }

            var result = new List<GtfIds>();
            foreach (var p in parents)
            {
                if (!_byId.TryGetValue(p, out var parent))
                {
                    result.Add(new GtfIds(p, p, OwnGeneName(record)));
                    continue;
                }

                if (!path.Add(p))
                    continue; // Parent cycle
                foreach (var ids in Resolve(parent, path))
                {
                    result.Add(new GtfIds(
                        ids.GeneId.Length > 0 ? ids.GeneId : p,
                        ids.TranscriptId.Length > 0 ? ids.TranscriptId : p, // a gene parent
                        ids.GeneName ?? OwnGeneName(record)));
                }

                path.Remove(p);
            }

            // Every parent closed a cycle: fall back to the first parent.
            return result.Count > 0 ? result : new List<GtfIds> { new(parents[0], parents[0], OwnGeneName(record)) };
        }

        // The ID of the first gene-level feature on the Parent chain, else the direct parent.
        private string GeneOf(string parentId)
        {
            var seen = new HashSet<string>(StringComparer.Ordinal);
            string? current = parentId;
            while (current is not null && seen.Add(current) && _byId.TryGetValue(current, out var record))
            {
                if (GeneTypes.Contains(record.Type))
                    return current;
                current = ParentsOf(record).FirstOrDefault(p => p.Length > 0);
            }

            return parentId;
        }

        private string? InheritedGeneName(string parentId)
        {
            var seen = new HashSet<string>(StringComparer.Ordinal);
            string? current = parentId;
            while (current is not null && seen.Add(current) && _byId.TryGetValue(current, out var record))
            {
                if (OwnGeneName(record) is { } name)
                    return name;
                current = ParentsOf(record).FirstOrDefault(p => p.Length > 0);
            }

            return null;
        }
    }

    /// <summary>
    /// GTF2.2 column 9: <c>gene_id</c> and <c>transcript_id</c> first (no empty <c>transcript_id</c> on gene lines), then <c>gene_name</c> when derived, then
    /// the other attributes. A replaced source value is kept as <c>geneID</c> / <c>transcriptID</c>
    /// (as <c>gffread</c> names them).
    /// </summary>
    private static List<KeyValuePair<string, IReadOnlyList<string>>> GtfAttributePairs(
        string type, List<KeyValuePair<string, IReadOnlyList<string>>> pairs, GtfIds ids)
    {
        bool Has(string tag) => pairs.Any(p => p.Key.Equals(tag, StringComparison.OrdinalIgnoreCase));

        var result = new List<KeyValuePair<string, IReadOnlyList<string>>>
        {
            new("gene_id", new[] { ids.GeneId })
        };
        // A gene line carries no transcript_id (Ensembl / GENCODE GTF); gffread rejects a file whose gene
        // line has transcript_id "". Every other line has both mandatory attributes.
        if (ids.TranscriptId.Length > 0 || !GeneTypes.Contains(type))
            result.Add(new("transcript_id", new[] { ids.TranscriptId }));
        if (ids.GeneName is not null && !Has("gene_name"))
            result.Add(new("gene_name", new[] { ids.GeneName }));

        foreach (var (tag, values) in pairs)
        {
            bool gene = tag.Equals("gene_id", StringComparison.OrdinalIgnoreCase);
            if (!gene && !tag.Equals("transcript_id", StringComparison.OrdinalIgnoreCase))
            {
                result.Add(new(tag, values));
                continue;
            }

            string alias = gene ? "geneID" : "transcriptID";
            string written = gene ? ids.GeneId : ids.TranscriptId;
            if (!Has(alias) && string.Join(',', values) is { Length: > 0 } original && original != written)
                result.Add(new(alias, values));
        }

        return result;
    }

    #endregion
}
