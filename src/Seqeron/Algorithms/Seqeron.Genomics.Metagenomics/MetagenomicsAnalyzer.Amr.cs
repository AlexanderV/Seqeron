using System.Globalization;

namespace Seqeron.Genomics.Metagenomics;

// NCBI AMRFinderPlus hit classification (amr_report.cpp of AMRFinderPlus 4.2.22): database tables, public types.
public static partial class MetagenomicsAnalyzer
{
    /// <summary>
    /// A node of the AMRFinderPlus family hierarchy (<c>fam.tsv</c>): HMM with trusted cutoffs and BLAST rule.
    /// Identities are fractions; a node whose BLAST rule columns are zero carries the default rule.
    /// </summary>
    public sealed class AmrFamily
    {
        /// <summary><c>node_id</c>.</summary>
        public required string Id { get; init; }
        /// <summary>Parent node; null for the root.</summary>
        public AmrFamily? Parent { get; internal set; }
        /// <summary>Gene symbol; empty when the table has '-'.</summary>
        public required string GeneSymbol { get; init; }
        /// <summary>HMM accession; empty when the node has no HMM.</summary>
        public required string HmmAccession { get; init; }
        /// <summary>HMM trusted cutoff for the whole sequence score (<c>hmm_tc1</c>).</summary>
        public double SequenceCutoff { get; init; }
        /// <summary>HMM trusted cutoff for the best domain score (<c>hmm_tc2</c>).</summary>
        public double DomainCutoff { get; init; }
        /// <summary>Curated identity of a complete hit (fraction); null when the node has no curated rule.</summary>
        public double? CompleteIdentity { get; init; }
        /// <summary>Curated identity of a partial hit (fraction); null when the node has no curated rule.</summary>
        public double? PartialIdentity { get; init; }
        /// <summary>0: not reported; 1: "plus"; 2: "core".</summary>
        public int Reportable { get; init; }
        /// <summary>Element type (AMR, STRESS, VIRULENCE).</summary>
        public required string Type { get; init; }
        /// <summary>Element subtype.</summary>
        public required string Subtype { get; init; }
        /// <summary>Class.</summary>
        public required string Class { get; init; }
        /// <summary>Subclass.</summary>
        public required string Subclass { get; init; }
        /// <summary>Family name.</summary>
        public required string Name { get; init; }

        internal bool DescendantOf(AmrFamily? ancestor)
        {
            if (ancestor is null)
                return true;
            for (var f = this; f is not null; f = f.Parent)
            {
                if (ReferenceEquals(f, ancestor))
                    return true;
            }

            return false;
        }

        internal AmrFamily? NearestHmmFamily()
        {
            var f = this;
            while (f is not null && f.HmmAccession.Length == 0)
                f = f.Parent;
            return f;
        }
    }

    /// <summary>
    /// A reference protein of <c>AMRProt.fa</c>. Header: <c>accession|part|parts|node_id|gene|resistance|reportable|subclass|class|product</c>;
    /// sequences end with the stop codon '*'.
    /// </summary>
    public sealed class AmrReferenceProtein
    {
        /// <summary>FASTA identifier (the whole header up to the first blank).</summary>
        public required string Id { get; init; }
        /// <summary>Protein accession.</summary>
        public required string Accession { get; init; }
        /// <summary>Fusion part (1-based).</summary>
        public int Part { get; init; }
        /// <summary>Number of fusion parts.</summary>
        public int Parts { get; init; }
        /// <summary>Family node (the allele for allele proteins).</summary>
        public required string FamilyId { get; init; }
        /// <summary>Gene (the family class column).</summary>
        public required string Gene { get; init; }
        /// <summary>"mutation" / "susceptible" for point-mutation and susceptibility references, else empty.</summary>
        public required string Resistance { get; init; }
        /// <summary>Reportability of an exact allele match.</summary>
        public int Reportable { get; init; }
        /// <summary>Class of an exact allele match.</summary>
        public required string Class { get; init; }
        /// <summary>Subclass of an exact allele match.</summary>
        public required string Subclass { get; init; }
        /// <summary>Product name.</summary>
        public required string ProductName { get; init; }
        /// <summary>Amino acids, ending with '*'.</summary>
        public required string Sequence { get; init; }
        /// <summary>For a declarative point mutation (<c>accession:position:symbol</c>): the standard mutation symbol, else empty.</summary>
        public string DeclarativeMutation { get; init; } = string.Empty;
        /// <summary>For a declarative point mutation: the 1-based position of the mutation.</summary>
        public int DeclarativePosition { get; init; }
    }

    /// <summary>
    /// A caller-supplied AMRFinderPlus database: family hierarchy (<c>fam.tsv</c>), reference proteins (<c>AMRProt.fa</c>)
    /// the HMM library (<c>AMR.LIB</c>) and, for <c>--organism</c>, the organism tables (<see cref="AmrOrganismData"/>).
    /// </summary>
    public sealed partial class AmrFinderDatabase
    {
        private readonly Dictionary<string, AmrFamily> _families;
        private readonly Dictionary<string, AmrFamily> _hmmFamilies;
        private readonly Dictionary<string, AmrReferenceProtein> _references;

        private AmrFinderDatabase(Dictionary<string, AmrFamily> families, Dictionary<string, AmrFamily> hmmFamilies,
            List<AmrReferenceProtein> references, Dictionary<string, AmrReferenceProtein> byId, IReadOnlyList<Plan7ProfileHmm> hmms,
            AmrOrganismData? organisms)
        {
            Organisms = organisms;
            _families = families;
            _hmmFamilies = hmmFamilies;
            _references = byId;
            References = references;
            Hmms = hmms;
        }

        /// <summary>Hierarchy nodes by id.</summary>
        public IReadOnlyDictionary<string, AmrFamily> Families => _families;

        /// <summary>Reference proteins in file order.</summary>
        public IReadOnlyList<AmrReferenceProtein> References { get; }

        /// <summary>HMM profiles (empty when no library was supplied).</summary>
        public IReadOnlyList<Plan7ProfileHmm> Hmms { get; }

        /// <summary>The organism tables, or null when the database was read without them.</summary>
        public AmrOrganismData? Organisms { get; }

        /// <summary>Parses the database files given as text.</summary>
        /// <param name="familyTable">Content of <c>fam.tsv</c>.</param>
        /// <param name="referenceProteinFasta">Content of <c>AMRProt.fa</c>.</param>
        /// <param name="hmmLibrary">Content of <c>AMR.LIB</c>, or null to search without HMMs.</param>
        /// <exception cref="ArgumentNullException">If a required text is null.</exception>
        /// <exception cref="FormatException">If a table or header is malformed.</exception>
        public static AmrFinderDatabase Parse(string familyTable, string referenceProteinFasta, string? hmmLibrary = null)
            => Parse(familyTable, referenceProteinFasta, hmmLibrary, null);

        /// <summary>Parses the database files given as text, with the organism tables of <c>--organism</c>.</summary>
        /// <param name="familyTable">Content of <c>fam.tsv</c>.</param>
        /// <param name="referenceProteinFasta">Content of <c>AMRProt.fa</c>.</param>
        /// <param name="hmmLibrary">Content of <c>AMR.LIB</c>, or null to search without HMMs.</param>
        /// <param name="organisms">The organism tables, or null.</param>
        /// <exception cref="ArgumentNullException">If a required text is null.</exception>
        /// <exception cref="FormatException">If a table or header is malformed.</exception>
        public static AmrFinderDatabase Parse(string familyTable, string referenceProteinFasta, string? hmmLibrary, AmrOrganismData? organisms)
        {
            ArgumentNullException.ThrowIfNull(familyTable);
            ArgumentNullException.ThrowIfNull(referenceProteinFasta);

            var families = new Dictionary<string, AmrFamily>(StringComparer.Ordinal);
            var hmmFamilies = new Dictionary<string, AmrFamily>(StringComparer.Ordinal);
            var parents = new List<(AmrFamily Child, string Parent)>();
            foreach (var raw in familyTable.Split('\n'))
            {
                string line = raw.Trim();
                if (line.Length == 0 || line[0] == '#')
                    continue;
                string[] f = line.Split('\t');
                if (f.Length < 13)
                    throw new FormatException($"fam.tsv: at least 13 columns expected in '{line}'.");
                string Field(int i) => i < f.Length ? f[i] : string.Empty;

                double complete = ParsePercent(f[6], line), partial = ParsePercent(f[9], line);
                if (complete > 0 != partial > 0)
                    throw new FormatException($"fam.tsv: both or neither BLAST rule must be given in '{line}'.");
                var family = new AmrFamily
                {
                    Id = f[0],
                    GeneSymbol = f[2] == "-" ? string.Empty : f[2],
                    HmmAccession = f[3] == "-" ? string.Empty : f[3],
                    SequenceCutoff = ParseNumber(f[4], line),
                    DomainCutoff = ParseNumber(f[5], line),
                    CompleteIdentity = complete > 0 ? complete : null,
                    PartialIdentity = partial > 0 ? partial : null,
                    Reportable = (int)ParseNumber(f[12], line),
                    Type = Field(13),
                    Subtype = Field(14),
                    Class = Field(15),
                    Subclass = Field(16),
                    Name = Field(17) == "NULL" ? string.Empty : Field(17),
                };
                if (!families.TryAdd(family.Id, family))
                    throw new FormatException($"fam.tsv: family '{family.Id}' is duplicated.");
                if (family.HmmAccession.Length > 0)
                    hmmFamilies[family.HmmAccession] = family;
                parents.Add((family, f[1]));
            }

            foreach (var (child, parent) in parents)
            {
                if (parent.Length == 0)
                    continue;
                child.Parent = families.TryGetValue(parent, out var node)
                    ? node
                    : throw new FormatException($"fam.tsv: parent '{parent}' of '{child.Id}' is missing.");
            }

            foreach (var family in families.Values)
            {
                int depth = 0;
                for (var node = family.Parent; node is not null; node = node.Parent)
                {
                    if (++depth > families.Count)
                        throw new FormatException($"fam.tsv: the parents of '{family.Id}' form a cycle.");
                }
            }

            var references = new List<AmrReferenceProtein>();
            var byId = new Dictionary<string, AmrReferenceProtein>(StringComparer.Ordinal);
            foreach (var (id, sequence) in ReadAmrFasta(referenceProteinFasta))
            {
                var reference = ParseReference(id, SequenceCase.ToUpperAscii(sequence));
                if (!byId.TryAdd(id, reference))
                    throw new FormatException($"AMRProt: identifier '{id}' is duplicated.");
                references.Add(reference);
            }

            IReadOnlyList<Plan7ProfileHmm> hmms = hmmLibrary is null
                ? []
                : [.. Plan7ProfileHmm.ParseAll(new StringReader(hmmLibrary))];
            return new AmrFinderDatabase(families, hmmFamilies, references, byId, hmms, organisms);
        }

        internal AmrReferenceProtein Reference(string id)
            => _references.TryGetValue(id, out var r) ? r : ParseReference(id, string.Empty);

        internal AmrFamily HmmFamily(string accession)
            => _hmmFamilies.TryGetValue(accession, out var f) ? f
                : throw new ArgumentException($"No family for HMM '{accession}' in fam.tsv.");

        private static double ParseNumber(string text, string line)
            => double.TryParse(text, NumberStyles.Float, CultureInfo.InvariantCulture, out var value)
                ? value
                : throw new FormatException($"fam.tsv: '{text}' is not a number in '{line}'.");

        private static double ParsePercent(string text, string line)
        {
            double value = ParseNumber(text, line);
            return value is >= 0 and <= 100
                ? value / 100.0
                : throw new FormatException($"fam.tsv: percentage out of range in '{line}'.");
        }

        private static AmrReferenceProtein ParseReference(string id, string sequence)
        {
            string[] f = id.Split('|');
            if (f.Length < 10)
                throw new FormatException($"AMRProt: the identifier '{id}' does not have 10 '|'-separated fields.");
            int n = f.Length;
            string accession = string.Join('|', f, 0, n - 9);
            if (!int.TryParse(f[n - 9], NumberStyles.Integer, CultureInfo.InvariantCulture, out int part)
                || !int.TryParse(f[n - 8], NumberStyles.Integer, CultureInfo.InvariantCulture, out int parts)
                || !int.TryParse(f[n - 4], NumberStyles.Integer, CultureInfo.InvariantCulture, out int reportable))
                throw new FormatException($"AMRProt: bad part / reportable fields in '{id}'.");
            // A declarative mutation is "accession:position:change"; such references are point-mutation entries.
            string declarative = string.Empty;
            int declarativePosition = 0;
            string bare = accession;
            int last = accession.LastIndexOf(':');
            if (last >= 0)
            {
                // amr_report.cpp: rfindSplit(':') gives the symbol, then the position
                int previous = accession.LastIndexOf(':', last - 1 < 0 ? 0 : last - 1);
                if (previous < 0 || !int.TryParse(accession.AsSpan(previous + 1, last - previous - 1), NumberStyles.Integer,
                    CultureInfo.InvariantCulture, out declarativePosition))
                    throw new FormatException($"AMRProt: bad declarative mutation in '{id}'.");
                declarative = accession[(last + 1)..];
                bare = accession[..previous];
            }

            return new AmrReferenceProtein
            {
                Id = id,
                Accession = bare,
                DeclarativeMutation = declarative,
                DeclarativePosition = declarativePosition,
                Part = part,
                Parts = parts,
                FamilyId = f[n - 7],
                Gene = f[n - 6],
                Resistance = f[n - 5],
                Reportable = reportable,
                Subclass = f[n - 3].Replace('_', ' '),
                Class = f[n - 2].Replace('_', ' '),
                ProductName = f[n - 1].Replace('_', ' '),
                Sequence = sequence,
            };
        }
    }

    private static IEnumerable<(string Id, string Sequence)> ReadAmrFasta(string text)
    {
        string? id = null;
        var sequence = new System.Text.StringBuilder();
        foreach (var raw in text.Split('\n'))
        {
            string line = raw.Trim();
            if (line.Length == 0)
                continue;
            if (line[0] == '>')
            {
                if (id is not null)
                    yield return (id, sequence.ToString());
                id = line[1..].Split([' ', '\t'], 2)[0];
                sequence.Clear();
            }
            else
            {
                sequence.Append(line);
            }
        }

        if (id is not null)
            yield return (id, sequence.ToString());
    }

    /// <summary>Options of the AMRFinderPlus classification; the defaults are those of <c>amrfinder</c> without <c>-O</c>.</summary>
    public sealed record AmrFinderOptions
    {
        /// <summary><c>--plus</c>: also report the "plus" elements (default: core only).</summary>
        public bool Plus { get; init; }

        /// <summary><c>--ident_min</c>: minimum identity (0..1) replacing every curated cutoff; null = curated, else 0.9.</summary>
        public double? MinIdentity { get; init; }

        /// <summary><c>--coverage_min</c>: minimum reference coverage of a partial hit (default 0.5, at most 0.9).</summary>
        public double MinPartialCoverage { get; init; } = 0.5;

        /// <summary><c>--report_all_equal</c>: report all equally good BLAST and HMM matches.</summary>
        public bool ReportAllEqual { get; init; }

        /// <summary><c>--translation_table</c> of the translated search (default 11).</summary>
        public int TranslationTable { get; init; } = 11;

        /// <summary>
        /// <c>--organism</c>: the taxonomy group (spaces and underscores are equivalent). Adds point mutations, susceptible
        /// proteins, suppression of the common proteins of the group and, with nucleotide input, nucleotide mutations and (for
        /// Escherichia with <see cref="Plus"/>) the StxTyper. Needs a database with <see cref="AmrFinderDatabase.Organisms"/>.
        /// </summary>
        public string? Organism { get; init; }

        /// <summary><c>--gpipe_org</c>: <see cref="Organism"/> is an NCBI GPipe organism name, mapped through <c>taxgroup.tsv</c>.</summary>
        public bool GpipeOrganism { get; init; }

        /// <summary><c>--report_common</c>: also report the proteins common to the taxonomy group (needs an organism and <see cref="Plus"/>).</summary>
        public bool ReportCommon { get; init; }

        /// <summary><c>--mutation_all</c>: also compute the table of all point mutations of the organism (<see cref="AmrFinderReport.AllMutations"/>).</summary>
        public bool MutationAll { get; init; }
    }

    /// <summary>
    /// One BLAST HSP between a reference protein and a target, in the columns <c>amr_report</c> reads: 1-based inclusive
    /// coordinates; for a translated (contig) target <paramref name="TargetStart"/> &gt; <paramref name="TargetEnd"/> is the minus strand.
    /// </summary>
    public sealed record AmrAlignment(string ReferenceId, string TargetId, int ReferenceStart, int ReferenceEnd, int ReferenceLength,
        int TargetStart, int TargetEnd, int TargetLength, string ReferenceAligned, string TargetAligned);

    /// <summary>
    /// One <c>hmmsearch</c> sequence hit with its best domain: the scores as printed in <c>--tblout</c> and the alignment
    /// coordinates of the best domain of <c>--domtblout</c> (1-based; 0 when no domain is reported).
    /// </summary>
    public sealed record AmrHmmHit(string TargetId, string HmmAccession, double SequenceScore, double BestDomainScore,
        int TargetLength, int DomainStart, int DomainEnd);

    /// <summary>The location of an annotated protein on a contig (GFF), 1-based inclusive.</summary>
    public sealed record AmrCodingSequence(string ProteinId, string ContigId, int Start, int End, bool ForwardStrand);

    /// <summary>One row of the AMRFinderPlus report. Null fields are printed as NA.</summary>
    public sealed record AmrFinderHit
    {
        /// <summary>Target protein id (null for contig-only hits).</summary>
        public string? ProteinId { get; init; }
        /// <summary>Contig id (null without nucleotide input).</summary>
        public string? ContigId { get; init; }
        /// <summary>1-based start on the contig.</summary>
        public int? Start { get; init; }
        /// <summary>1-based end on the contig.</summary>
        public int? Stop { get; init; }
        /// <summary>'+' or '-'.</summary>
        public char? Strand { get; init; }
        /// <summary>Element symbol.</summary>
        public required string ElementSymbol { get; init; }
        /// <summary>Element name.</summary>
        public required string ElementName { get; init; }
        /// <summary>"core" or "plus".</summary>
        public required string Scope { get; init; }
        /// <summary>Type.</summary>
        public required string Type { get; init; }
        /// <summary>Subtype.</summary>
        public required string Subtype { get; init; }
        /// <summary>Class.</summary>
        public required string Class { get; init; }
        /// <summary>Subclass.</summary>
        public required string Subclass { get; init; }
        /// <summary>ALLELEP/X, EXACTP/X, BLASTP/X, PARTIALP/X, PARTIAL_CONTIG_ENDP/X, INTERNAL_STOP, FRAMESHIFT or HMM.</summary>
        public required string Method { get; init; }
        /// <summary>Target length (amino acids; for a translated hit, the hit length / 3).</summary>
        public int TargetLength { get; init; }
        /// <summary>Reference protein length (without the stop codon).</summary>
        public int? ReferenceLength { get; init; }
        /// <summary>% coverage of the reference.</summary>
        public double? Coverage { get; init; }
        /// <summary>% identity to the reference.</summary>
        public double? Identity { get; init; }
        /// <summary>Alignment length (columns).</summary>
        public int? AlignmentLength { get; init; }
        /// <summary>Closest reference accession.</summary>
        public string? ReferenceAccession { get; init; }
        /// <summary>Closest reference name.</summary>
        public string? ReferenceName { get; init; }
        /// <summary>HMM accession.</summary>
        public string? HmmAccession { get; init; }
        /// <summary>HMM description.</summary>
        public string? HmmDescription { get; init; }
        /// <summary>Hierarchy node (<c>--print_node</c>: the matched family, "::"-joined for fusions).</summary>
        public required string HierarchyNode { get; init; }
    }

    /// <summary>
    /// The AMRFinderPlus report as tab-separated text, columns and ordering of <c>amrfinder</c> (<c>--print_node</c> column only
    /// when <paramref name="printNode"/>). The contig columns are written when any nucleotide input was used
    /// (<paramref name="withContigs"/>).
    /// </summary>
    public static string ToAmrFinderTsv(IEnumerable<AmrFinderHit> hits, bool withContigs, bool printNode = false)
    {
        ArgumentNullException.ThrowIfNull(hits);
        var text = new System.Text.StringBuilder("Protein id\t");
        if (withContigs)
            text.Append("Contig id\tStart\tStop\tStrand\t");
        text.Append("Element symbol\tElement name\tScope\tType\tSubtype\tClass\tSubclass\tMethod\tTarget length\t"
            + "Reference sequence length\t% Coverage of reference\t% Identity to reference\tAlignment length\t"
            + "Closest reference accession\tClosest reference name\tHMM accession\tHMM description");
        if (printNode)
            text.Append("\tHierarchy node");
        text.Append('\n');
        foreach (var hit in hits)
        {
            var fields = AmrReportFields(hit, withContigs);
            if (printNode)
                fields.Add(hit.HierarchyNode);
            text.AppendJoin('\t', fields).Append('\n');
        }

        return text.ToString();
    }

    private static List<string> AmrReportFields(AmrFinderHit hit, bool withContigs)
    {
        const string na = "NA";
        static string Int(int? v) => v?.ToString(CultureInfo.InvariantCulture) ?? na;
        static string Real(double? v) => v?.ToString("F2", CultureInfo.InvariantCulture) ?? na;
        var fields = new List<string> { hit.ProteinId ?? na };
        if (withContigs)
            fields.AddRange([hit.ContigId ?? na, Int(hit.Start), Int(hit.Stop), hit.Strand?.ToString() ?? na]);
        fields.AddRange([
            hit.ElementSymbol, hit.ElementName, hit.Scope, hit.Type, hit.Subtype, hit.Class, hit.Subclass, hit.Method,
            Int(hit.TargetLength), Int(hit.ReferenceLength), Real(hit.Coverage), Real(hit.Identity), Int(hit.AlignmentLength),
            hit.ReferenceAccession ?? na, hit.ReferenceName ?? na, hit.HmmAccession ?? na, hit.HmmDescription ?? na,
        ]);
        for (int i = 0; i < fields.Count; i++)
        {
            if (fields[i].Length == 0)
                fields[i] = na; // TextTable::null2str
        }

        return fields;
    }
}
