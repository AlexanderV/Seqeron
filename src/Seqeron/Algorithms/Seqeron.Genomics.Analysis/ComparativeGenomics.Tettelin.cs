using System.Globalization;

using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Analysis;

// Gene conservation of Tettelin et al. (2005), PNAS 102:13950, "Shared and Strain-Specific Genes" (COMPGEN-COMPARE-001).
// Verbatim: each strain pair was compared by (i) "a Smith and Waterman protein search on all of the predicted proteins by
// using the ssearch program (version 3.4)"; (ii) "a DNA search of all of the predicted ORFs of a strain against the
// complete DNA sequence of the other strain, by using the fasta program (version 3.4)"; (iii) "a translated protein search
// of all of the predicted proteins of a strain against the complete DNA sequence of the other strain, by using the tfasty
// program (version 3.4)". "A gene was considered conserved if at least one of these three methods produced an alignment
// with a minimum of 50% sequence conservation over 50% of the protein/gene length."
//
// The decision rule is implemented here, exactly, on the alignments the FASTA programs report. All three searches can be
// run here, with FASTA 36.3.8i ported: (i) SearchProteinsSsearch (ssearch36, ComparativeGenomics.Ssearch.cs), (ii)
// SearchDnaFasta (fasta36, ComparativeGenomics.Fasta.cs) and (iii) SearchTranslatedDnaTfasty (tfasty36,
// ComparativeGenomics.Tfasty.cs); or the caller runs the programs and passes their tabular (-m 8) output.
public static partial class ComparativeGenomics
{
    /// <summary>The searches of Tettelin et al. (2005) that found a gene conserved.</summary>
    [Flags]
    public enum ConservationSearches
    {
        /// <summary>No search produced a qualifying alignment (the gene is not conserved).</summary>
        None = 0,

        /// <summary>(i) Protein against the other strain's proteins (<c>ssearch</c>).</summary>
        ProteinVsProteins = 1,

        /// <summary>(ii) Gene DNA against the other strain's genome DNA (<c>fasta</c>).</summary>
        GeneVsGenome = 2,

        /// <summary>(iii) Protein against the translated genome DNA of the other strain (<c>tfasty</c>).</summary>
        ProteinVsGenome = 4,
    }

    /// <summary>One alignment reported by a FASTA program (a line of <c>-m 8</c> output).</summary>
    /// <param name="QueryId">Query (gene) id.</param>
    /// <param name="SubjectId">Subject (protein or genome sequence) id.</param>
    /// <param name="PercentIdentity">Percent identity of the alignment (0-100).</param>
    /// <param name="QueryStart">1-based query coordinate of one end of the alignment.</param>
    /// <param name="QueryEnd">1-based query coordinate of the other end; smaller than <paramref name="QueryStart"/> for a
    /// reverse-strand DNA alignment.</param>
    /// <param name="EValue">Expect value.</param>
    /// <param name="BitScore">Bit score.</param>
    public readonly record struct FastaAlignment(
        string QueryId,
        string SubjectId,
        double PercentIdentity,
        int QueryStart,
        int QueryEnd,
        double EValue,
        double BitScore);

    /// <summary>Conservation of one gene of a strain in another strain.</summary>
    /// <param name="GeneId">Gene id.</param>
    /// <param name="Searches">Searches with at least one qualifying alignment.</param>
    public readonly record struct GeneConservation(string GeneId, ConservationSearches Searches)
    {
        /// <summary>At least one of the three searches produced a qualifying alignment.</summary>
        public bool Conserved => Searches != ConservationSearches.None;
    }

    /// <summary>Tettelin et al. (2005): minimum sequence conservation of a qualifying alignment (50%).</summary>
    public const double TettelinMinPercentIdentity = 50.0;

    /// <summary>Tettelin et al. (2005): minimum fraction of the protein / gene length a qualifying alignment covers (50%).</summary>
    public const double TettelinMinCoverage = 0.5;

    /// <summary>
    /// Parses BLAST-style tabular output of the FASTA programs (<c>-m 8</c> or <c>-m 8C</c>; also BLAST <c>-outfmt 6</c>):
    /// 12 tab-separated columns qseqid, sseqid, pident, length, mismatch, gapopen, qstart, qend, sstart, send, evalue,
    /// bitscore. Empty lines and <c>#</c> comment lines are skipped.
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="text"/> is null.</exception>
    /// <exception cref="FormatException">A data line does not have 12 columns or a number does not parse.</exception>
    public static IReadOnlyList<FastaAlignment> ParseFastaTabularAlignments(string text)
    {
        ArgumentNullException.ThrowIfNull(text);
        var alignments = new List<FastaAlignment>();
        using var reader = new StringReader(text);
        int number = 0;
        while (reader.ReadLine() is { } line)
        {
            number++;
            if (string.IsNullOrWhiteSpace(line) || line[0] == '#') continue;
            var f = line.Split('\t');
            var inv = CultureInfo.InvariantCulture;
            if (f.Length != 12
                || !double.TryParse(f[2], NumberStyles.Float, inv, out double identity)
                || !int.TryParse(f[6], NumberStyles.Integer, inv, out int queryStart)
                || !int.TryParse(f[7], NumberStyles.Integer, inv, out int queryEnd)
                || !double.TryParse(f[10], NumberStyles.Float, inv, out double eValue)
                || !TryParseBitScore(f[11], out double bitScore))
            {
                throw new FormatException($"Line {number} is not a 12-column tabular (-m 8) alignment.");
            }

            alignments.Add(new FastaAlignment(f[0], f[1], identity, queryStart, queryEnd, eValue, bitScore));
        }

        return alignments;
    }

    // FASTA prints inf / -inf for the bit scores of degenerate statistics.
    private static bool TryParseBitScore(string text, out double value)
    {
        value = text == "inf" ? double.PositiveInfinity : double.NegativeInfinity;
        return text is "inf" or "-inf" || double.TryParse(text, NumberStyles.Float, CultureInfo.InvariantCulture, out value);
    }

    /// <summary>
    /// Tettelin et al. (2005) test of which genes of one strain are conserved in another: a gene is conserved if at least one
    /// of the three searches produced an alignment with at least <paramref name="minPercentIdentity"/> (50%) conservation
    /// over at least <paramref name="minCoverage"/> (50%) of the protein / gene length. Each alignment is judged alone
    /// (several alignments of one gene are not added up). Coverage is the aligned query span
    /// |qend − qstart| + 1 over the query length: the protein length for searches (i) and (iii), the gene (DNA) length for
    /// search (ii). The paper says "sequence conservation" without defining it; percent identity (the quantity the tabular
    /// output carries) is used.
    /// </summary>
    /// <remarks>
    /// Search (i) is either supplied in <paramref name="proteinVsProteins"/> or run here by passing
    /// <paramref name="otherProteins"/> (<see cref="SearchProteinsSsearch"/>, whose alignments are added to any supplied);
    /// searches (ii) and (iii) likewise by passing <paramref name="otherGenome"/> (<see cref="SearchDnaFasta"/> with the
    /// <paramref name="genes"/> and <see cref="SearchTranslatedDnaTfasty"/> with the <paramref name="proteins"/>, each with
    /// E() below 2 by default, the limit of both programs for these searches).
    /// Externally, the searches are run for one strain pair, A against B (FASTA 36 syntax; the paper used FASTA 3.4 and
    /// states no options):
    /// <c>ssearch36 -m 8 A.faa B.faa</c>, <c>fasta36 -m 8 A.genes.fna B.genome.fna</c>,
    /// <c>tfasty36 -m 8 A.faa B.genome.fna</c>. The programs report alignments up to their E-value limit (10 for ssearch36,
    /// 2 for the two genome searches); no further E-value filter is applied. Subjects must belong to strain B only.
    /// </remarks>
    /// <param name="proteins">Predicted proteins of strain A (<see cref="Gene.Sequence"/> = amino acids; the queries of
    /// searches (i) and (iii)). A trailing <c>*</c> is not counted in the length.</param>
    /// <param name="genes">Predicted ORFs of strain A (<see cref="Gene.Sequence"/> = DNA; the queries of search (ii)), with
    /// the same ids as their proteins.</param>
    /// <param name="proteinVsProteins">Search (i) alignments.</param>
    /// <param name="geneVsGenome">Search (ii) alignments.</param>
    /// <param name="proteinVsGenome">Search (iii) alignments.</param>
    /// <param name="minPercentIdentity">Minimum percent identity (0-100).</param>
    /// <param name="minCoverage">Minimum covered fraction of the query (0-1).</param>
    /// <param name="otherProteins">Predicted proteins of strain B; when not null, search (i) is run natively with
    /// <paramref name="proteins"/> (without their trailing <c>*</c>) as queries.</param>
    /// <param name="ssearchOptions">Options of the native search (only with <paramref name="otherProteins"/>).</param>
    /// <param name="otherGenome">DNA sequences of strain B's genome (chromosomes, plasmids or contigs;
    /// <see cref="Gene.Sequence"/> = DNA); when not null, search (ii) is run natively with <paramref name="genes"/> as
    /// queries and search (iii) with <paramref name="proteins"/> (without their trailing <c>*</c>).</param>
    /// <param name="fastaOptions">Options of the native DNA search (only with <paramref name="otherGenome"/>).</param>
    /// <param name="tfastyOptions">Options of the native translated search (only with <paramref name="otherGenome"/>).</param>
    /// <returns>One result per gene id, in the order of <paramref name="proteins"/> then ids only in <paramref name="genes"/>.</returns>
    /// <exception cref="ArgumentNullException">A list is null.</exception>
    /// <exception cref="ArgumentException">A repeated or empty-sequence query, an alignment whose query is not in the query
    /// list of its search, or query coordinates outside the query; <paramref name="ssearchOptions"/> without
    /// <paramref name="otherProteins"/>, <paramref name="fastaOptions"/> or <paramref name="tfastyOptions"/> without
    /// <paramref name="otherGenome"/>; or a sequence one of the native searches rejects.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A threshold is outside its range.</exception>
    public static IReadOnlyList<GeneConservation> FindConservedGenesFromAlignments(
        IReadOnlyList<Gene> proteins,
        IReadOnlyList<Gene> genes,
        IReadOnlyList<FastaAlignment> proteinVsProteins,
        IReadOnlyList<FastaAlignment> geneVsGenome,
        IReadOnlyList<FastaAlignment> proteinVsGenome,
        double minPercentIdentity = TettelinMinPercentIdentity,
        double minCoverage = TettelinMinCoverage,
        IReadOnlyList<Gene>? otherProteins = null,
        SsearchOptions? ssearchOptions = null,
        IReadOnlyList<Gene>? otherGenome = null,
        FastaDnaSearchOptions? fastaOptions = null,
        TfastySearchOptions? tfastyOptions = null)
    {
        ArgumentNullException.ThrowIfNull(proteins);
        ArgumentNullException.ThrowIfNull(genes);
        ArgumentNullException.ThrowIfNull(proteinVsProteins);
        ArgumentNullException.ThrowIfNull(geneVsGenome);
        ArgumentNullException.ThrowIfNull(proteinVsGenome);
        if (!(minPercentIdentity >= 0 && minPercentIdentity <= 100))
            throw new ArgumentOutOfRangeException(nameof(minPercentIdentity));
        ArgumentGuard.ThrowIfNotFraction(minCoverage);
        if (otherProteins is null && ssearchOptions is not null)
            throw new ArgumentException("Search options are used with otherProteins only.", nameof(ssearchOptions));
        if (otherGenome is null && fastaOptions is not null)
            throw new ArgumentException("Search options are used with otherGenome only.", nameof(fastaOptions));
        if (otherGenome is null && tfastyOptions is not null)
            throw new ArgumentException("Search options are used with otherGenome only.", nameof(tfastyOptions));

        var order = new List<string>();
        var found = new Dictionary<string, ConservationSearches>(StringComparer.Ordinal);

        Dictionary<string, int> Lengths(IReadOnlyList<Gene> queries, bool protein, string parameter)
        {
            var lengths = new Dictionary<string, int>(StringComparer.Ordinal);
            foreach (var query in queries)
            {
                string sequence = query.Sequence ?? string.Empty;
                if (protein) sequence = sequence.TrimEnd('*');
                if (sequence.Length == 0)
                    throw new ArgumentException($"Gene '{query.Id}' has no sequence.", parameter);
                if (!lengths.TryAdd(query.Id, sequence.Length))
                    throw new ArgumentException($"Gene id '{query.Id}' is repeated.", parameter);
                if (found.TryAdd(query.Id, ConservationSearches.None))
                    order.Add(query.Id);
            }

            return lengths;
        }

        var proteinLengths = Lengths(proteins, true, nameof(proteins));
        var geneLengths = Lengths(genes, false, nameof(genes));

        void Apply(IReadOnlyList<FastaAlignment> alignments, Dictionary<string, int> lengths,
            ConservationSearches search, string parameter)
        {
            foreach (var a in alignments)
            {
                if (!lengths.TryGetValue(a.QueryId, out int length))
                    throw new ArgumentException($"Alignment query '{a.QueryId}' is not among the queries.", parameter);
                if (a.PercentIdentity < 0) continue; // FASTA's empty alignment (-100 % over 0 columns, coordinates 1..0)
                if (Math.Min(a.QueryStart, a.QueryEnd) < 1 || Math.Max(a.QueryStart, a.QueryEnd) > length)
                    throw new ArgumentException($"Alignment coordinates of '{a.QueryId}' are outside its {length} residues.", parameter);
                int covered = Math.Abs(a.QueryEnd - a.QueryStart) + 1;
                if (a.PercentIdentity >= minPercentIdentity && covered >= minCoverage * length)
                    found[a.QueryId] |= search;
            }
        }

        List<Gene> ProteinQueries() =>
            proteins.Select(p => p with { Sequence = p.Sequence!.TrimEnd('*') }).ToList(); // validated by Lengths()

        Apply(proteinVsProteins, proteinLengths, ConservationSearches.ProteinVsProteins, nameof(proteinVsProteins));
        if (otherProteins is not null)
        {
            var native = SearchProteinsSsearch(ProteinQueries(), otherProteins, ssearchOptions)
                .Select(a => a.ToFastaAlignment()).ToList();
            Apply(native, proteinLengths, ConservationSearches.ProteinVsProteins, nameof(otherProteins));
        }

        Apply(geneVsGenome, geneLengths, ConservationSearches.GeneVsGenome, nameof(geneVsGenome));
        if (otherGenome is not null)
        {
            var native = SearchDnaFasta(genes, otherGenome, fastaOptions)
                .Select(a => a.ToFastaAlignment()).ToList();
            Apply(native, geneLengths, ConservationSearches.GeneVsGenome, nameof(otherGenome));
        }

        Apply(proteinVsGenome, proteinLengths, ConservationSearches.ProteinVsGenome, nameof(proteinVsGenome));
        if (otherGenome is not null)
        {
            var native = SearchTranslatedDnaTfasty(ProteinQueries(), otherGenome, tfastyOptions)
                .Select(a => a.ToFastaAlignment()).ToList();
            Apply(native, proteinLengths, ConservationSearches.ProteinVsGenome, nameof(otherGenome));
        }

        return order.Select(id => new GeneConservation(id, found[id])).ToList();
    }
}
