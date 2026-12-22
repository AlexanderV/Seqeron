using System.Collections.Generic;
using System.Globalization;
using System.Text;
using Seqeron.Genomics.Analysis;

namespace Seqeron.Genomics.Chromosome;

// BUSCO genome mode, eukaryote default pipeline (BUSCO >= 5.7.0, CHANGELOG "Make Miniprot pipeline the default option for eukaryote genomes";
// user guide "Miniprot pipeline (default for eukaryota)"; no species training): a line-by-line port of
//   busco/analysis/GenomeAnalysis.py   GenomeAnalysisEukaryotesMiniprot.run_analysis / run_miniprot, GenomeAnalysisEukaryotes.validate_output,
//                                      get_exon_records, reconstruct_hmmer_results, trim_sequence, handle_overlaps, handle_diff_busco_overlap,
//                                      get_entries_to_remove, find_unused_exons, adjust_exon_categories
//   busco/busco_tools/miniprot.py      MiniprotIndexRunner, MiniprotAlignRunner (command line, parse_output, record_gene_details,
//                                      write_protein_sequences_per_busco)
//   busco/busco_tools/base.py          GenePredictor.detect_overlap / find_overlaps / get_matches
//   busco/busco_tools/hmmer.py         process_output, filter, consolidate_busco_lists (miniprot branch), _get_stop_codon_percent_and_avg_identity
// on top of the miniprot search layer (MiniprotIndex.cs, MiniprotAlign.cs, MiniprotNasw.cs) and the hmmsearch port (ProfileCompleteness.cs,
// Plan7ProfileHmm). BUSCO calls   miniprot -t N -d ref.mpi genome   and   miniprot --trans -u -I --outs 0.95 -t N --gff ref.mpi refseq_db.faa
// and hmmsearch --domtblout --cpu 1 hmms/<busco>.hmm <busco>.faa for the translated proteins of every BUSCO.
public static partial class GenomeAssemblyAnalyzer
{
    /// <summary><c>--outs 0.95</c> of BUSCO's <c>MiniprotAlignRunner.configure_job</c> (miniprot's own default is 0.99).</summary>
    public const float BuscoMiniprotOutSimilarity = 0.95f;

    /// <summary>Overlap fraction of <c>MiniprotAlignRunner.parse_output</c>: a hit overlapping a higher-scoring one of the same BUSCO group by more than this fraction of the longer is dropped.</summary>
    public const double BuscoMiniprotOverlapFraction = 0.8;

    /// <summary>Length of the numpy <c>U10000</c> field that holds the translated protein of a hit: longer translations are truncated.</summary>
    public const int BuscoMiniprotMaxProteinLength = 10000;

    /// <summary>Source of BUSCO's per-hit <c>stop_codon_count</c> (internal-stop evidence of the miniprot pipeline).</summary>
    public enum BuscoStopCodonSource
    {
        /// <summary>
        /// Verbatim <c>miniprot.py</c> <c>parse_output</c>: <c>int(fields[17].split(":")[2])</c> where <c>fields</c> are the PAF columns after <c>##PAF</c>. In the PAF line written by
        /// miniprot (<c>format.c</c> <c>mp_write_paf</c>, tags <c>AS ms np fs st da do</c>) column 17 is <c>da:i:</c> (<c>dist_start</c>), not <c>st:i:</c> (column 16, the in-frame stops),
        /// so BUSCO treats "alignment does not start at a start codon" as an internal stop. Default: the behaviour of BUSCO.
        /// </summary>
        BuscoColumn17,

        /// <summary>The in-frame stop count of miniprot (<c>st:i:</c>, <see cref="MiniprotOutputRecord.StopCodons"/>), i.e. what the variable name says.</summary>
        InFrameStops,
    }

    /// <summary>Coding exon (GFF <c>CDS</c> line) of a miniprot hit: 1-based inclusive contig coordinates, the exon score, strand.</summary>
    public readonly record struct MiniprotCds(int Start, int End, int Score, char Strand);

    /// <summary>
    /// The content of one miniprot output record that BUSCO reads (<c>miniprot --trans --gff -u</c>: <c>##PAF</c> line, <c>##STA</c> line, <c>mRNA</c> and <c>CDS</c> lines).
    /// </summary>
    /// <param name="QueryName">Protein name (PAF column 0).</param>
    /// <param name="QueryLength">Protein length.</param>
    /// <param name="QueryStart">Aligned protein start (0-based).</param>
    /// <param name="QueryEnd">Aligned protein end (exclusive).</param>
    /// <param name="Strand">'+' or '-'.</param>
    /// <param name="ContigId">Contig name.</param>
    /// <param name="ContigLength">Contig length.</param>
    /// <param name="TargetStart">0-based start on the forward strand (PAF column 7; the stop codon is not included).</param>
    /// <param name="TargetEnd">End on the forward strand, exclusive (PAF column 8).</param>
    /// <param name="MatchBases">PAF column 9: <c>3 × identical residues</c>.</param>
    /// <param name="AlignmentLength">PAF column 10 (<c>blen</c>).</param>
    /// <param name="DpScore"><c>AS:i:</c>.</param>
    /// <param name="DpMax"><c>ms:i:</c> (BUSCO's hit score, PAF column 13).</param>
    /// <param name="Positive"><c>np:i:</c>.</param>
    /// <param name="Frameshifts"><c>fs:i:</c>.</param>
    /// <param name="StopCodons"><c>st:i:</c> (PAF column 16).</param>
    /// <param name="DistStart"><c>da:i:</c> (PAF column 17).</param>
    /// <param name="DistStop"><c>do:i:</c> (PAF column 18).</param>
    /// <param name="Translation">The <c>##STA</c> line: the translation of the aligned codons (matches, deleted codons, split codons) plus the next codon when 3 nucleotides follow and the last residue is not '*'.</param>
    /// <param name="Identity">mRNA <c>Identity=%.4f</c> (<c>3 × identical / blen</c>).</param>
    /// <param name="Cds"><c>CDS</c> lines in miniprot's order; with a terminal stop codon the last CDS includes it (GFF3).</param>
    public sealed record MiniprotOutputRecord(
        string QueryName, int QueryLength, int QueryStart, int QueryEnd, char Strand, string ContigId, int ContigLength, int TargetStart, int TargetEnd,
        int MatchBases, int AlignmentLength, int DpScore, int DpMax, int Positive, int Frameshifts, int StopCodons, int DistStart, int DistStop,
        string Translation, double Identity, IReadOnlyList<MiniprotCds> Cds);

    /// <summary>A gene of the BUSCO miniprot pipeline (one <c>save_record</c> entry of <c>MiniprotAlignRunner.parse_output</c>).</summary>
    /// <param name="GeneId">BUSCO long gene id <c>protein|contig:start-end|strand</c> (start = PAF 0-based start, end = PAF end).</param>
    /// <param name="BuscoId">BUSCO id: the protein name before the first '_'.</param>
    /// <param name="TargetId">Reference protein name.</param>
    /// <param name="ContigId">Contig.</param>
    /// <param name="ContigStart">PAF start (0-based).</param>
    /// <param name="ContigEnd">PAF end.</param>
    /// <param name="Strand">'+' or '-'.</param>
    /// <param name="Exons">CDS exons (1-based inclusive, strand-agnostic low/high order as printed).</param>
    /// <param name="Protein">Translated protein (<c>##STA</c>, truncated to <see cref="BuscoMiniprotMaxProteinLength"/>).</param>
    /// <param name="ProteinStart">Aligned reference protein start.</param>
    /// <param name="ProteinEnd">Aligned reference protein end.</param>
    /// <param name="ProteinLength">Reference protein length.</param>
    /// <param name="StopCodonCount">BUSCO's <c>stop_codon_count</c> (see <see cref="BuscoStopCodonSource"/>).</param>
    /// <param name="Identity">Identity as float32.</param>
    /// <param name="Score">PAF <c>ms:i:</c>.</param>
    public sealed record BuscoMiniprotGene(
        string GeneId, string BuscoId, string TargetId, string ContigId, int ContigStart, int ContigEnd, char Strand, IReadOnlyList<MiniprotCds> Exons,
        string Protein, int ProteinStart, int ProteinEnd, int ProteinLength, int StopCodonCount, float Identity, int Score);

    /// <summary>Options of <c>AssessBuscoGenomeCompleteness</c>.</summary>
    public sealed record BuscoGenomeOptions
    {
        /// <summary>BUSCO length rule (default odb10).</summary>
        public BuscoDatasetVersion DatasetVersion { get; init; } = BuscoDatasetVersion.Odb10;

        /// <summary>Index options of the miniprot run (default miniprot's <c>-k 6 -M 1 -L 30 -b 8 -T 1</c>; BUSCO passes none).</summary>
        public MiniprotIndexOptions? MiniprotIndex { get; init; }

        /// <summary>
        /// Mapping options, the base of BUSCO's command line (default miniprot's defaults); <c>-I</c> (maximum intron from the genome size,
        /// <see cref="BuscoMiniprotMapOptions"/>) and <c>--outs 0.95</c> are applied on top.
        /// </summary>
        public MiniprotMapOptions? MiniprotMap { get; init; }

        /// <summary>hmmsearch filter cascade (default <c>hmmsearch</c> defaults).</summary>
        public Plan7ProfileHmm.Plan7SearchOptions? Filters { get; init; }

        /// <summary>Source of the per-hit stop-codon count (default: verbatim BUSCO).</summary>
        public BuscoStopCodonSource StopCodonSource { get; init; } = BuscoStopCodonSource.BuscoColumn17;
    }

    /// <summary>Result of the BUSCO genome pipeline.</summary>
    /// <param name="Summary">Complete / single / duplicated / fragmented / missing counts and percentages.</param>
    /// <param name="Calls">Per-profile calls (gene ids are BUSCO short ids <c>contig:start-end</c>).</param>
    /// <param name="Genes">The miniprot genes that survived BUSCO's overlap filter (the <c>gene_details</c> before trimming).</param>
    /// <param name="StopCodonPercent">BUSCO's E (internal stop) percentage of the Complete BUSCOs (0 when none).</param>
    /// <param name="AverageIdentity">BUSCO's average miniprot identity of the matched BUSCOs, rounded to 2 decimals (null without matches).</param>
    public sealed record BuscoGenomeReport(
        CompletenessResult Summary, IReadOnlyList<ProfileBuscoCall> Calls, IReadOnlyList<BuscoMiniprotGene> Genes, double StopCodonPercent, double? AverageIdentity);

    /// <summary>
    /// <c>mp_mapopt_set_max_intron</c> (<c>miniprot -I</c>): <c>max_intron = clamp(int(sqrt(genome size) × 3.6 + 1), 10000, 300000)</c>, also the chaining bandwidth.
    /// </summary>
    public static int MiniprotMaxIntronFromGenomeSize(long genomeSize)
    {
        long x = (long)(Math.Sqrt(genomeSize) * 3.6 + 1.0);
        return (int)Math.Clamp(x, 10000L, 300000L);
    }

    /// <summary>The mapping options of BUSCO's command line <c>miniprot --trans -u -I --outs 0.95 --gff</c> on a genome of <paramref name="genomeSize"/> nucleotides.</summary>
    public static MiniprotMapOptions BuscoMiniprotMapOptions(long genomeSize, MiniprotMapOptions? baseOptions = null)
        => (baseOptions ?? new MiniprotMapOptions()) with { MaxIntron = MiniprotMaxIntronFromGenomeSize(genomeSize), OutSimilarity = BuscoMiniprotOutSimilarity };

    // ---------------------------------------------------------------------------------------------------------------------------------
    // miniprot output (format.c: mp_write_paf, mp_write_residue (--trans), mp_write_gff)
    // ---------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The PAF / <c>##STA</c> / GFF content of one aligned region (<c>mp_write_paf</c>, <c>mp_write_residue</c> with <c>--trans</c>, <c>mp_write_gff</c> of lh3/miniprot <c>format.c</c>).
    /// </summary>
    internal static MiniprotOutputRecord BuildMiniprotOutputRecord(MiniprotIndex mi, string queryName, int queryLength, MiniprotAlignResult res, int vid)
    {
        bool rev = (vid & 1) != 0;
        int cid = vid >> 1;
        int ctgLen = mi.ContigLength(cid);
        int ts = rev ? (int)(ctgLen - res.Ve) : (int)res.Vs, te = rev ? (int)(ctgLen - res.Vs) : (int)res.Ve;
        char strand = rev ? '-' : '+';

        var cds = new List<MiniprotCds>();
        for (int j = 0; j < res.Exons.Count; j++)
        {
            var f = res.Exons[j];
            long ve = f.Ve;
            if (res.HasStop && j + 1 == res.Exons.Count) ve += 3; // GFF3: the last CDS includes the stop codon
            long vs2 = rev ? ctgLen - ve : f.Vs, ve2 = rev ? ctgLen - f.Vs : ve;
            cds.Add(new MiniprotCds((int)vs2 + 1, (int)ve2, f.Score, strand));
        }

        double identity = res.Blen > 0 ? double.Parse((res.NIden * 3.0 / res.Blen).ToString("F4", CultureInfo.InvariantCulture), CultureInfo.InvariantCulture) : double.NaN;
        return new MiniprotOutputRecord(queryName, queryLength, res.Qs, res.Qe, strand, mi.ContigId(cid), ctgLen, ts, te,
            res.NIden * 3, res.Blen, res.DpScore, res.DpMax, res.NPlus, res.NFs, res.NStop, res.DistStart, res.DistStop,
            MiniprotTranslationLine(mi, res, vid), identity, cds);
    }

    // mp_write_residue: str[4] ("##STA"): the amino acids of M / D codons and of the split codon of a phase-1/2 intron, then one more codon.
    private static string MiniprotTranslationLine(MiniprotIndex mi, MiniprotAlignResult res, int vid)
    {
        bool rev = (vid & 1) != 0;
        int cid = vid >> 1;
        long ctgLen = mi.ContigLength(cid);
        long ve3 = Math.Min(res.Ve + 3, ctgLen);
        byte[] nt = rev
            ? MiniprotStrand(mi.Contigs[cid].Nt4, ctgLen - ve3, ctgLen - res.Vs, true)
            : MiniprotStrand(mi.Contigs[cid].Nt4, res.Vs, ve3, false);
        var codon = MiniprotCodonTable(mi.Options.GeneticCode);
        char AaOf(byte n1, byte n2, byte n3) => n1 > 3 || n2 > 3 || n3 > 3 ? 'X' : MiniprotAminoAcids[codon[n1 << 4 | n2 << 2 | n3]];
        var sb = new StringBuilder();
        int nl = 0;
        foreach (uint c in res.Cigar)
        {
            int op = (int)(c & 0xf), len = (int)(c >> 4);
            switch (op)
            {
                case NsCigarM:
                case NsCigarD:
                    for (int l = 0, i = nl; l < len; l++, i += 3) sb.Append(AaOf(nt[i], nt[i + 1], nt[i + 2]));
                    nl += 3 * len;
                    break;
                case NsCigarF:
                case NsCigarG:
                    nl += len;
                    break;
                case NsCigarN:
                    nl += len;
                    break;
                case NsCigarU:
                    sb.Append(AaOf(nt[nl], nt[nl + len - 2], nt[nl + len - 1]));
                    nl += len;
                    break;
                case NsCigarV:
                    sb.Append(AaOf(nt[nl], nt[nl + 1], nt[nl + len - 1]));
                    nl += len;
                    break;
            }
        }
        if (nt.Length == res.Ve - res.Vs + 3 && (sb.Length == 0 || sb[^1] != '*'))
            sb.Append(AaOf(nt[nl], nt[nl + 1], nt[nl + 2]));
        return sb.ToString();
    }

    // ---------------------------------------------------------------------------------------------------------------------------------
    // MiniprotAlignRunner.parse_output + record_gene_details
    // ---------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The genes of BUSCO's miniprot runner: the lineage reference proteins (<c>refseq_db.faa</c>) are mapped against the assembly with
    /// <c>miniprot --trans -u -I --outs 0.95 --gff</c> (index options default), the hits are grouped by BUSCO id (protein name before the first '_'),
    /// ranked by score and every hit that overlaps an already selected hit of its group on the same contig by more than 80 % of the longer one is dropped
    /// (<c>parse_output</c>); the remaining hits are the genes.
    /// </summary>
    /// <param name="assembly">Assembly sequences.</param>
    /// <param name="refseqProteins">Lineage reference proteins (<c>id</c> = <c>&lt;busco id&gt;_&lt;n&gt;[:...]</c>).</param>
    /// <param name="options">Options (<see cref="BuscoGenomeOptions.MiniprotIndex"/>, <see cref="BuscoGenomeOptions.MiniprotMap"/>, <see cref="BuscoGenomeOptions.StopCodonSource"/>).</param>
    public static IReadOnlyList<BuscoMiniprotGene> PredictBuscoMiniprotGenes(
        IEnumerable<(string Id, string Sequence)> assembly, IEnumerable<(string Id, string Sequence)> refseqProteins, BuscoGenomeOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(assembly);
        ArgumentNullException.ThrowIfNull(refseqProteins);
        var o = options ?? new BuscoGenomeOptions();
        var seqs = MaterializeAssembly(assembly, nameof(assembly));
        var proteins = refseqProteins.Select(p => (p.Id, Sequence: RequireProteinMarker(p.Id, p.Sequence, nameof(refseqProteins)))).ToList();
        var mi = BuildMiniprotIndex(seqs, o.MiniprotIndex);
        long genomeSize = seqs.Sum(s => (long)s.Sequence.Length);
        var mo = BuscoMiniprotMapOptions(genomeSize, o.MiniprotMap);
        var records = new List<MiniprotOutputRecord>();
        foreach (var (id, protein) in proteins)
            foreach (var hit in MiniprotAlignedHits(mi, protein, mo))
                records.Add(BuildMiniprotOutputRecord(mi, id, protein.Length, hit.Result, hit.Vid));
        return BuscoMiniprotGenesFromRecords(records, o.StopCodonSource);
    }

    /// <summary><c>MiniprotAlignRunner.parse_output</c> + <c>save_record</c> on the output records (in miniprot's output order) of the reference proteins.</summary>
    public static IReadOnlyList<BuscoMiniprotGene> BuscoMiniprotGenesFromRecords(IReadOnlyList<MiniprotOutputRecord> records, BuscoStopCodonSource stopSource = BuscoStopCodonSource.BuscoColumn17)
    {
        ArgumentNullException.ThrowIfNull(records);
        var groups = new OrderedDictionary<string, List<(MiniprotOutputRecord Rec, int Score)>>(StringComparer.Ordinal);
        foreach (var r in records)
        {
            string busco = BuscoIdOf(r.QueryName);
            if (!groups.TryGetValue(busco, out var l)) groups[busco] = l = [];
            l.Add((r, r.DpMax));
        }
        var genes = new List<BuscoMiniprotGene>();
        foreach (var (busco, hits0) in groups)
        {
            var hits = hits0.OrderByDescending(h => h.Score).ToList(); // Python sort(key=-score) is stable
            var selected = new List<MiniprotOutputRecord>();
            foreach (var (rec, _) in hits)
            {
                long l1 = rec.TargetEnd - rec.TargetStart;
                bool drop = false;
                foreach (var e in selected)
                {
                    if (e.ContigId != rec.ContigId) continue;
                    long s = e.TargetStart, en = e.TargetEnd;
                    if ((rec.TargetStart <= s && s <= rec.TargetEnd) || (s <= rec.TargetStart && rec.TargetStart <= en))
                    {
                        long l2 = en - s;
                        long overlap = Math.Min(en, rec.TargetEnd) - Math.Max(s, rec.TargetStart);
                        if (overlap > BuscoMiniprotOverlapFraction * Math.Max(l1, l2)) { drop = true; break; }
                    }
                }
                if (!drop) selected.Add(rec);
            }
            foreach (var rec in selected)
            {
                string geneId = $"{rec.QueryName}|{rec.ContigId}:{rec.TargetStart}-{rec.TargetEnd}|{rec.Strand}";
                string aa = SequenceCase.ToUpperAscii(rec.Translation);
                if (aa.Length > BuscoMiniprotMaxProteinLength) aa = aa[..BuscoMiniprotMaxProteinLength];
                int stop = stopSource == BuscoStopCodonSource.BuscoColumn17 ? rec.DistStart : rec.StopCodons;
                genes.Add(new BuscoMiniprotGene(geneId, busco, rec.QueryName, rec.ContigId, rec.TargetStart, rec.TargetEnd, rec.Strand, rec.Cds, aa,
                    rec.QueryStart, rec.QueryEnd, rec.QueryLength, stop, (float)rec.Identity, rec.DpMax));
            }
        }
        return genes;
    }

    private static string BuscoIdOf(string targetId)
    {
        int i = targetId.IndexOf('_');
        return i < 0 ? targetId : targetId[..i];
    }

    // ---------------------------------------------------------------------------------------------------------------------------------
    // Genome pipeline: miniprot -> hmmsearch per BUSCO -> validate_output -> filter -> consolidate
    // ---------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// BUSCO genome-mode completeness of the default eukaryote (Miniprot) pipeline with the profiles given as HMMER3 text and the BUSCO cut-off files.
    /// </summary>
    /// <param name="assembly">Assembly sequences.</param>
    /// <param name="refseqProteins">Lineage <c>refseq_db.faa</c> proteins (ids <c>&lt;busco id&gt;_&lt;n&gt;...</c>).</param>
    /// <param name="profileHmmTexts">Profiles (id = BUSCO id).</param>
    /// <param name="scoresCutoffText">BUSCO <c>scores_cutoff</c> content.</param>
    /// <param name="lengthsCutoffText">BUSCO <c>lengths_cutoff</c> content (null only for legacy odb12).</param>
    /// <param name="options">Options (dataset version, miniprot, filters).</param>
    public static BuscoGenomeReport AssessBuscoGenomeCompleteness(
        IEnumerable<(string Id, string Sequence)> assembly, IEnumerable<(string Id, string Sequence)> refseqProteins,
        IEnumerable<(string Id, string HmmText)> profileHmmTexts, string scoresCutoffText, string? lengthsCutoffText, BuscoGenomeOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(profileHmmTexts);
        var o = options ?? new BuscoGenomeOptions();
        var scores = ParseBuscoScoreCutoffs(scoresCutoffText);
        IReadOnlyDictionary<string, (double MeanLength, double Sigma)>? lengths = o.DatasetVersion switch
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
        return AssessBuscoGenomeCompleteness(assembly, refseqProteins, profiles, o);
    }

    /// <summary>
    /// BUSCO genome-mode completeness (default eukaryote Miniprot pipeline) with parsed profiles: <see cref="PredictBuscoMiniprotGenes"/>, then for every
    /// BUSCO with a profile <c>hmmsearch</c> of its profile against the translated proteins of the genes of that BUSCO (E-value database size Z = the number of
    /// proteins of that BUSCO), then <see cref="ClassifyBuscoGenomeRows"/> (BUSCO <c>process_output</c>, <c>validate_output</c>, <c>filter</c>, <c>consolidate_busco_lists</c>).
    /// </summary>
    public static BuscoGenomeReport AssessBuscoGenomeCompleteness(
        IEnumerable<(string Id, string Sequence)> assembly, IEnumerable<(string Id, string Sequence)> refseqProteins, IReadOnlyList<BuscoProfile> profiles,
        BuscoGenomeOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(profiles);
        var o = options ?? new BuscoGenomeOptions();
        if (profiles.Select(p => p.Id).Distinct(StringComparer.Ordinal).Count() != profiles.Count)
            throw new ArgumentException("Profile ids must be unique.", nameof(profiles));
        foreach (var p in profiles)
            if (o.DatasetVersion == BuscoDatasetVersion.Odb10 && !(p.Cutoff.Sigma > 0)) throw new ArgumentException($"Profile '{p.Id}' needs a positive length sigma.", nameof(profiles));
        if (profiles.Count == 0)
            return new BuscoGenomeReport(new CompletenessResult(0, 0, 0, 0, 0, 0, 0, 0), [], [], 0, null);

        var genes = PredictBuscoMiniprotGenes(assembly, refseqProteins, o);
        var byBusco = genes.GroupBy(g => g.BuscoId, StringComparer.Ordinal).ToDictionary(g => g.Key, g => g.ToList(), StringComparer.Ordinal);
        var cutoffs = new Dictionary<string, BuscoProfileCutoff>(StringComparer.Ordinal);
        var perProfile = new List<(string Id, IReadOnlyList<HmmerDomainRow> Rows)>();
        foreach (var p in profiles)
        {
            cutoffs[p.Id] = p.Cutoff;
            if (!byBusco.TryGetValue(p.Id, out var list)) continue; // no .faa file, no hmmsearch job, no .out file
            perProfile.Add((p.Id, SearchProfileTargets(p.Profile, list.Select(g => (g.GeneId, g.Protein)).ToList(), o.Filters)));
        }
        return ClassifyBuscoGenomeRows(genes, perProfile, cutoffs, profiles.Select(p => p.Id).ToList(), o.DatasetVersion);
    }

    // ---------------------------------------------------------------------------------------------------------------------------------
    // validate_output machinery (numpy structured arrays of exon records)
    // ---------------------------------------------------------------------------------------------------------------------------------

    // dtype of GenomeAnalysisEukaryotes.get_exon_records: gene_id, target_id, contig_id, low_coord, high_coord, strand, score (float32), run_number.
    private readonly record struct ExonRecord(string GeneId, string TargetId, string ContigId, int Low, int High, char Strand, float Score, int RunNumber)
    {
        public string ExonId => $"{GeneId}|{Low}-{High}";
    }

    // numpy np.sort(a, order=["low_coord"]) on a structured array: low_coord first, the other fields in dtype order break ties.
    private static int CompareExons(ExonRecord a, ExonRecord b)
    {
        int c = a.Low.CompareTo(b.Low);
        if (c != 0) return c;
        c = string.CompareOrdinal(a.GeneId, b.GeneId);
        if (c != 0) return c;
        c = string.CompareOrdinal(a.TargetId, b.TargetId);
        if (c != 0) return c;
        c = string.CompareOrdinal(a.ContigId, b.ContigId);
        if (c != 0) return c;
        c = a.High.CompareTo(b.High);
        if (c != 0) return c;
        c = a.Strand.CompareTo(b.Strand);
        if (c != 0) return c;
        c = a.Score.CompareTo(b.Score);
        if (c != 0) return c;
        return a.RunNumber.CompareTo(b.RunNumber);
    }

    private static List<ExonRecord> SortExons(IEnumerable<ExonRecord> exons)
    {
        var l = exons.ToList();
        l.Sort(CompareExons);
        return l;
    }

    // GenePredictor.detect_overlap + get_matches for one contig.
    private static List<(ExonRecord Lower, ExonRecord Higher)> BuscoDetectOverlap(IReadOnlyList<ExonRecord> arr, string contig)
    {
        var sorted = SortExons(arr.Where(e => e.ContigId == contig));
        var overlaps = new List<(ExonRecord, ExonRecord)>();
        var entriesToRemove = new HashSet<string>(StringComparer.Ordinal);
        var handled = new HashSet<string>(StringComparer.Ordinal);
        for (int a = 0; a < sorted.Count; a++)
        {
            var row1 = sorted[a];
            string exon1 = row1.ExonId;
            if (entriesToRemove.Contains(exon1)) continue;
            int first = a;
            while (first > 0 && sorted[first - 1].Low >= row1.Low) first--; // matches: low_coord >= row1.low and < row1.high, in sorted order
            for (int b = first; b < sorted.Count && sorted[b].Low < row1.High; b++)
            {
                var row2 = sorted[b];
                if (row2.Low < row1.Low) continue;
                string exon2 = row2.ExonId;
                if (handled.Contains(exon2)) continue;
                if (exon1 == exon2) continue;
                if (GenePart(row1.GeneId) != GenePart(row2.GeneId) && row1.Strand == row2.Strand && row1.Low % 3 == row2.Low % 3)
                {
                    if (row1.Score > row2.Score) { entriesToRemove.Add(exon2); overlaps.Add((row2, row1)); }
                    else { entriesToRemove.Add(exon1); overlaps.Add((row1, row2)); }
                }
            }
            handled.Add(exon1);
        }
        return overlaps;
    }

    private static string GenePart(string geneId) // gene_id.rsplit("|", 1)[-2]
    {
        int i = geneId.LastIndexOf('|');
        return i < 0 ? throw new ArgumentException($"Gene id '{geneId}' has no '|'.") : geneId[..i];
    }

    // GenePredictor.find_overlaps: contigs in np.unique order, then the overlaps by decreasing max score (np.argsort()[::-1]; ties: stable ascending, reversed).
    private static List<(ExonRecord Lower, ExonRecord Higher)> BuscoFindOverlaps(IReadOnlyList<ExonRecord> arr)
    {
        var overlaps = new List<(ExonRecord Lower, ExonRecord Higher)>();
        foreach (string contig in arr.Select(e => e.ContigId).Distinct(StringComparer.Ordinal).OrderBy(x => x, StringComparer.Ordinal))
            overlaps.AddRange(BuscoDetectOverlap(arr, contig));
        var order = Enumerable.Range(0, overlaps.Count).OrderBy(i => Math.Max(overlaps[i].Lower.Score, overlaps[i].Higher.Score)).ThenBy(i => i).Reverse().ToList();
        return order.Select(i => overlaps[i]).ToList();
    }

    private sealed class GeneDetail
    {
        public string ContigId = "", Protein = "";
        public int ContigStart, ContigEnd, RunNumber = 1, StopCodonCount;
        public char Strand;
        public List<MiniprotCds> Exons = [];
        public float Identity;
        public GeneDetail Copy() => (GeneDetail)MemberwiseClone();
    }

    // gene_update_mapping[busco][gene id] = {new_gene_coords, start_trim, end_trim} (new_gene_coords is only read back through gene_details)
    private readonly record struct UpdateEntry(double StartTrim, double EndTrim);

    private sealed class BuscoGenomeRunner
    {
        public readonly Dictionary<string, GeneDetail> GeneDetails = new(StringComparer.Ordinal);
        public readonly Dictionary<string, Dictionary<string, UpdateEntry>> GeneUpdateMapping = new(StringComparer.Ordinal);
        public readonly BuscoState State;

        public BuscoGenomeRunner(BuscoState state) { State = state; }

        private static OrderedDictionary<string, OrderedDictionary<string, List<BuscoMatch>>> Merge(BuscoState st)
        {
            var merged = new OrderedDictionary<string, OrderedDictionary<string, List<BuscoMatch>>>(StringComparer.Ordinal);
            foreach (var d in new[] { st.Complete, st.VeryLarge, st.Fragment })
                foreach (var (busco, genes) in d)
                {
                    if (!merged.TryGetValue(busco, out var gm)) merged[busco] = gm = new OrderedDictionary<string, List<BuscoMatch>>(StringComparer.Ordinal);
                    foreach (var (gene, ms) in genes)
                    {
                        if (!gm.TryGetValue(gene, out var l)) gm[gene] = l = [];
                        l.AddRange(ms);
                    }
                }
            return merged;
        }

        private List<ExonRecord> GetExonRecords(OrderedDictionary<string, OrderedDictionary<string, List<BuscoMatch>>> buscoDict)
        {
            var records = new List<ExonRecord>();
            foreach (var (buscoId, geneMatch) in buscoDict)
                foreach (var (_, details) in geneMatch)
                {
                    string refId = details[0].RefGeneId;
                    var gd = GeneDetails[refId];
                    foreach (var e in gd.Exons)
                        records.Add(new ExonRecord(refId, buscoId, gd.ContigId, Math.Min(e.Start, e.End), Math.Max(e.Start, e.End), gd.Strand, (float)details[0].Score, gd.RunNumber));
                }
            return SortExons(records);
        }

        // validate_output
        public void ValidateOutput()
        {
            var merged = Merge(State);
            if (merged.Count == 0) return;
            var exonRecords = GetExonRecords(merged);
            var overlaps = BuscoFindOverlaps(exonRecords);
            if (overlaps.Count == 0) return;
            var toRemove = HandleOverlaps(overlaps, exonRecords, merged);
            var (c, mc) = Reconstruct(toRemove, exonRecords, State.Complete);
            var (v, mv) = Reconstruct(toRemove, exonRecords, State.VeryLarge);
            var (f, mf) = Reconstruct(toRemove, exonRecords, State.Fragment);
            Replace(State.Complete, c); Replace(State.VeryLarge, v); Replace(State.Fragment, f);
            Replace(State.MatchedComplete, mc); Replace(State.MatchedVeryLarge, mv); Replace(State.MatchedFragment, mf);
        }

        private static void Replace<T>(OrderedDictionary<string, T> target, OrderedDictionary<string, T> source)
        {
            target.Clear();
            foreach (var (k, v) in source) target[k] = v;
        }

        private List<ExonRecord> HandleOverlaps(
            List<(ExonRecord Lower, ExonRecord Higher)> overlaps, List<ExonRecord> exonRecords,
            OrderedDictionary<string, OrderedDictionary<string, List<BuscoMatch>>> hmmerResults)
        {
            var toRemove = new List<ExonRecord>();
            foreach (var (m1, m2) in overlaps)
            {
                if (toRemove.Contains(m1) || toRemove.Contains(m2)) continue;
                toRemove.AddRange(HandleDiffBuscoOverlap(m1, m2, exonRecords, hmmerResults));
            }
            return toRemove;
        }

        private static string ShortGeneId(string longId) // HMMERRunner.get_gene_id, genome mode
        {
            var parts = longId.Split('|');
            return parts.Length > 2 ? string.Join("|", parts[1..^1]) : parts[^2];
        }

        private List<ExonRecord> HandleDiffBuscoOverlap(
            ExonRecord match1, ExonRecord match2, List<ExonRecord> exonRecords, OrderedDictionary<string, OrderedDictionary<string, List<BuscoMatch>>> hmmerResults)
        {
            var exons1 = exonRecords.Where(e => e.GeneId == match1.GeneId).ToList();
            var exons2 = exonRecords.Where(e => e.GeneId == match2.GeneId).ToList();
            string busco1 = match1.TargetId, busco2 = match2.TargetId;
            string gene1 = ShortGeneId(match1.GeneId), gene2 = ShortGeneId(match2.GeneId);
            var details1 = hmmerResults[busco1][gene1];
            var details2 = hmmerResults[busco2][gene2];
            (double, double) Trim(string busco, string gene)
                => GeneUpdateMapping.TryGetValue(busco, out var m) && m.TryGetValue(gene, out var u) ? (u.StartTrim, u.EndTrim) : (0, 0);
            var trim1 = Trim(busco1, gene1);
            var trim2 = Trim(busco2, gene2);

            List<ExonRecord> priorityExons, secondaryExons;
            BuscoMatch priority, secondary;
            (double, double) priorityTrim, secondaryTrim;
            List<ExonRecord> Ordered(List<ExonRecord> ex, char strand)
            {
                var s = SortExons(ex);
                if (strand == '-') s.Reverse();
                return s;
            }
            if (details1[0].Score > details2[0].Score)
            {
                priority = details1[0]; secondary = details2[0];
                priorityExons = Ordered(exons1, match1.Strand); secondaryExons = Ordered(exons2, match2.Strand);
                priorityTrim = trim1; secondaryTrim = trim2;
            }
            else
            {
                priority = details2[0]; secondary = details1[0];
                priorityExons = Ordered(exons2, match2.Strand); secondaryExons = Ordered(exons1, match1.Strand);
                priorityTrim = trim2; secondaryTrim = trim1;
            }

            var (priorityUsed, priorityUnused) = FindUnusedExons(priority.EnvCoords, priorityExons, priorityTrim);
            var (secondaryUsed, secondaryUnused) = FindUnusedExons(secondary.EnvCoords, secondaryExons, secondaryTrim);

            var entries = new List<ExonRecord>();
            var used = priorityUsed.Concat(secondaryUsed).ToList();
            if (BuscoFindOverlaps(used).Count > 0) return secondaryExons; // remove the secondary match

            GetEntriesToRemove(secondaryUsed, priorityUnused, entries);
            GetEntriesToRemove(priorityUsed, secondaryUnused, entries);
            GetEntriesToRemove(priorityUnused, secondaryUnused, entries);
            return entries;
        }

        private static void GetEntriesToRemove(List<ExonRecord> priorityExons, List<ExonRecord> secondaryExons, List<ExonRecord> entriesToRemove)
        {
            var check = priorityExons.Concat(secondaryExons).ToList();
            foreach (var (lower, higher) in BuscoFindOverlaps(check))
            {
                if (entriesToRemove.Contains(lower) || entriesToRemove.Contains(higher)) continue;
                if (secondaryExons.Contains(lower) || secondaryExons.Contains(higher)) entriesToRemove.AddRange(secondaryExons);
            }
        }

        // find_unused_exons
        private static (List<ExonRecord> Used, List<ExonRecord> Unused) FindUnusedExons(
            IReadOnlyList<(int From, int To)> envCoords, List<ExonRecord> exons, (double Start, double End) geneTrim)
        {
            double remaining = 0;
            var unused = new List<ExonRecord>();
            var used = new List<ExonRecord>();
            int idx = 0;
            (int From, int To)? hmm = envCoords[idx];
            double startTrim = geneTrim.Start / 3.0;
            long cumul = 0;
            foreach (var entry in exons)
            {
                bool matched = false;
                int sizeNt = entry.High - entry.Low + 1;
                long sizeAa = (long)Math.Round(sizeNt / 3.0, MidpointRounding.ToEven);
                cumul += sizeAa;
                if (remaining > sizeAa)
                {
                    remaining -= sizeAa;
                    matched = true;
                }
                else if (remaining != 0)
                {
                    matched = true;
                }
                else if (hmm is not null)
                {
                    while (hmm.Value.From - startTrim < cumul + 1)
                    {
                        matched = true;
                        if (hmm.Value.To - startTrim <= cumul + 1)
                        {
                            idx++;
                            if (idx < envCoords.Count) { hmm = envCoords[idx]; continue; }
                            hmm = null;
                            break;
                        }
                        remaining = hmm.Value.To - startTrim - sizeAa + 1;
                        break;
                    }
                }
                if (matched) used.Add(entry); else unused.Add(entry);
            }
            if (used.Count > 0) (used, unused) = AdjustExonCategories(used, unused);
            return (used, unused);
        }

        private static (List<ExonRecord> Used, List<ExonRecord> Unused) AdjustExonCategories(List<ExonRecord> used, List<ExonRecord> unused)
        {
            int start = used.Min(e => e.Low), stop = used.Max(e => e.High);
            var relabeled = new HashSet<string>(StringComparer.Ordinal);
            foreach (var e in unused)
            {
                if ((e.Low >= start && e.Low < stop) || (e.High > start && e.High < stop))
                {
                    used.Add(e);
                    relabeled.Add(e.ExonId);
                }
            }
            return (used, unused.Where(e => !relabeled.Contains(e.ExonId)).ToList());
        }

        // reconstruct_hmmer_results
        private (OrderedDictionary<string, OrderedDictionary<string, List<BuscoMatch>>>, OrderedDictionary<string, List<string>>) Reconstruct(
            List<ExonRecord> entriesToRemove, List<ExonRecord> exonRecords, OrderedDictionary<string, OrderedDictionary<string, List<BuscoMatch>>> resultDict)
        {
            var dictNew = new OrderedDictionary<string, OrderedDictionary<string, List<BuscoMatch>>>(StringComparer.Ordinal);
            var matchedNew = new OrderedDictionary<string, List<string>>(StringComparer.Ordinal);
            foreach (var (buscoId, matches) in resultDict)
            {
                var buscoGroup = exonRecords.Where(e => e.TargetId == buscoId).ToList();
                foreach (var (geneId, details) in matches)
                {
                    string origGeneId = details[0].RefGeneId;
                    var buscoGeneGroup = buscoGroup.Where(e => e.GeneId == origGeneId).ToList();
                    int colon = geneId.LastIndexOf(':');
                    string coords = geneId[(colon + 1)..];
                    string newLow = coords.Split('-')[0], newHigh = coords.Split('-')[1];
                    double startTrim = 0, endTrim = 0;
                    string newLong, newShort;
                    var intersection = SortExons(buscoGeneGroup.Where(entriesToRemove.Contains).Distinct());
                    if (intersection.Count > 0)
                    {
                        var sortedGroup = SortExons(buscoGeneGroup);
                        if (intersection.SequenceEqual(sortedGroup)) continue; // remove the entire gene
                        var ordered = sortedGroup;
                        char strand = ordered[0].Strand;
                        foreach (var exon in ordered)
                        {
                            if (intersection.Contains(exon))
                            {
                                if (strand == '+') startTrim += exon.High - exon.Low + 1; else endTrim += exon.High - exon.Low + 1;
                            }
                            else { newLow = exon.Low.ToString(CultureInfo.InvariantCulture); break; }
                        }
                        for (int i = ordered.Count - 1; i >= 0; i--)
                        {
                            var exon = ordered[i];
                            if (intersection.Contains(exon))
                            {
                                if (strand == '+') endTrim += exon.High - exon.Low + 1; else startTrim += exon.High - exon.Low + 1;
                            }
                            else { newHigh = exon.High.ToString(CultureInfo.InvariantCulture); break; }
                        }
                        newLong = $"{origGeneId[..origGeneId.LastIndexOf(':')]}:{newLow}-{newHigh}|{strand}";
                        newShort = $"{geneId[..colon]}:{newLow}-{newHigh}";
                    }
                    else
                    {
                        newLong = origGeneId;
                        newShort = geneId;
                    }

                    details[0].RefGeneId = newLong;
                    int shift = (int)(startTrim / 3);
                    details[0].EnvCoords = details[0].EnvCoords.Select(x => (x.From - shift, x.To - shift)).ToList();
                    if (!dictNew.TryGetValue(buscoId, out var gm)) dictNew[buscoId] = gm = new OrderedDictionary<string, List<BuscoMatch>>(StringComparer.Ordinal);
                    gm[newShort] = details;
                    if (!matchedNew.TryGetValue(newShort, out var ml)) matchedNew[newShort] = ml = [];
                    ml.Add(buscoId);

                    if (newShort != geneId)
                    {
                        var copy = GeneDetails[origGeneId].Copy();
                        int lo = int.Parse(newLow, CultureInfo.InvariantCulture), hi = int.Parse(newHigh, CultureInfo.InvariantCulture);
                        copy.ContigStart = lo;
                        copy.ContigEnd = hi;
                        copy.Exons = GeneDetails[origGeneId].Exons.Where(e => Math.Min(e.Start, e.End) >= lo && Math.Max(e.Start, e.End) <= hi).ToList();
                        string aa = GeneDetails[origGeneId].Protein;
                        int from = Math.Min(aa.Length, (int)(startTrim / 3));
                        int to = Math.Max(from, aa.Length - (int)(endTrim / 3));
                        copy.Protein = aa[from..to];
                        GeneDetails[newLong] = copy;
                        if (!GeneUpdateMapping.TryGetValue(buscoId, out var um)) GeneUpdateMapping[buscoId] = um = new Dictionary<string, UpdateEntry>(StringComparer.Ordinal);
                        um[geneId] = new UpdateEntry(startTrim, endTrim);
                    }
                }
            }
            return (dictNew, matchedNew);
        }
    }

    /// <summary>
    /// BUSCO miniprot pipeline classification (<c>hmmer.py</c> <c>process_output</c> on the per-BUSCO domain tables, <c>GenomeAnalysisEukaryotes.validate_output</c>
    /// (exon-level overlap resolution between different BUSCOs and trimming), <c>filter</c>, and the miniprot branch of <c>consolidate_busco_lists</c>: of several
    /// complete copies those without internal stop are preferred, and the summary statistics of <c>_get_stop_codon_percent_and_avg_identity</c>).
    /// </summary>
    /// <param name="genes">The genes of <see cref="PredictBuscoMiniprotGenes"/> (BUSCO's <c>gene_details</c>).</param>
    /// <param name="perProfileRows">Domain rows per BUSCO id in <c>hmmsearch</c> output (<c>&lt;busco&gt;.out</c>) order; target names are the gene ids.</param>
    /// <param name="cutoffs">Score and length cut-offs per profile.</param>
    /// <param name="allProfileIds">All BUSCO ids of the lineage.</param>
    /// <param name="datasetVersion">Length rule.</param>
    public static BuscoGenomeReport ClassifyBuscoGenomeRows(
        IReadOnlyList<BuscoMiniprotGene> genes, IReadOnlyList<(string Id, IReadOnlyList<HmmerDomainRow> Rows)> perProfileRows,
        IReadOnlyDictionary<string, BuscoProfileCutoff> cutoffs, IReadOnlyList<string> allProfileIds, BuscoDatasetVersion datasetVersion = BuscoDatasetVersion.Odb10)
    {
        ArgumentNullException.ThrowIfNull(genes);
        ArgumentNullException.ThrowIfNull(perProfileRows);
        ArgumentNullException.ThrowIfNull(cutoffs);
        ArgumentNullException.ThrowIfNull(allProfileIds);
        var st = new BuscoState();
        // hmmer_results_files = sorted(os.listdir(results_dir)): the files are named <busco id>.out
        foreach (var (id, rows) in perProfileRows.OrderBy(p => p.Id + ".out", StringComparer.Ordinal))
        {
            var cut = cutoffs[id];
            st.Add(id, SortMatches(ParseHmmerRows(rows, cut, proteinsMode: false), cut, datasetVersion));
        }
        var runner = new BuscoGenomeRunner(st);
        foreach (var g in genes)
            runner.GeneDetails[g.GeneId] = new GeneDetail
            {
                ContigId = g.ContigId, ContigStart = g.ContigStart, ContigEnd = g.ContigEnd, Strand = g.Strand, Exons = g.Exons.ToList(),
                Protein = g.Protein, StopCodonCount = g.StopCodonCount, Identity = g.Identity, RunNumber = 1,
            };
        runner.ValidateOutput();
        st.RemoveDuplicates();
        BuscoState.RemoveLowScoring(st.Complete, st.MatchedComplete);
        BuscoState.RemoveLowScoring(st.VeryLarge, st.MatchedVeryLarge);
        BuscoState.RemoveLowScoring(st.Fragment, st.MatchedFragment);

        bool HasInternalStop(IEnumerable<BuscoMatch> details)
            => details.Any(m => runner.GeneDetails.TryGetValue(m.RefGeneId, out var d) && d.StopCodonCount > 0);

        var single = new OrderedDictionary<string, OrderedDictionary<string, List<BuscoMatch>>>(StringComparer.Ordinal);
        var multi = new OrderedDictionary<string, OrderedDictionary<string, List<BuscoMatch>>>(StringComparer.Ordinal);
        var fragmented = new OrderedDictionary<string, OrderedDictionary<string, List<BuscoMatch>>>(StringComparer.Ordinal);
        foreach (var dict in new[] { st.Complete, st.VeryLarge })
            foreach (var (busco, geneMatches) in dict)
            {
                if (geneMatches.Count == 1) { single[busco] = geneMatches; continue; }
                var noStop = new OrderedDictionary<string, List<BuscoMatch>>(StringComparer.Ordinal);
                foreach (var (gid, md) in geneMatches)
                    if (!HasInternalStop(md)) noStop[gid] = md;
                if (noStop.Count == 1) single[busco] = noStop;
                else if (noStop.Count > 1) multi[busco] = noStop;
                else multi[busco] = geneMatches;
            }
        foreach (var (busco, geneMatches) in st.Fragment)
        {
            if (geneMatches.Count > 1)
            {
                var best = geneMatches.SelectMany(g => g.Value.Select(m => (Gene: g.Key, m.BitScore))).MaxBy(x => x.BitScore);
                fragmented[busco] = new OrderedDictionary<string, List<BuscoMatch>>(StringComparer.Ordinal) { [best.Gene] = geneMatches[best.Gene] };
            }
            else fragmented[busco] = geneMatches;
        }

        var calls = new List<ProfileBuscoCall>();
        int s = 0, d2 = 0, f = 0, missing = 0;
        foreach (string id in allProfileIds)
        {
            ProfileBuscoCall call;
            if (single.TryGetValue(id, out var sg)) { call = MakeCall(id, BuscoProfileClass.Single, sg); s++; }
            else if (multi.TryGetValue(id, out var mg)) { call = MakeCall(id, BuscoProfileClass.Duplicated, mg); d2++; }
            else if (fragmented.TryGetValue(id, out var fg)) { call = MakeCall(id, BuscoProfileClass.Fragmented, fg); f++; }
            else { call = new ProfileBuscoCall(id, BuscoProfileClass.Missing, [], double.NaN); missing++; }
            calls.Add(call);
        }
        int n = allProfileIds.Count, complete = s + d2;
        var summary = n == 0 ? new CompletenessResult(0, 0, 0, 0, 0, 0, 0, 0)
            : new CompletenessResult(n, complete, s, d2, f, missing, complete / (double)n * 100, d2 / (double)n * 100);

        // _get_stop_codon_percent_and_avg_identity
        int stopCount = 0;
        var identities = new List<double>();
        foreach (var (_, matches) in single)
            foreach (var (_, md) in matches)
            {
                var gd = runner.GeneDetails[md[0].RefGeneId];
                identities.Add(gd.Identity);
                if (gd.StopCodonCount > 0) stopCount++;
            }
        foreach (var (_, matches) in multi)
        {
            foreach (var (_, md) in matches)
            {
                var gd = runner.GeneDetails[md[0].RefGeneId];
                identities.Add(gd.Identity);
                if (gd.StopCodonCount > 0) { stopCount++; break; } // BUSCO counts the BUSCO once and stops inspecting its copies (also for the identity list)
            }
        }
        foreach (var (_, matches) in fragmented)
            foreach (var (_, md) in matches)
                identities.Add(runner.GeneDetails[md[0].RefGeneId].Identity);
        double ePercent = stopCount > 0 ? Math.Round(100.0 * stopCount / (single.Count + multi.Count), 1, MidpointRounding.ToEven) : 0;
        double? avg = identities.Count > 0 ? Math.Round(identities.Sum() / identities.Count, 2, MidpointRounding.ToEven) : null;
        return new BuscoGenomeReport(summary, calls, genes, ePercent, avg);

        static ProfileBuscoCall MakeCall(string id, BuscoProfileClass cls, OrderedDictionary<string, List<BuscoMatch>> genes)
            => new(id, cls, genes.Keys.ToList(), genes.Values.SelectMany(l => l).Max(m => m.BitScore));
    }
}
