using System.Globalization;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Metagenomics;

/// <summary>
/// StxTyper 1.0.45 (github.com/ncbi/stxtyper, <c>stxtyper.cpp</c>), the Shiga-toxin typing that <c>amrfinder --organism Escherichia --plus</c>
/// runs on nucleotide input (<c>stxtyper -n dna --amrfinder --print_node</c>): the <c>stx.prot</c> references are searched with
/// <c>tblastn -evalue 1e-10 -word_size 5 -gapextend 2 -db_gencode 11 -dbsize 10000 -comp_based_stats 0 -seg no -max_target_seqs 10000</c>,
/// the HSPs of a reference are merged to find frameshifts, the Pareto-best HSPs of each stx class and subunit are paired into operons
/// (same class, strong, weak complete, weak non-complete), and the operons and single-subunit hits are de-redundified and reported
/// in the AMRFinderPlus columns.
/// </summary>
public static partial class MetagenomicsAnalyzer
{
    private const int StxIntergenicMax = 36;          // bp: the largest intergenic region of the reference set + 2
    private const int StxSlack = 30;                  // bp
    private const double StxIdentityMin = 0.8;        // PD-5192
    private const int StxGenCode = 11;
    private const int StxMinDomain = 3 * 20;          // bp, the shortest domain
    private const string StxPrefix = "stx";

    private static readonly Dictionary<string, double> StxClassIdentity = new(StringComparer.Ordinal)
    {
        ["1a"] = 0.983, ["1c"] = 0.983, ["1d"] = 0.983, ["1e"] = 0.983,
        ["2"] = 0.98, ["2b"] = 0.98, ["2e"] = 0.98, ["2f"] = 0.98, ["2g"] = 0.98, ["2h"] = 0.98, ["2i"] = 0.98, ["2j"] = 0.98,
        ["2k"] = 0.985, ["2l"] = 0.985, ["2m"] = 0.98, ["2n"] = 0.98, ["2o"] = 0.98,
    };

    private sealed class StxAlignment
    {
        public required AmrHsp Hsp;
        public required string QueryId;     // accession of the reference
        public required string TargetId;
        public required string StxType;     // e.g. "2a"
        public required string StxClass;    // "2" for 2a, 2c and 2d
        public required char Subunit;       // 'A' or 'B'
        public bool Reported;

        public string GeneSymbol => StxPrefix + Subunit + StxType;
        public double RelIdentity => Hsp.RelIdentity;
        public double QRelCoverage => Hsp.QRelCoverage;
        public int Strand => Hsp.Strand;
        public int Start => Hsp.SStart;
        public int Stop => Hsp.SStop;
        public bool QComplete => Hsp.QStop - Hsp.QStart == Hsp.QLen && Hsp.CComplete != false;
        public bool Perfect => QComplete && Hsp.Disruptions.Count == 0;
        public bool CExtended => Hsp.QStart == 0 && Hsp.CComplete == false;
        public int Sx => Hsp.SSeq.Count(c => c is 'X' or 'B' or 'Z' or 'J' or 'U' or 'O');
        public bool HasFrameshift => Hsp.Disruptions.Any(d => d.Type == AmrDisruptionType.Frameshift);

        // Hsp::sTruncated
        public bool STruncated
        {
            get
            {
                int a2s = Hsp.A2S;
                return (Hsp.SStart < a2s && ((Hsp.Strand == 1 && Hsp.QStart > 0) || (Hsp.Strand == -1 && Hsp.QStop < Hsp.QLen)))
                    || (Hsp.SLen - Hsp.SStop < a2s && ((Hsp.Strand == 1 && Hsp.QStop < Hsp.QLen) || (Hsp.Strand == -1 && Hsp.QStart > 0)));
            }
        }

        public bool OtherTruncated
        {
            get
            {
                const int missedMax = StxIntergenicMax + StxMinDomain;
                return ((Strand == 1) == (Subunit == 'B') && Start <= missedMax)
                    || ((Strand == 1) == (Subunit == 'A') && Hsp.SLen - Stop <= missedMax);
            }
        }

        // Hsp::qMap: the subject residues at the query positions, '-' outside the alignment
        public string QMap(int length)
        {
            var map = new System.Text.StringBuilder().Append('-', Hsp.QStart);
            for (int i = 0; i < Hsp.QSeq.Length; i++)
            {
                if (Hsp.QSeq[i] != '-')
                    map.Append(Hsp.SSeq[i]);
            }

            return map.Append('-', Math.Max(length - Hsp.QStop, 0)).ToString();
        }

        // Hsp::qBetterEq: this covers other and is more identical
        public bool QBetterEq(StxAlignment other)
        {
            if (!(other.Start >= Start && other.Stop <= Stop))
                return false;
            if (other.RelIdentity != RelIdentity)
                return other.RelIdentity < RelIdentity;
            if (other.Hsp.NIdent != Hsp.NIdent)
                return other.Hsp.NIdent < Hsp.NIdent;
            int c = string.CompareOrdinal(QueryId, other.QueryId);
            return c == 0 || c < 0;
        }

        // Hsp::less: contig, strand, reference accession, subject interval
        public static int HspOrder(StxAlignment a, StxAlignment b)
        {
            int c = Text(a.TargetId, b.TargetId);
            if (c != 0) return c;
            c = a.Strand.CompareTo(b.Strand);
            if (c != 0) return c;
            c = Text(a.QueryId, b.QueryId);
            if (c != 0) return c;
            c = a.Start.CompareTo(b.Start);
            return c != 0 ? c : a.Stop.CompareTo(b.Stop);
        }

        private static int Text(string a, string b) => string.CompareOrdinal(a, b);

        // BlastAlignment::sameClassLess
        public static int SameClassOrder(StxAlignment a, StxAlignment b)
        {
            int c = a.Reported.CompareTo(b.Reported);
            if (c != 0) return c;
            c = Text(a.TargetId, b.TargetId);
            if (c != 0) return c;
            c = a.Strand.CompareTo(b.Strand);
            if (c != 0) return c;
            c = Text(a.StxClass, b.StxClass);
            if (c != 0) return c;
            c = a.Subunit.CompareTo(b.Subunit);
            return c != 0 ? c : a.Start.CompareTo(b.Start);
        }

        // BlastAlignment::less
        public static int Order(StxAlignment a, StxAlignment b)
        {
            int c = Text(a.TargetId, b.TargetId);
            if (c != 0) return c;
            c = a.Strand.CompareTo(b.Strand);
            if (c != 0) return c;
            c = a.Subunit.CompareTo(b.Subunit);
            if (c != 0) return c;
            c = a.Start.CompareTo(b.Start);
            if (c != 0) return c;
            c = b.RelIdentity.CompareTo(a.RelIdentity);
            if (c != 0) return c;
            c = b.QRelCoverage.CompareTo(a.QRelCoverage);
            return c != 0 ? c : Text(a.QueryId, b.QueryId);
        }

        // BlastAlignment::reportLess
        public static int ReportOrder(StxAlignment a, StxAlignment b)
        {
            int c = a.Reported.CompareTo(b.Reported);
            if (c != 0) return c;
            c = Text(a.TargetId, b.TargetId);
            if (c != 0) return c;
            c = a.Strand.CompareTo(b.Strand);
            if (c != 0) return c;
            c = b.RelIdentity.CompareTo(a.RelIdentity);
            if (c != 0) return c;
            c = b.QRelCoverage.CompareTo(a.QRelCoverage);
            if (c != 0) return c;
            c = a.Start.CompareTo(b.Start);
            return c != 0 ? c : Text(a.QueryId, b.QueryId);
        }
    }

    private sealed class StxOperon
    {
        public required StxAlignment Al1;
        public StxAlignment? Al2;

        private StxAlignment A => Al1.Strand == 1 ? Al1 : Al2!;
        private StxAlignment B => Al1.Strand == 1 ? Al2! : Al1;
        private int TargetEnd => Al2?.Stop ?? Al1.Stop;
        private int Nident => Al2 is null ? Al1.Hsp.NIdent : Al1.Hsp.NIdent + Al2.Hsp.NIdent;
        private int Length => Al2 is null ? Al1.Hsp.Length : Al1.Hsp.Length + Al2.Hsp.Length;
        public double RelIdentity => (double)Nident / Length;

        public double RelCoverage
            => (double)((Al1.Hsp.QStop - Al1.Hsp.QStart) + (Al2!.Hsp.QStop - Al2.Hsp.QStart)) / (Al1.Hsp.QLen + Al2.Hsp.QLen);

        public bool Perfect => Al1.Perfect && Al2!.Perfect;
        private int Xs => Al1.Sx + Al2!.Sx;

        // this is inside other (slack)
        private bool InsideEq(StxOperon other, int slack)
            => Al1.Strand == other.Al1.Strand && Al1.Start + slack >= other.Al1.Start && TargetEnd <= other.TargetEnd + slack;

        public bool BetterEq(StxOperon other)
        {
            if (Al1.TargetId != other.Al1.TargetId)
                return false;
            if (!other.InsideEq(this, 3 * StxSlack))
                return false;
            return RelIdentity >= other.RelIdentity;
        }

        // Operon::operator<
        public static int Order(StxOperon x, StxOperon y)
        {
            int c = string.CompareOrdinal(x.Al1.TargetId, y.Al1.TargetId);
            if (c != 0) return c;
            c = y.RelIdentity.CompareTo(x.RelIdentity);
            if (c != 0) return c;
            c = y.RelCoverage.CompareTo(x.RelCoverage);
            if (c != 0) return c;
            c = string.CompareOrdinal(x.Al1.QueryId, y.Al1.QueryId);
            return c != 0 ? c : string.CompareOrdinal(x.Al2!.QueryId, y.Al2!.QueryId);
        }

        // Operon::reportLess
        public static int ReportOrder(StxOperon x, StxOperon y)
        {
            int c = string.CompareOrdinal(x.Al1.TargetId, y.Al1.TargetId);
            if (c != 0) return c;
            c = x.Al1.Start.CompareTo(y.Al1.Start);
            if (c != 0) return c;
            c = x.Al1.Stop.CompareTo(y.Al1.Stop);
            if (c != 0) return c;
            c = y.Al1.Strand.CompareTo(x.Al1.Strand);
            if (c != 0) return c;
            c = (x.Al2 is not null).CompareTo(y.Al2 is not null);
            if (c != 0) return c;
            c = string.CompareOrdinal(x.Al1.QueryId, y.Al1.QueryId);
            return c != 0 ? c : string.CompareOrdinal(x.Al2?.QueryId ?? string.Empty, y.Al2?.QueryId ?? string.Empty);
        }

        private string StxType()
        {
            var a1 = Al1;
            var a2 = Al2!;
            if (a1.StxClass != a2.StxClass)
                return a1.StxClass[0] == a2.StxClass[0] ? a1.StxClass[..1] : string.Empty;
            if (a1.StxClass != "2")
                return a1.StxType;
            string a = A.QMap(319 + 1), b = B.QMap(89 + 1);
            char a312 = At(a, 312), a318 = At(a, 318), b34 = At(b, 34);
            if (a312 is 'F' or 'S' && a318 is 'K' or 'E' && b34 == 'D')
                return "2a";
            if (a312 == 'F' && a318 is 'K' or 'E' && b34 == 'N')
                return "2c";
            if (a312 == 'S' && a318 == 'E' && b34 == 'N')
                return "2d";
            return "2";
        }

        private static char At(string s, int i) => i < s.Length ? s[i] : '-';

        /// <summary>Operon::saveTsvOut (amrfinder format, not verbose).</summary>
        public AmrFinderHit Row()
        {
            if (Al2 is null)
                return SingleRow();
            string stxType = StxType();
            const string standard = "COMPLETE";
            bool novel = Al1.StxClass != Al2.StxClass || RelIdentity < StxClassIdentity[Al1.StxClass] || stxType.Length <= 1;
            string quality;
            if (Al1.HasFrameshift || Al2.HasFrameshift)
                quality = "FRAMESHIFT";
            else if (Al1.Hsp.SInternalStop || Al2.Hsp.SInternalStop)
                quality = "INTERNAL_STOP";
            else if (Al1.STruncated || Al2.STruncated)
                quality = "PARTIAL_CONTIG_END";
            else if (Al1.CExtended || Al2.CExtended)
                quality = "EXTENDED";
            else if (!Al1.QComplete || !Al2.QComplete)
                quality = "PARTIAL";
            else if (!novel)
                quality = standard;
            else
                quality = Xs > 0 ? "AMBIGUOUS" : standard + "_NOVEL";
            if (quality != standard && stxType.Length == 2)
                stxType = stxType[..1];
            string reported = StxPrefix + stxType;
            string genesymbol = Al1.StxType == Al2.StxType ? StxPrefix + Al1.StxType : reported;
            string subclass = reported.ToUpperInvariant();
            return new AmrFinderHit
            {
                ContigId = Al1.TargetId,
                Start = Al1.Start + 1,
                Stop = Al2.Stop,
                Strand = Al1.Strand == 1 ? '+' : '-',
                ElementSymbol = reported + "_operon",
                ElementName = StxElementName(reported, quality),
                Scope = "plus",
                Type = "VIRULENCE",
                Subtype = "STX_TYPE",
                Class = subclass[..Math.Min(4, subclass.Length)],
                Subclass = subclass,
                Method = quality,
                TargetLength = Al2.Stop - Al1.Start,
                Identity = RelIdentity * 100.0,
                AlignmentLength = Al1.Hsp.Length + Al2.Hsp.Length,
                ReferenceAccession = Al1.QueryId + "," + Al2.QueryId,
                ReferenceName = "Shiga toxin " + genesymbol,
                HierarchyNode = Al1.GeneSymbol + "::" + Al2.GeneSymbol,
            };
        }

        private static string SingleQuality(StxAlignment al)
        {
            if (al.HasFrameshift)
                return "FRAMESHIFT";
            if (al.Hsp.SInternalStop)
                return "INTERNAL_STOP";
            if (al.STruncated || al.OtherTruncated)
                return "PARTIAL_CONTIG_END";
            return al.CExtended ? "EXTENDED" : "PARTIAL";
        }

        private AmrFinderHit SingleRow()
        {
            var al = Al1;
            string reported = StxPrefix + al.StxType[..1];
            string quality = SingleQuality(al);
            string subclass = reported.ToUpperInvariant();
            return new AmrFinderHit
            {
                ContigId = al.TargetId,
                Start = al.Start + 1,
                Stop = al.Stop,
                Strand = al.Strand == 1 ? '+' : '-',
                ElementSymbol = reported + "_operon",
                ElementName = StxElementName(reported, quality),
                Scope = "plus",
                Type = "VIRULENCE",
                Subtype = "STX_TYPE",
                Class = subclass[..Math.Min(4, subclass.Length)],
                Subclass = subclass,
                Method = quality,
                TargetLength = al.Stop - al.Start,
                Identity = al.RelIdentity * 100.0,
                AlignmentLength = al.Hsp.Length,
                ReferenceAccession = al.QueryId,
                ReferenceName = "Shiga toxin " + StxPrefix + al.StxType + " subunit " + al.Subunit,
                HierarchyNode = al.GeneSymbol,
            };
        }
    }

    private static string StxElementName(string reported, string quality)
    {
        string name = reported + " operon";
        if (quality == "FRAMESHIFT")
            return name + " with frameshift";
        if (quality == "INTERNAL_STOP")
            return name + " with internal stop";
        if (quality.Contains("PARTIAL", StringComparison.Ordinal))
            return "Partial " + name;
        if (quality == "EXTENDED")
            return "Extended " + name;
        return quality.Contains("NOVEL", StringComparison.Ordinal) ? "Novel " + name : name;
    }

    /// <summary>
    /// StxTyper on its own: the Shiga-toxin operons and subunits of the contigs as AMRFinderPlus rows, the rows that
    /// <c>amrfinder --organism Escherichia --plus</c> adds for nucleotide input.
    /// </summary>
    /// <param name="contigs">Nucleotide sequences (<c>stxtyper -n</c>).</param>
    /// <param name="stxProteinFasta">Content of <c>stx.prot</c>.</param>
    /// <exception cref="ArgumentNullException">If an argument is null.</exception>
    /// <exception cref="ArgumentException">If the references are empty or malformed.</exception>
    public static IReadOnlyList<AmrFinderHit> FindStxTyperHits(IReadOnlyList<(string Id, string Sequence)> contigs, string stxProteinFasta)
    {
        ArgumentNullException.ThrowIfNull(contigs);
        ArgumentNullException.ThrowIfNull(stxProteinFasta);
        CheckIdentifiers(contigs, nameof(contigs));
        return FindStxTyperRows(contigs, [.. ReadAmrFasta(stxProteinFasta)]);
    }

    /// <summary>
    /// <c>stxtyper -n &lt;contigs&gt; --amrfinder --print_node</c>: the Shiga-toxin operons and subunits of the contigs as AMRFinderPlus rows.
    /// </summary>
    /// <param name="contigs">Nucleotide sequences.</param>
    /// <param name="references">The <c>stx.prot</c> proteins (<see cref="AmrOrganismData.StxProteins"/>).</param>
    /// <exception cref="ArgumentException">If no references are given or an id is not <c>accession|stx{A|B}&lt;type&gt;|subclass</c>.</exception>
    private static List<AmrFinderHit> FindStxTyperRows(IReadOnlyList<(string Id, string Sequence)> contigs,
        IReadOnlyList<(string Id, string Sequence)> references)
    {
        if (references.Count == 0)
            throw new ArgumentException("StxTyper (Escherichia with Plus) needs its reference proteins, stx.prot.", nameof(references));
        foreach (var (id, _) in references)
        {
            var parts = id.Split('|');
            if (parts.Length != 3 || parts[1].Length != 6 || !parts[1].StartsWith(StxPrefix, StringComparison.Ordinal))
                throw new ArgumentException($"Bad StxTyper reference '{id}'.", nameof(references));
        }

        var hits = BlastTranslatedSearch.Search([.. references.Select(r => r.Sequence)], [.. contigs.Select(c => c.Sequence)],
            new BlastTranslatedSearch.Options
            {
                MaxEValue = 1e-10,
                EffectiveDatabaseLength = AmrBlastDatabaseSize,
                MaxTargetSequences = AmrBlastMaxTargets,
                GapExtend = 2,
                GeneticCodeTable = StxGenCode,
            });
        var alignments = hits.Select(h => new AmrAlignment(references[h.QueryIndex].Id, contigs[h.SubjectIndex].Id, h.QueryStart + 1,
            h.QueryEnd + 1, references[h.QueryIndex].Sequence.Length, h.SubjectStart, h.SubjectEnd,
            contigs[h.SubjectIndex].Sequence.Length, h.AlignedQuery, h.AlignedSubject));
        return ClassifyStx(alignments);
    }

    private static StxAlignment CreateStxAlignment(AmrAlignment alignment, AmrHsp hsp)
    {
        var parts = alignment.ReferenceId.Split('|');
        if (parts.Length != 3 || parts[1].Length != 6 || !parts[1].StartsWith(StxPrefix, StringComparison.Ordinal))
            throw new ArgumentException($"Bad StxTyper reference '{alignment.ReferenceId}'.");
        char subunit = parts[1][3];
        string type = parts[1][4..];
        if (subunit is not ('A' or 'B'))
            throw new ArgumentException($"Bad StxTyper reference '{alignment.ReferenceId}'.");
        string stxClass = type is "2a" or "2c" or "2d" ? "2" : type;
        if (!StxClassIdentity.ContainsKey(stxClass))
            throw new ArgumentException($"Unknown stx class of '{alignment.ReferenceId}'.");
        return new StxAlignment
        {
            Hsp = hsp, QueryId = parts[0], TargetId = alignment.TargetId, StxType = type, StxClass = stxClass, Subunit = subunit,
        };
    }

    // The part of StxTyper after the BLAST run.
    private static List<AmrFinderHit> ClassifyStx(IEnumerable<AmrAlignment> alignments)
    {
        var all = new List<StxAlignment>();
        foreach (var a in alignments)
        {
            var hsp = CreateAmrHsp(a, sProt: false);
            all.Add(CreateStxAlignment(a, hsp));
        }

        // frame shifts: HSPs of one (contig, strand, reference) are merged
        StxSort(all, StxAlignment.HspOrder);
        var groups = new List<List<StxAlignment>>();
        foreach (var al in all)
        {
            if (groups.Count > 0 && groups[^1][0].TargetId == al.TargetId && groups[^1][0].Strand == al.Strand
                && groups[^1][0].QueryId == al.QueryId)
                groups[^1].Add(al);
            else
                groups.Add([al]);
        }

        foreach (var group in groups)
            all.AddRange(StxProcessDisruptions(group));

        // Pareto-best HSPs per (contig, strand, class, subunit)
        StxSort(all, StxAlignment.SameClassOrder);
        StxPareto(all, (x, y) => x.TargetId == y.TargetId && x.Strand == y.Strand && x.StxClass == y.StxClass && x.Subunit == y.Subunit);

        var good = all.Where(a => !a.Reported).ToList();
        var operons = new List<StxOperon>();
        StxOperons(good, operons, sameClass: true, strong: true);
        StxSort(good, StxAlignment.Order);
        StxOperons(good, operons, sameClass: false, strong: true);
        StxOperons(good, operons, sameClass: false, strong: null);
        StxOperons(good, operons, sameClass: false, strong: false);

        var goodOperons = new List<StxOperon>();
        StxSort(operons, StxOperon.Order);
        foreach (var op in operons)
        {
            if (op.RelIdentity < StxIdentityMin)
                continue;
            if (!goodOperons.Any(g => g.BetterEq(op)))
                goodOperons.Add(op);
        }

        // de-redundify the single-subunit operons
        StxPareto(good, (x, y) => x.TargetId == y.TargetId && x.Strand == y.Strand && x.Subunit == y.Subunit);
        StxSort(good, StxAlignment.ReportOrder);
        foreach (var al in good)
        {
            if (al.Reported || al.RelIdentity < StxIdentityMin)
                continue;
            var op = new StxOperon { Al1 = al };
            if (!goodOperons.Any(g => g.BetterEq(op)))
                goodOperons.Add(op);
        }

        StxSort(goodOperons, StxOperon.ReportOrder);
        return [.. goodOperons.Select(o => o.Row())];
    }

    private static void StxSort<T>(List<T> list, Comparison<T> comparison)
    {
        var sorted = list.Order(Comparer<T>.Create(comparison)).ToList();
        list.Clear();
        list.AddRange(sorted);
    }

    // processDisruptions of stxtyper.cpp: merged HSPs replace the originals when the merge found a disruption.
    private static List<StxAlignment> StxProcessDisruptions(List<StxAlignment> group)
    {
        var result = new List<StxAlignment>();
        var owner = new Dictionary<AmrHsp, StxAlignment>(ReferenceEqualityComparer.Instance);
        foreach (var a in group)
            owner[a.Hsp] = a;
        bool disrupted = false;
        foreach (var (hsp, origin) in MergeAmrHsps([.. group.Select(a => a.Hsp)], stxTyper: true))
        {
            var source = owner[origin];
            result.Add(new StxAlignment
            {
                Hsp = hsp, QueryId = source.QueryId, TargetId = source.TargetId, StxType = source.StxType, StxClass = source.StxClass,
                Subunit = source.Subunit,
            });
            disrupted |= hsp.Disruptions.Count > 0;
        }

        if (!disrupted)
            return [];
        foreach (var a in group)
            a.Reported = true;
        return result;
    }

    // paretoBest over the runs of equal key (the key does not include the reported flag, as in the reference)
    private static void StxPareto(List<StxAlignment> list, Func<StxAlignment, StxAlignment, bool> sameKey)
    {
        int start = 0;
        for (int i = 0; i < list.Count; i++)
        {
            if (!sameKey(list[start], list[i]))
            {
                StxParetoRange(list, start, i);
                start = i;
            }
        }

        StxParetoRange(list, start, list.Count);
    }

    private static void StxParetoRange(List<StxAlignment> list, int start, int end)
    {
        for (int i = start; i < end; i++)
        {
            if (list[i].Reported)
                continue;
            for (int j = start; j < end; j++)
            {
                if (i != j && list[j].QBetterEq(list[i]) && !list[i].QBetterEq(list[j]))
                {
                    list[i].Reported = true;
                    break;
                }
            }
        }
    }

    // goodBlasts2operons; strong: true = identity of each subunit class, null = perfect (weak complete), false = any
    private static void StxOperons(List<StxAlignment> good, List<StxOperon> operons, bool sameClass, bool? strong)
    {
        int start = 0;
        for (int i = 0; i < good.Count; i++)
        {
            var b = good[i];
            if (b.Reported || b.Subunit != 'B')
                continue;
            while (start < i && !(good[start].TargetId == b.TargetId && good[start].Strand == b.Strand
                && (!sameClass || good[start].StxClass == b.StxClass)))
                start++;
            for (int j = start; j < i; j++)
            {
                var a = good[j];
                if (a.Reported)
                    continue;
                if (a.Subunit == b.Subunit)
                    break;
                var al1 = a;
                var al2 = b;
                if (al1.Strand == -1)
                    (al1, al2) = (al2, al1);
                if (al1.Stop > al2.Start || al2.Start - al1.Stop > StxIntergenicMax * (strong == false ? 2 : 1))
                    continue;
                var op = new StxOperon { Al1 = al1, Al2 = al2 };
                bool accept = strong switch
                {
                    true => op.RelIdentity >= StxClassIdentity[op.Al1.StxClass] && op.RelIdentity >= StxClassIdentity[op.Al2!.StxClass],
                    null => op.Perfect,
                    _ => true,
                };
                if (accept)
                    operons.Add(op);
            }
        }

        foreach (var al in good)
        {
            if (al.Reported)
                continue;
            foreach (var op in operons)
            {
                if (al.TargetId == op.Al1.TargetId && al.Start + StxSlack >= op.Al1.Start && al.Stop <= op.Al2!.Stop + StxSlack
                    && al.Strand == op.Al1.Strand)
                {
                    al.Reported = true;
                    break;
                }
            }
        }
    }
}
