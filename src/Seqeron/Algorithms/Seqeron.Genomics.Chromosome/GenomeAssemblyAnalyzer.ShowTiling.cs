using System.Globalization;
using System.Text;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Chromosome;

// MUMmer show-tiling (src/tigr/show-tiling.cc: parseDelta, tileContigs, longestConsistentSubset, placeContig, linkContigs, printTilingPath,
// printTilingAlignments, printTilingXML, printAlignment, outputContigs, outputUnusable, outputPseudoMolecule, getSubset*Coverage,
// getSubsetIdentity). Sources opened as text (raw.githubusercontent.com, mummer4/mummer tag v4.0.1, nothing built or run); the behaviour was fitted and
// verified against the real 3.23 binary (apt `mummer`) on the frozen corpora mummer_r19c_tiling_real_oracle / mummer_r19c_promertools_real_oracle.
public static partial class GenomeAssemblyAnalyzer
{
    #region show-tiling

    /// <summary><c>show-tiling</c> options (<c>getopt "achg:i:l:p:Rt:u:v:V:x"</c>); a null threshold takes the default of the delta data type (nucmer / promer).</summary>
    public sealed record ShowTilingOptions
    {
        /// <summary><c>-a</c>: print the tab-delimited alignment regions of the tiled contigs instead of the tiling path.</summary>
        public bool PrintAlignments { get; init; }
        /// <summary><c>-c</c>: the references are circular, tiled contigs may span the origin.</summary>
        public bool Circular { get; init; }
        /// <summary><c>-x</c>: print the XML contig-linking information instead of the tiling path (lower priority than <see cref="PrintAlignments"/>).</summary>
        public bool PrintXml { get; init; }
        /// <summary><c>-g</c>: maximum gap between clustered alignments, -1 = infinity (nucmer default 1000, promer -1).</summary>
        public long? MaxGap { get; init; }
        /// <summary><c>-i</c>: minimum percent identity to tile [0, 100] (nucmer 90, promer 55).</summary>
        public double? MinIdentity { get; init; }
        /// <summary><c>-l</c>: minimum contig length to report, ≥ -1 (default 1; shorter contigs are ignored).</summary>
        public long MinContigLength { get; init; } = 1;
        /// <summary><c>-v</c>: minimum contig coverage to tile [0, 100] (nucmer 95 = sum of the alignments, promer 50 = extent of the syntenic region).</summary>
        public double? MinCoverage { get; init; }
        /// <summary><c>-V</c>: minimum coverage difference that makes one cluster better than another [0, 100] (nucmer 10, promer 30).</summary>
        public double? MinCoverageDifference { get; init; }
        /// <summary>
        /// <c>-R</c> (implies <c>-V 0</c>): place a repetitive contig in a randomly chosen one of its copy locations. The binary draws with <c>rand()</c> seeded by
        /// <c>srand(time(NULL))</c>; the glibc generator is reproduced (the same generator as the <c>-g</c> tie break of show-coords), so a given seed (the time in seconds) gives the output of the binary
        /// started at that second. Null = no random placement.
        /// </summary>
        public uint? RandomSeed { get; init; }
        /// <summary>Time printed as <c>DATE</c> of the <c>-x</c> output (<c>ctime</c> layout); null = the current local time.</summary>
        public DateTime? XmlDate { get; init; }
        /// <summary>Program arguments printed as <c>PARAMETERS</c> of the <c>-x</c> output (<c>argv</c> joined by blanks, program name included); null = reconstructed from the options.</summary>
        public string? CommandLine { get; init; }
    }

    /// <summary>One line of the tiling path (<c>printTilingPath</c>).</summary>
    /// <param name="Reference">Reference id.</param>
    /// <param name="ReferenceLength">Reference length.</param>
    /// <param name="Query">Contig id.</param>
    /// <param name="Start">Start of the whole contig on the reference (can be &lt; 1).</param>
    /// <param name="End">End of the whole contig (can exceed the reference length).</param>
    /// <param name="Gap">Distance to the next contig (negative = overlap); for the last contig the distance to the reference end.</param>
    /// <param name="Length">Contig length.</param>
    /// <param name="Coverage">Percent of the contig covered by its tiled alignments (float).</param>
    /// <param name="Identity">Length-weighted percent identity of the tiled alignments (float).</param>
    /// <param name="Orientation"><c>+</c> or <c>-</c>.</param>
    public sealed record ShowTilingTile(string Reference, long ReferenceLength, string Query, long Start, long End, long Gap, long Length, float Coverage, float Identity, char Orientation);

    /// <summary>Output of <see cref="ShowTiling(DeltaFile, IEnumerable{ValueTuple{string, string}}?, ShowTilingOptions?)"/>.</summary>
    /// <param name="Text">stdout (tiling path, <c>-a</c> alignments or <c>-x</c> XML).</param>
    /// <param name="ContigList">Content of the <c>-t</c> file (TIGR contig list).</param>
    /// <param name="Unusable">Content of the <c>-u</c> file (alignments of the contigs that were not tiled).</param>
    /// <param name="PseudoMolecule">Content of the <c>-p</c> file; null when no query sequences were given.</param>
    /// <param name="Tiles">The placed contigs in output order.</param>
    public sealed record ShowTilingResult(string Text, string ContigList, string Unusable, string? PseudoMolecule, IReadOnlyList<ShowTilingTile> Tiles);

    private const int StUnusable = -2, StIgnore = -1, StUnused = 0, StUsed = 1;
    private const float StRepeatPidyDiff = 0.25f;

    private sealed class StAlign
    {
        public float Idy;
        public char DirQ;
        public long SQ, EQ, SR, ER;
        public string IdR = "";
        public long SeqLenR;
        public bool IsTiled;
    }

    private sealed class StContig
    {
        public string IdQ = "";
        public long SeqLenQ;
        public List<StAlign> Aligns = [];
        public int TileLevel;
        public char DirQ = '*';
        public string IdR = "";
        public long SeqLenR, StartR, EndR, LoTrim, HiTrim;
        public int LinksTo;
        public bool IsLinkHead;
        public char[]? SeqQ;
    }

    private static float StPercent(long part, long whole) => (float)((double)((float)part / (float)whole) * 100.0);

    private static float StAlignmentCoverage(StAlign a, long seqLenQ) => StPercent(a.EQ - a.SQ + 1, seqLenQ);

    private static float StSubsetCoverage(List<StAlign> al, int begin, int end, long seqLenQ)
    {
        long cov = 0;
        StAlign? pre = null;
        for (int i = begin; i < end; i++)
        {
            var a = al[i];
            if (!a.IsTiled) continue;
            if (pre is null)
                cov += a.EQ - a.SQ + 1;
            else
            {
                long olap = pre.EQ - a.SQ + 1;
                olap = olap > 0 ? olap : 0;
                cov += a.EQ - a.SQ + 1 - olap;
            }

            pre = a;
        }

        return StPercent(cov, seqLenQ);
    }

    private static float StSubsetSyntenyCoverage(List<StAlign> al, int begin, int end, long seqLenQ)
    {
        long low = long.MaxValue, high = -long.MaxValue;
        for (int i = begin; i < end; i++)
            if (al[i].IsTiled)
            {
                if (al[i].SQ < low) low = al[i].SQ;
                if (al[i].EQ > high) high = al[i].EQ;
            }

        return StPercent(high - low + 1, seqLenQ);
    }

    private static float StSubsetIdentity(List<StAlign> al, int begin, int end)
    {
        long n = 0;
        float tot = 0;
        for (int i = begin; i < end; i++)
        {
            if (!al[i].IsTiled) continue;
            long len = al[i].EQ - al[i].SQ + 1;
            n += len;
            tot += al[i].Idy * (float)len;
        }

        return tot / (float)n;
    }

    /// <summary>
    /// <c>show-tiling</c>: predicts the tiling path of the contigs (queries) of a delta file on the references: the alignments of a contig are clustered per
    /// reference (<c>longestConsistentSubset</c>, a dynamic programme over the alignments of one strand with the <c>-g</c> gap rule), the reference with the
    /// best clustered coverage (and identity) wins when it passes <c>-v</c> / <c>-V</c> / <c>-i</c>, the contig is placed so that its whole extent is projected on
    /// the reference, overlapping tiles are resolved by <c>linkContigs</c>, and the path, the alignments (<c>-a</c>) or the XML (<c>-x</c>) is printed. The
    /// <c>-t</c> / <c>-u</c> / <c>-p</c> file contents are returned as well (the pseudo molecule when <paramref name="query"/> is given).
    /// </summary>
    /// <param name="delta">Parsed nucmer or promer delta file.</param>
    /// <param name="query">Query contigs (header, sequence) for the pseudo molecule; null = not requested.</param>
    /// <param name="options">Switches.</param>
    /// <returns>The outputs.</returns>
    /// <exception cref="ArgumentException">A percentage outside [0, 100] or a size below -1 (the binary exits with these <c>ERROR</c> messages), or a tiled contig missing from <paramref name="query"/>.</exception>
    public static ShowTilingResult ShowTiling(DeltaFile delta, IEnumerable<(string Id, string Sequence)>? query = null, ShowTilingOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(delta);
        var o = options ?? new ShowTilingOptions();
        bool promer = delta.IsPromer;
        bool circular = o.Circular;
        var random = o.RandomSeed is uint seed ? new GlibcRandom(seed) : null;

        long maxGap = o.MaxGap ?? (promer ? -1 : 1000);
        float minPidy = (float)(o.MinIdentity ?? (promer ? 55.0 : 90.0));
        float minCoverage = (float)(o.MinCoverage ?? (promer ? 50.0 : 95.0));
        float minCoverageDiff = (float)(o.MinCoverageDifference ?? (promer ? 30.0 : 10.0));
        if (random is not null) minCoverageDiff = 0f;
        if (random is not null && o.MinCoverageDifference is double vd && (vd < 0.0 || vd > 100.0))
            throw new ArgumentException("Percentages must be within the range [0.0, 100.0]");
        if ((o.MinIdentity ?? 0) < 0.0 || (o.MinIdentity ?? 0) > 100.0 || (o.MinCoverage ?? 0) < 0.0 || (o.MinCoverage ?? 0) > 100.0
            || (o.MinCoverageDifference ?? 0) < 0.0 || (o.MinCoverageDifference ?? 0) > 100.0)
            throw new ArgumentException("Percentages must be within the range [0.0, 100.0]");
        if (o.MinContigLength < -1 || maxGap < -1)
            throw new ArgumentException("Size values must be within the range [-1, oo]");

        // parseDelta: a new contig starts whenever the query id differs from that of the previous record
        var contigs = new List<StContig>();
        string curIdQ = "";
        foreach (var rec in delta.Records)
        {
            if (!string.Equals(curIdQ, rec.Query, StringComparison.Ordinal))
            {
                curIdQ = rec.Query;
                contigs.Add(new StContig { IdQ = rec.Query, SeqLenQ = rec.QueryLength, TileLevel = rec.QueryLength < o.MinContigLength ? StIgnore : StUnused });
            }

            var last = contigs[^1];
            foreach (var al in rec.Alignments)
            {
                long sR = al.ReferenceStart, eR = al.ReferenceEnd, sQ = al.QueryStart, eQ = al.QueryEnd;
                char dir = (sR <= eR && sQ <= eQ) || (sR > eR && sQ > eQ) ? '+' : '-';
                if (sR > eR) (sR, eR) = (eR, sR);
                if (sQ > eQ) (sQ, eQ) = (eQ, sQ);
                if (dir == '-')
                {
                    long t = sQ;
                    sQ = rec.QueryLength - eQ + 1;
                    eQ = rec.QueryLength - t + 1;
                }

                last.Aligns.Add(new StAlign { SR = sR, ER = eR, SQ = sQ, EQ = eQ, DirQ = dir, Idy = al.Identity, IdR = rec.Reference, SeqLenR = rec.ReferenceLength });
            }
        }

        foreach (var c in contigs)
            LibstdcxxSort.Sort(c.Aligns, (a, b) => { int cmp = string.CompareOrdinal(a.IdR, b.IdR); return cmp != 0 ? cmp < 0 : a.SQ < b.SQ; });

        // tileContigs
        foreach (var cp in contigs)
        {
            if (cp.TileLevel != StUnused) continue;
            float maxCov = -float.MaxValue, maxxCov = -float.MaxValue, idy = -float.MaxValue;
            float maxCovHang = -float.MaxValue, maxxCovHang = -float.MaxValue, idyHang = -float.MaxValue;
            string idR = "", idRHang = "";
            var al = cp.Aligns;
            int ap = 0;
            while (ap < al.Count)
            {
                int aip = ap + 1;
                while (aip < al.Count && string.Equals(al[ap].IdR, al[aip].IdR, StringComparison.Ordinal)) aip++;
                StLongestConsistentSubset(al, ap, aip, maxGap, circular, random);

                long hang = 0, start = -1, end = -1;
                for (int t = ap; t < aip; t++)
                    if (al[t].IsTiled)
                    {
                        if (al[t].SQ - al[t].SR > 0) hang += al[t].SQ - al[t].SR;
                        start = al[t].SR;
                        break;
                    }

                for (int t = aip - 1; t >= ap; t--)
                    if (al[t].IsTiled)
                    {
                        if (al[t].ER + (cp.SeqLenQ - al[t].EQ) > al[t].SeqLenR)
                            hang += al[t].ER + (cp.SeqLenQ - al[t].EQ) - al[t].SeqLenR;
                        end = al[t].ER;
                        break;
                    }

                float cov = promer ? StSubsetSyntenyCoverage(al, ap, aip, cp.SeqLenQ) : StSubsetCoverage(al, ap, aip, cp.SeqLenQ);
                if (cov >= maxCov)
                {
                    float tmp = StSubsetIdentity(al, ap, aip);
                    if (cov > maxCov || (cov == maxCov && tmp > idy))
                    {
                        idR = al[ap].IdR;
                        maxxCov = maxCov;
                        maxCov = cov;
                        idy = tmp;
                    }
                }
                else if (cov > maxxCov)
                    maxxCov = cov;

                if (!circular)
                {
                    float covHang = promer ? StSubsetSyntenyCoverage(al, ap, aip, cp.SeqLenQ - hang) : StSubsetCoverage(al, ap, aip, cp.SeqLenQ - hang);
                    if (covHang >= maxCovHang)
                    {
                        float tmp = StSubsetIdentity(al, ap, aip);
                        if (covHang > maxCovHang || (covHang == maxCovHang && tmp > idyHang))
                        {
                            idRHang = al[ap].IdR;
                            maxxCovHang = maxCovHang;
                            maxCovHang = covHang;
                            idyHang = tmp;
                        }
                    }
                    else if (covHang > maxxCovHang)
                        maxxCovHang = covHang;
                }

                for (; ap < aip; ap++)
                    if (!al[ap].IsTiled)
                    {
                        if (start <= end && al[ap].SR <= end && al[ap].ER >= start) continue;
                        if (start > end && (al[ap].ER >= start || al[ap].SR <= end)) continue;

                        float c1 = StAlignmentCoverage(al[ap], cp.SeqLenQ);
                        if (c1 > maxxCov) maxxCov = c1;
                        if (!circular)
                        {
                            hang = 0;
                            if (al[ap].SQ - al[ap].SR > 0) hang += al[ap].SQ - al[ap].SR;
                            if (al[ap].ER + (cp.SeqLenQ - al[ap].EQ) > al[ap].SeqLenR)
                                hang += al[ap].ER + (cp.SeqLenQ - al[ap].EQ) - al[ap].SeqLenR;
                            float ch = StAlignmentCoverage(al[ap], cp.SeqLenQ - hang);
                            if (ch > maxxCovHang) maxxCovHang = ch;
                        }
                    }
            }

            if (maxCov - maxxCov >= minCoverageDiff && maxCov >= minCoverage && idy >= minPidy)
            {
                foreach (var a in al)
                    if (a.IsTiled && !string.Equals(a.IdR, idR, StringComparison.Ordinal)) a.IsTiled = false;
                cp.TileLevel = StUsed;
                StPlaceContig(cp, circular);
            }
            else if (!circular && maxCovHang - maxxCovHang >= minCoverageDiff && maxCovHang >= minCoverage && idyHang >= minPidy)
            {
                foreach (var a in al)
                    if (a.IsTiled && !string.Equals(a.IdR, idRHang, StringComparison.Ordinal)) a.IsTiled = false;
                cp.TileLevel = StUsed;
                StPlaceContig(cp, circular);
            }
            else
                cp.TileLevel = StUnusable;
        }

        LibstdcxxSort.Sort(contigs, (a, b) =>
        {
            int cmp = string.CompareOrdinal(a.IdR, b.IdR);
            if (cmp != 0) return cmp < 0;
            if (a.StartR != b.StartR) return a.StartR < b.StartR;
            return a.SeqLenQ > b.SeqLenQ;
        });

        string contigList = StOutputContigs(contigs);
        string unusable = StOutputUnusable(contigs);
        StLinkContigs(contigs, circular);
        string? pseudo = query is null ? null : StOutputPseudoMolecule(contigs, query);

        var tiles = new List<ShowTilingTile>();
        var sb = new StringBuilder();
        int n = contigs.Count;
        foreach (int head in Enumerable.Range(0, n).Where(i => contigs[i].IsLinkHead))
        {
            for (int cp = head; cp != n; cp = contigs[cp].LinksTo == n || contigs[contigs[cp].LinksTo].IsLinkHead ? n : contigs[cp].LinksTo)
            {
                var c = contigs[cp];
                float pcov = StSubsetCoverage(c.Aligns, 0, c.Aligns.Count, c.SeqLenQ);
                float pidy = StSubsetIdentity(c.Aligns, 0, c.Aligns.Count);
                long gap;
                if (c.LinksTo == n)
                    gap = c.SeqLenR - c.EndR;
                else if (contigs[c.LinksTo].IsLinkHead)
                    gap = c.SeqLenR + contigs[c.LinksTo].StartR - c.EndR - 1;
                else
                    gap = contigs[c.LinksTo].StartR - c.EndR - 1;
                tiles.Add(new ShowTilingTile(c.IdR, c.SeqLenR, c.IdQ, c.StartR, c.EndR, gap, c.SeqLenQ, pcov, pidy, c.DirQ));
            }
        }

        var ci = CultureInfo.InvariantCulture;
        if (o.PrintAlignments)
        {
            foreach (var head in Heads(contigs))
                for (int cp = head; cp != n; cp = Next(contigs, cp))
                    foreach (var a in contigs[cp].Aligns)
                        if (a.IsTiled)
                            StPrintAlignment(sb, contigs[cp], a);
        }
        else if (o.PrintXml)
            StPrintXml(sb, contigs, delta, o);
        else
        {
            int ti = 0;
            foreach (var head in Heads(contigs))
            {
                sb.Append('>').Append(contigs[head].IdR).Append(' ').Append(contigs[head].SeqLenR.ToString(ci)).Append(" bases\n");
                for (int cp = head; cp != n; cp = Next(contigs, cp), ti++)
                {
                    var t = tiles[ti];
                    sb.Append(t.Start.ToString(ci)).Append('\t').Append(t.End.ToString(ci)).Append('\t').Append(t.Gap.ToString(ci)).Append('\t').Append(t.Length.ToString(ci)).Append('\t')
                      .Append(CFixed(t.Coverage, 2)).Append('\t').Append(CFixed(t.Identity, 2)).Append('\t').Append(t.Orientation).Append('\t').Append(t.Query).Append('\n');
                }
            }
        }

        return new ShowTilingResult(sb.ToString(), contigList, unusable, pseudo, tiles);

        static IEnumerable<int> Heads(List<StContig> cs)
        {
            for (int i = 0; i < cs.Count; i++)
                if (cs[i].IsLinkHead) yield return i;
        }

        static int Next(List<StContig> cs, int cp) => cs[cp].LinksTo == cs.Count || cs[cs[cp].LinksTo].IsLinkHead ? cs.Count : cs[cp].LinksTo;
    }

    /// <summary><c>show-tiling</c> of a delta file text (see <see cref="ShowTiling(DeltaFile, IEnumerable{ValueTuple{string, string}}?, ShowTilingOptions?)"/>).</summary>
    /// <param name="deltaText">Delta file text (nucmer or promer).</param>
    /// <param name="query">Query contigs for the pseudo molecule; null = not requested.</param>
    /// <param name="options">Switches.</param>
    /// <returns>The outputs.</returns>
    public static ShowTilingResult ShowTiling(string deltaText, IEnumerable<(string Id, string Sequence)>? query = null, ShowTilingOptions? options = null)
        => ShowTiling(ParseDeltaFile(deltaText), query, options);

    private static void StLongestConsistentSubset(List<StAlign> al, int begin, int end, long maxGap, bool circular, GlibcRandom? random)
    {
        int n = end - begin;
        var score = new long[n];
        var from = new long[n];
        for (int i = 0; i < n; i++)
        {
            score[i] = al[begin + i].EQ - al[begin + i].SQ + 1;
            from[i] = -1;
        }

        for (int i = 0; i < n; i++)
            for (int j = 0; j < i; j++)
            {
                var ai = al[begin + i];
                var aj = al[begin + j];
                if (ai.DirQ != aj.DirQ) continue;
                long olapR = aj.ER - ai.SR + 1;
                if (circular && olapR > aj.SeqLenR / 2)
                    olapR = (aj.ER - aj.SeqLenR) + (1 - ai.SR);
                if (maxGap >= 0 && olapR < -maxGap) continue;
                long olap = olapR < 0 ? 0 : olapR;
                long olapQ = aj.EQ - ai.SQ + 1;
                if (maxGap >= 0 && olapQ < -maxGap) continue;
                olap = olap > olapQ ? olap : olapQ;
                if (score[j] + (ai.EQ - ai.SQ + 1) - olap > score[i])
                {
                    from[i] = j;
                    score[i] = score[j] + (ai.EQ - ai.SQ + 1) - olap;
                }
            }

        int best = 0;
        for (int i = 1; i < n; i++)
        {
            if (score[i] > score[best])
                best = i;
            else if (score[i] == score[best] && al[begin + i].Idy > al[begin + best].Idy)
                best = i;
        }

        if (random is not null)
        {
            var ties = new List<int>();
            for (int i = 0; i < n; i++)
                if (score[i] == score[best] && al[begin + i].Idy >= al[begin + best].Idy - StRepeatPidyDiff)
                    ties.Add(i);
            if (ties.Count > 1)
                best = ties[(int)((double)ties.Count * random.Next() / (2147483647 + 1.0))];
        }

        for (long i = best; i >= 0; i = from[i])
            al[begin + (int)i].IsTiled = true;
    }

    private static void StPlaceContig(StContig cp, bool circular)
    {
        StAlign? ap = null;
        float maxCov = -float.MaxValue;
        foreach (var a in cp.Aligns)
            if (a.IsTiled)
            {
                if (ap is null) cp.LoTrim = a.SQ - 1;
                cp.HiTrim = cp.SeqLenQ - a.EQ;
                float cov = StAlignmentCoverage(a, cp.SeqLenQ);
                if (cov > maxCov)
                {
                    maxCov = cov;
                    ap = a;
                }
            }

        if (ap is null) throw new InvalidOperationException("A tiled contig has no tiled alignment.");
        cp.DirQ = ap.DirQ;
        cp.IdR = ap.IdR;
        cp.SeqLenR = ap.SeqLenR;
        cp.StartR = ap.SR - (ap.SQ - 1);
        cp.EndR = cp.StartR + cp.SeqLenQ - 1;
        if (circular && cp.EndR > cp.SeqLenR)
        {
            cp.StartR -= cp.SeqLenR;
            cp.EndR -= cp.SeqLenR;
        }
    }

    private static void StLinkContigs(List<StContig> c, bool circular)
    {
        int n = c.Count;
        int firstCp = n;
        int cp = -1;
        while (++cp < n)
        {
            if (c[cp].TileLevel != StUsed) continue;
            if (firstCp == n)
            {
                firstCp = cp;
                c[firstCp].IsLinkHead = true;
            }

            int nxtCp = n;
            long bestEnd = -long.MaxValue;
            for (int cip = cp + 1; cip < n; cip++)
            {
                if (c[cip].TileLevel != StUsed) continue;
                if (!string.Equals(c[cip].IdR, c[cp].IdR, StringComparison.Ordinal)) break;
                if (c[cip].StartR > c[cp].EndR)
                {
                    if (nxtCp == n) nxtCp = cip;
                    break;
                }

                c[cip].TileLevel = StIgnore;
                if (c[cip].EndR > c[cp].EndR && c[cip].EndR > bestEnd)
                {
                    bestEnd = c[cip].EndR;
                    nxtCp = cip;
                }
            }

            if (nxtCp != n)
            {
                c[nxtCp].TileLevel = StUsed;
                c[cp].LinksTo = nxtCp;
            }
            else
            {
                if (circular)
                {
                    if (c[firstCp].StartR <= 0)
                    {
                        nxtCp = cp;
                        for (; cp > firstCp; cp--)
                            if (c[cp].TileLevel == StUsed)
                            {
                                if (c[firstCp].SeqLenR + c[firstCp].StartR <= c[cp].EndR)
                                {
                                    nxtCp = cp;
                                    c[cp].TileLevel = StIgnore;
                                }
                                else
                                    break;
                            }

                        if (c[firstCp].SeqLenR + c[firstCp].StartR > c[nxtCp].StartR)
                        {
                            cp = nxtCp;
                            c[cp].TileLevel = StUsed;
                        }
                    }

                    c[cp].LinksTo = firstCp;
                }
                else
                    c[cp].LinksTo = n;

                firstCp = n;
            }
        }
    }

    private static string StOutputContigs(List<StContig> contigs)
    {
        var ci = CultureInfo.InvariantCulture;
        var copy = new List<StContig>(contigs);
        // IdR_StartRTrimmed_Sort compares pA.StartR + pA.LoTrim with pB.StartR + pA.LoTrim (a typo of the source, kept)
        LibstdcxxSort.Sort(copy, (a, b) =>
        {
            int cmp = string.CompareOrdinal(a.IdR, b.IdR);
            if (cmp != 0) return cmp < 0;
            return a.StartR + a.LoTrim < b.StartR + a.LoTrim;
        });
        var sb = new StringBuilder();
        int cp = 0;
        while (cp < copy.Count)
        {
            if (copy[cp].TileLevel != StUsed)
            {
                cp++;
                continue;
            }

            long seqs = 0;
            int endCp;
            for (endCp = cp; endCp < copy.Count; endCp++)
            {
                if (copy[endCp].TileLevel != StUsed) continue;
                if (!string.Equals(copy[cp].IdR, copy[endCp].IdR, StringComparison.Ordinal)) break;
                seqs++;
            }

            sb.Append("##").Append(copy[cp].IdR).Append(' ').Append(seqs.ToString(ci)).Append(' ').Append(copy[cp].SeqLenR.ToString(ci)).Append(" bases, 00000000 checksum.\n");
            for (; cp < endCp; cp++)
            {
                var c = copy[cp];
                if (c.TileLevel != StUsed) continue;
                bool fwd = c.DirQ == '+';
                sb.Append('#').Append(c.IdQ).Append('(').Append((c.StartR + c.LoTrim - 1).ToString(ci)).Append(") [").Append(fwd ? "" : "RC").Append("] ").Append(c.SeqLenQ.ToString(ci))
                  .Append(" bases, 00000000 checksum. {").Append((fwd ? c.LoTrim + 1 : c.SeqLenQ - c.LoTrim).ToString(ci)).Append(' ').Append((fwd ? c.SeqLenQ - c.HiTrim : c.HiTrim + 1).ToString(ci))
                  .Append("} <").Append((c.StartR + c.LoTrim).ToString(ci)).Append(' ').Append((c.EndR - c.HiTrim).ToString(ci)).Append(">\n");
            }
        }

        return sb.ToString();
    }

    private static string StOutputUnusable(List<StContig> contigs)
    {
        var copy = new List<StContig>(contigs);
        LibstdcxxSort.Sort(copy, (a, b) => string.CompareOrdinal(a.IdQ, b.IdQ) < 0);
        var sb = new StringBuilder();
        foreach (var c in copy)
        {
            if (c.TileLevel != StUnusable && c.TileLevel != StUnused) continue;
            foreach (var a in c.Aligns)
                StPrintAlignment(sb, c, a);
        }

        return sb.ToString();
    }

    private static void StPrintAlignment(StringBuilder sb, StContig c, StAlign a)
    {
        var ci = CultureInfo.InvariantCulture;
        long len1 = a.ER - a.SR + 1, len2 = a.EQ - a.SQ + 1;
        float covA = StPercent(len1, a.SeqLenR);
        float covB = StAlignmentCoverage(a, c.SeqLenQ);
        sb.Append(a.SR.ToString(ci)).Append('\t').Append(a.ER.ToString(ci)).Append('\t');
        if (a.DirQ == '+')
            sb.Append(a.SQ.ToString(ci)).Append('\t').Append(a.EQ.ToString(ci)).Append('\t');
        else
            sb.Append((c.SeqLenQ - a.SQ + 1).ToString(ci)).Append('\t').Append((c.SeqLenQ - a.EQ + 1).ToString(ci)).Append('\t');
        sb.Append(len1.ToString(ci)).Append('\t').Append(len2.ToString(ci)).Append('\t').Append(CFixed(a.Idy, 2)).Append('\t')
          .Append(a.SeqLenR.ToString(ci)).Append('\t').Append(c.SeqLenQ.ToString(ci)).Append('\t').Append(CFixed(covA, 2)).Append('\t').Append(CFixed(covB, 2)).Append('\t')
          .Append(a.IdR).Append('\t').Append(c.IdQ).Append('\n');
    }

    private static void StPrintXml(StringBuilder sb, List<StContig> contigs, DeltaFile delta, ShowTilingOptions o)
    {
        var ci = CultureInfo.InvariantCulture;
        int n = contigs.Count;
        var date = o.XmlDate ?? DateTime.Now;
        string time = string.Create(ci, $"{date.ToString("ddd MMM", ci)}{date.Day,3} {date:HH:mm:ss} {date.Year}");
        string commandLine = o.CommandLine ?? StCommandLine(o);
        sb.Append("<?xml version = \"1.0\" ?>\n<EVIDENCE ID = \"project_1\"\n        DATE = \"").Append(time).Append("\"\n     PROJECT = \"").Append(delta.QueryPath)
          .Append("\"\n  PARAMETERS = \"").Append(commandLine).Append("\">\n");
        var heads = Enumerable.Range(0, n).Where(i => contigs[i].IsLinkHead).ToList();
        int Next(int cp) => contigs[cp].LinksTo == n || contigs[contigs[cp].LinksTo].IsLinkHead ? n : contigs[cp].LinksTo;
        foreach (int head in heads)
            for (int cp = head; cp != n; cp = Next(cp))
                sb.Append("\t<CONTIG ID = \"contig_").Append(contigs[cp].IdQ).Append("\" NAME = \"").Append(contigs[cp].IdQ).Append("\" LEN = \"").Append(contigs[cp].SeqLenQ.ToString(ci)).Append("\"/>\n");
        sb.Append('\n');
        long ct = 0;
        foreach (int head in heads)
            for (int cp = head; cp != n; cp = Next(cp))
            {
                var c = contigs[cp];
                if (c.LinksTo == n) break;
                var l = contigs[c.LinksTo];
                long gap = l.IsLinkHead ? c.SeqLenR + l.StartR - c.EndR - 1 : l.StartR - c.EndR - 1;
                sb.Append("\t<LINK ID = \"link_").Append((++ct).ToString(ci)).Append("\" SIZE = \"").Append(gap.ToString(ci)).Append("\" TYPE = \"MUMmer\">\n");
                sb.Append("\t\t<CONTIG ID = \"contig_").Append(c.IdQ).Append("\" ORI = \"").Append(c.DirQ == '+' ? "BE" : "EB").Append("\">\n");
                foreach (var a in c.Aligns)
                    if (a.IsTiled)
                    {
                        sb.Append("\t\t");
                        StPrintAlignment(sb, c, a);
                    }

                sb.Append("\t\t</CONTIG>\n");
                sb.Append("\t\t<CONTIG ID = \"contig_").Append(l.IdQ).Append("\" ORI = \"").Append(l.DirQ == '+' ? "BE" : "EB").Append("\">\n");
                foreach (var a in l.Aligns)
                    if (a.IsTiled)
                    {
                        sb.Append("\t\t");
                        StPrintAlignment(sb, l, a);
                    }

                sb.Append("\t\t</CONTIG>\n\t</LINK>\n");
            }

        sb.Append("</EVIDENCE>\n");
    }

    private static string StCommandLine(ShowTilingOptions o)
    {
        var ci = CultureInfo.InvariantCulture;
        var a = new List<string> { "show-tiling" };
        if (o.PrintAlignments) a.Add("-a");
        if (o.Circular) a.Add("-c");
        if (o.MaxGap is long g) { a.Add("-g"); a.Add(g.ToString(ci)); }
        if (o.MinIdentity is double i) { a.Add("-i"); a.Add(i.ToString("R", ci)); }
        if (o.MinContigLength != 1) { a.Add("-l"); a.Add(o.MinContigLength.ToString(ci)); }
        if (o.RandomSeed is not null) a.Add("-R");
        if (o.MinCoverage is double v) { a.Add("-v"); a.Add(v.ToString("R", ci)); }
        if (o.MinCoverageDifference is double w) { a.Add("-V"); a.Add(w.ToString("R", ci)); }
        if (o.PrintXml) a.Add("-x");
        a.Add("out.delta");
        return string.Join(' ', a);
    }

    private static string StOutputPseudoMolecule(List<StContig> contigs, IEnumerable<(string Id, string Sequence)> query)
    {
        int n = contigs.Count;
        foreach (var (header, seq) in query)
        {
            int cut = header.IndexOfAny([' ', '\t', '\n']);
            string id = cut < 0 ? header : header[..cut];
            int cp = contigs.FindIndex(c => c.TileLevel == StUsed && string.Equals(id, c.IdQ, StringComparison.Ordinal));
            if (cp < 0) continue;
            var arr = DnadiffLoad(seq, contigs[cp].DirQ == '-');
            if (arr.Length - 2 != contigs[cp].SeqLenQ)
                throw new ArgumentException($"Query sequence '{id}' does not match the delta file.");
            contigs[cp].SeqQ = arr;
        }

        var sb = new StringBuilder();
        int ct = 0;
        void Put(char ch)
        {
            sb.Append(ch);
            if (++ct == 60)
            {
                ct = 0;
                sb.Append('\n');
            }
        }

        for (int begin = 0; begin < n; begin++)
        {
            if (!contigs[begin].IsLinkHead) continue;
            long start = 1;
            int cp = begin;
            sb.Append(">pseudo_used_").Append(contigs[cp].IdR).Append('\n');
            while (cp != n)
            {
                var c = contigs[cp];
                long gap = 0, end = c.SeqLenQ;
                if (c.LinksTo != n && !contigs[c.LinksTo].IsLinkHead)
                {
                    var l = contigs[c.LinksTo];
                    gap = l.StartR - c.EndR - 1;
                    if (gap < 0)
                    {
                        var apb = l.Aligns.First(a => a.IsTiled);
                        var ape = c.Aligns.Last(a => a.IsTiled);
                        if (c.SeqLenQ - ape.EQ > apb.SQ - 1
                            || (c.SeqLenQ - ape.EQ == apb.SQ - 1 && StSubsetIdentity(c.Aligns, 0, c.Aligns.Count) < StSubsetIdentity(l.Aligns, 0, l.Aligns.Count)))
                            end += gap;
                    }
                }

                if (c.SeqQ is null)
                    throw new ArgumentException($"Sequence \"{c.IdQ}\" was not found in the query file.");
                for (long i = start; i <= end; i++)
                    Put(SequenceCase.ToUpperAscii(c.SeqQ[i]));
                c.SeqQ = null;
                for (long i = 1; i <= gap; i++)
                    Put('N');
                if (gap < 0 && end == c.SeqLenQ)
                    start = 1 + -gap;
                cp = c.LinksTo == n || contigs[c.LinksTo].IsLinkHead ? n : c.LinksTo;
            }

            if (ct != 0) sb.Append('\n');
            ct = 0;
        }

        return sb.ToString();
    }

    #endregion
}
