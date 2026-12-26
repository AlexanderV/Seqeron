using System.Globalization;
using System.Text;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Alignment;

// BWA 0.7.17 `bwa samse` and `bwa sampe` (bwase.c, bwape.c; read as text only): the second half of BwaAln.cs.
public sealed partial class BwaMemIndex
{
    // ------------------------------------------------------------------ SA coordinates (bwase.c)

    /// <summary><c>bwa_aln2seq_core</c>.</summary>
    private static void AlnToSeq(IReadOnlyList<BwaAlnHit> hits, AlnSeq s, bool setMain, int maxMulti, BwaLrand48 random)
    {
        if (hits.Count == 0)
        {
            s.Type = TypeNoMatch;
            s.Top1 = s.Top2 = 0;
            return;
        }

        if (setMain)
        {
            int best = hits[0].Score, count = 0, i;
            for (i = 0; i < hits.Count; ++i)
            {
                var p = hits[i];
                if (p.Score > best) break;
                if (random.NextDouble() * (p.L - p.K + 1 + count) > count)
                {
                    s.Mismatches = p.Mismatches;
                    s.GapOpens = p.GapOpens;
                    s.GapExtensions = p.GapExtensions;
                    s.RefShift = p.Deletions - p.Insertions;
                    s.Row = p.K + (long)((p.L - p.K + 1) * random.NextDouble());
                }

                count = unchecked(count + (int)(p.L - p.K + 1));
            }

            s.Top1 = count;
            for (; i < hits.Count; ++i) count = unchecked(count + (int)(hits[i].L - hits[i].K + 1));
            s.Top2 = count - s.Top1;
            s.Type = s.Top1 > 1 ? TypeRepeat : TypeUnique;
        }

        if (maxMulti != 0)
        {
            long occurrences = 0;
            foreach (var h in hits) occurrences += h.L - h.K + 1;
            s.Multi = [];
            if (occurrences > (long)maxMulti + 1) return; // too many hits: none of them
            foreach (var h in hits)
                for (long row = h.K; row <= h.L; ++row)
                    s.Multi.Add(new AlnMulti { Position = row, Gaps = h.GapOpens + h.GapExtensions, RefShift = h.Deletions - h.Insertions, Mismatches = h.Mismatches });
        }
    }

    private static int AlnLogN(int n) => n <= 0 ? 0 : (int)(4.343 * Math.Log(n) + 0.5);

    /// <summary><c>bwa_approx_mapQ</c>.</summary>
    private static int AlnMapq(AlnSeq p, int maxDiff)
    {
        if (p.Top1 == 0) return 23;
        if (p.Top1 > 1) return 0;
        if (p.Mismatches == maxDiff) return 25;
        if (p.Top2 == 0) return 37;
        int log = AlnLogN(Math.Min(p.Top2, 255));
        return 23 < log ? 0 : 23 - log;
    }

    /// <summary><c>bwa_sa2pos</c>: the forward position of the first base (-1 when the hit bridges the two strands) and the strand.</summary>
    private long AlnSaToPosition(long row, int refLength, out bool reverse)
    {
        reverse = false;
        long position = SuffixArrayAt(row);
        if (position < _lPac && _lPac < position + refLength) return -1;
        long forward = Depos(position, out bool isReverseHalf);
        reverse = !isReverseHalf;
        if (isReverseHalf) forward = forward + 1 < refLength ? 0 : forward - refLength + 1;
        return forward;
    }

    private void AlnMainPosition(AlnSeq p, int maxDiff)
    {
        p.SeQ = p.Mapq = AlnMapq(p, maxDiff);
        p.Position = AlnSaToPosition(p.Row, p.Length + p.RefShift, out p.Reverse);
        if (p.Position == -1) p.Type = TypeNoMatch;
    }

    private void AlnMultiPositions(AlnSeq p)
    {
        int n = 0;
        for (int i = 0; i < p.Multi.Count; i++)
        {
            var q = p.Multi[i];
            q.Position = AlnSaToPosition(q.Position, p.Length + q.RefShift, out q.Reverse);
            if (q.Position != p.Position && q.Position != -1) p.Multi[n++] = q;
        }

        p.Multi.RemoveRange(n, p.Multi.Count - n);
    }

    /// <summary><c>bwa_refine_gapped_core</c>: the CIGAR of a gapped hit by global alignment (1/3/5/1), terminal insertions soft-clipped, terminal deletions removed.</summary>
    private List<(int Length, int Op)> AlnRefine(byte[] query, int refShift, ref long position, sbyte[] matrix)
    {
        int len = query.Length;
        long begin = position, end = begin + len + refShift;
        if (end > _lPac || end <= begin) throw new InvalidOperationException("bwa samse/sampe: a gapped alignment runs past the end of the reference.");
        var target = new byte[end - begin];
        for (long k = begin; k < end; k++) target[k - begin] = PacBase(k);
        int w = (int)(Math.Abs(target.Length - len) * 1.5);
        var cigar = new List<(int Length, int Op)>();
        BwaMemKswAlign.Global(len, query, target.Length, target, 5, matrix, 5, 1, 5, 1, Math.Max(50, w), cigar);
        if (cigar[^1].Op == 1) cigar[^1] = (cigar[^1].Length, 3);
        if (cigar[0].Op == 1) cigar[0] = (cigar[0].Length, 3);
        if (cigar[^1].Op == 2) cigar.RemoveAt(cigar.Count - 1);
        if (cigar.Count > 0 && cigar[0].Op == 2)
        {
            position += cigar[0].Length;
            cigar.RemoveAt(0);
        }

        return cigar;
    }

    /// <summary><c>bwa_cal_md1</c>: the <c>MD</c> string and <c>NM</c>.</summary>
    private (string Md, int Nm) AlnMd(List<(int Length, int Op)>? cigar, int len, long position, byte[] seq)
    {
        var md = new StringBuilder();
        long x = position;
        int y = 0, u = 0, nm = 0;
        void Compare(long length)
        {
            for (int z = 0; z < length && x + z < _lPac; ++z)
            {
                int c = PacBase(x + z);
                if (seq[y + z] > 3 || c != seq[y + z])
                {
                    md.Append(u).Append("ACGT"[c]);
                    ++nm;
                    u = 0;
                }
                else ++u;
            }
        }

        if (cigar != null)
        {
            foreach (var (length, op) in cigar)
            {
                if (op == 0)
                {
                    Compare(length);
                    x += length;
                    y += length;
                }
                else if (op is 1 or 3)
                {
                    y += length;
                    if (op == 1) nm += length;
                }
                else
                {
                    md.Append(u).Append('^');
                    for (int z = 0; z < length && x + z < _lPac; ++z) md.Append("ACGT"[PacBase(x + z)]);
                    u = 0;
                    x += length;
                    nm += length;
                }
            }
        }
        else Compare(len);

        md.Append(u);
        return (md.ToString(), nm);
    }

    /// <summary><c>bwa_refine_gapped</c> with <c>bwa_correct_trimmed</c>.</summary>
    private void AlnRefineGapped(AlnSeq s, sbyte[] matrix)
    {
        foreach (var q in s.Multi)
            if (q.Gaps != 0) q.Cigar = AlnRefine(s.Oriented(q.Reverse), q.RefShift, ref q.Position, matrix);
        if (!(s.Type == TypeNoMatch || s.Type == TypeMateSw || s.GapOpens == 0)) s.Cigar = AlnRefine(s.Oriented(s.Reverse), s.RefShift, ref s.Position, matrix);
        if (s.Type != TypeNoMatch) (s.Md, s.Edit) = AlnMd(s.Cigar, s.Length, s.Position, s.Oriented(s.Reverse));
        if (s.Length == s.FullLength) return;
        int clipped = s.FullLength - s.Length;
        if (!s.Reverse)
        {
            if (s.Cigar is { Count: > 0 } c && c[^1].Op == 3) c[^1] = (c[^1].Length + clipped, 3);
            else
            {
                s.Cigar ??= [(s.Length, 0)];
                s.Cigar.Add((clipped, 3));
            }
        }
        else
        {
            if (s.Cigar is { Count: > 0 } c && c[0].Op == 3) c[0] = (c[0].Length + clipped, 3);
            else
            {
                s.Cigar ??= [(s.Length, 0)];
                s.Cigar.Insert(0, (clipped, 3));
            }
        }

        s.Length = s.FullLength;
    }

    private static long AlnEnd(List<(int Length, int Op)>? cigar, long position, int length)
    {
        if (cigar == null) return position + length;
        foreach (var (n, op) in cigar)
            if (op is 0 or 2) position += n;
        return position;
    }

    private static string AlnCigar(List<(int Length, int Op)> cigar)
    {
        var sb = new StringBuilder();
        foreach (var (length, op) in cigar) sb.Append(length).Append("MIDS"[op]);
        return sb.ToString();
    }

    /// <summary><c>pos_5</c> of a mapped record.</summary>
    private static long AlnFivePrime(AlnSeq p) => p.Reverse ? AlnEnd(p.Cigar, p.Position, p.Length) : p.Position;

    /// <summary><c>bwa_print_sam1</c>.</summary>
    private BwaMemSamRecord AlnRecord(AlnSeq p, AlnSeq? mate, int maxTop2, string? readGroup, bool omitTags)
    {
        var tags = new List<string>();
        int flag, mapq = 0;
        long position = 0, matePosition = 0, templateLength = 0;
        string name = "*", mateName = "*", cigar = "*";
        int ambiguous = 0;
        bool mapped = p.Type != TypeNoMatch || (mate != null && mate.Type != TypeNoMatch);
        if (mapped)
        {
            flag = p.ExtraFlag;
            long span;
            if (p.Type == TypeNoMatch)
            {
                p.Position = mate!.Position;
                p.Reverse = mate.Reverse;
                flag |= SamFsu;
                span = 1;
            }
            else span = AlnEnd(p.Cigar, p.Position, p.Length) - p.Position;

            ambiguous = SwCountAmbiguous(p.Position, (int)span, out int rid);
            if (p.Type != TypeNoMatch && p.Position + span - _offsets[rid] > _lengths[rid]) flag |= SamFsu; // bridges two reference sequences
            if (p.Reverse) flag |= SamFsr;
            if (mate != null)
            {
                if (mate.Type != TypeNoMatch)
                {
                    if (mate.Reverse) flag |= SamFmr;
                }
                else flag |= SamFmu;
            }

            name = _names[rid];
            position = p.Position - _offsets[rid] + 1;
            mapq = p.Mapq;
            if (p.Cigar != null) cigar = AlnCigar(p.Cigar);
            else if (p.Type != TypeNoMatch) cigar = p.Length.ToString(CultureInfo.InvariantCulture) + "M";
            if (mate != null && mate.Type != TypeNoMatch)
            {
                SwCountAmbiguous(mate.Position, mate.Length, out int mateRid);
                mateName = mateRid == rid ? "=" : _names[mateRid];
                templateLength = rid == mateRid && p.Type != TypeNoMatch ? AlnFivePrime(mate) - AlnFivePrime(p) : 0;
                matePosition = mate.Position - _offsets[mateRid] + 1;
            }
            else if (mate != null)
            {
                mateName = "=";
                matePosition = position;
            }
        }
        else
        {
            flag = p.ExtraFlag | SamFsu;
            if (mate != null) flag |= SamFmu;
        }

        var bases = string.Create(p.Length, (p.Bases, p.Reverse), static (chars, x) =>
        {
            for (int i = 0; i < chars.Length; i++) chars[i] = x.Reverse ? "TGCAN"[x.Bases[chars.Length - 1 - i]] : "ACGTN"[x.Bases[i]];
        });
        string quality = p.Quality ?? "*";
        if (p.Reverse && p.Quality != null) quality = string.Create(p.Quality.Length, p.Quality, static (chars, q) =>
        {
            for (int i = 0; i < chars.Length; i++) chars[i] = q[chars.Length - 1 - i];
        });

        if (readGroup != null) tags.Add("RG:Z:" + readGroup);
        if (p.Barcode.Length != 0) tags.Add("BC:Z:" + p.Barcode);
        if (p.ClipLength < p.FullLength) tags.Add($"XC:i:{p.ClipLength}");
        if (mapped && p.Type != TypeNoMatch)
        {
            tags.Add("XT:A:" + (ambiguous > 10 ? 'N' : "NURM"[p.Type]));
            tags.Add($"NM:i:{p.Edit}");
            if (ambiguous != 0) tags.Add($"XN:i:{ambiguous}");
            if (mate != null)
            {
                tags.Add($"SM:i:{p.SeQ}");
                tags.Add($"AM:i:{(mate.Type != TypeNoMatch ? Math.Min(mate.SeQ, p.SeQ) : 0)}"); // bwa sets it only for a mapped mate
            }

            if (p.Type != TypeMateSw)
            {
                tags.Add($"X0:i:{p.Top1}");
                if (p.Top1 <= maxTop2) tags.Add($"X1:i:{p.Top2}");
            }

            tags.Add($"XM:i:{p.Mismatches}");
            tags.Add($"XO:i:{p.GapOpens}");
            tags.Add($"XG:i:{p.GapOpens + p.GapExtensions}");
            tags.Add("MD:Z:" + p.Md);
            if (p.Multi.Count != 0)
            {
                var xa = new StringBuilder("XA:Z:");
                foreach (var q in p.Multi)
                {
                    long span = AlnEnd(q.Cigar, q.Position, p.Length) - q.Position;
                    SwCountAmbiguous(q.Position, (int)span, out int rid);
                    xa.Append(_names[rid]).Append(',').Append(q.Reverse ? '-' : '+').Append((int)(q.Position - _offsets[rid] + 1)).Append(',')
                        .Append(q.Cigar != null ? AlnCigar(q.Cigar) : p.Length.ToString(CultureInfo.InvariantCulture) + "M").Append(',').Append(q.Gaps + q.Mismatches).Append(';');
                }

                tags.Add(xa.ToString());
            }
        }

        if (omitTags) tags.Clear();
        return new BwaMemSamRecord(p.Name, flag, name, position, mapq, cigar, mateName, matePosition, templateLength, bases, quality, tags);
    }

    /// <summary>The header of <c>bwa samse</c> / <c>bwa sampe</c>: <c>@SQ</c> lines, the <c>-r</c> line and <c>@PG</c>.</summary>
    public IReadOnlyList<string> AlnSamHeader(string? readGroupLine = null, string? commandLine = null)
    {
        var lines = SamHeader(new BwaMemSamOptions { OmitProgramLine = true }).ToList();
        if (readGroupLine != null) lines.AddRange(Unescape(readGroupLine).Split('\n'));
        lines.Add(ProgramLine(commandLine));
        return lines;
    }

    private void CheckSai(BwaSai sai, List<AlnSeq> reads)
    {
        ArgumentNullException.ThrowIfNull(sai);
        if (sai.Hits.Count != reads.Count) throw new ArgumentException($"The .sai holds the hits of {sai.Hits.Count} reads, the input has {reads.Count}.", nameof(sai));
        long n = 2 * _lPac;
        foreach (var hits in sai.Hits)
            foreach (var h in hits)
                if (h.K < 0 || h.L > n || h.K > h.L) throw new ArgumentException("The .sai does not belong to this index.", nameof(sai));
    }

    /// <summary>
    /// <c>bwa samse index sai reads</c> (BWA 0.7.17): one SAM record per read, with <c>XT NM XN X0 X1 XM XO XG MD XA</c> (and <c>RG BC XC</c>) as the program writes them.
    /// </summary>
    /// <param name="sai">The result of <see cref="AlignAln"/> for <paramref name="reads"/> (or a <c>.sai</c> file of <c>bwa aln</c>).</param>
    /// <param name="reads">The same reads; the <c>drand48</c> choice among equally good hits depends on their order.</param>
    /// <param name="options">Options (<c>null</c> = defaults).</param>
    public IReadOnlyList<BwaMemSamRecord> Samse(BwaSai sai, IReadOnlyList<BwaMemRead> reads, BwaSamseOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(sai);
        var o = options ?? new BwaSamseOptions();
        string? rg = ReadGroupId(new BwaMemSamOptions { ReadGroupLine = o.ReadGroupLine });
        var list = AlnReadSequences(reads, sai.Options);
        CheckSai(sai, list);
        var random = new BwaLrand48(11);                 // srand48(bns->seed)
        var matrix = BwaMemKsw.FillScoreMatrix(1, 3);
        var records = new List<BwaMemSamRecord>(list.Count);
        for (int i = 0; i < list.Count; i++)
        {
            var p = list[i];
            AlnToSeq(sai.Hits[i], p, setMain: true, o.MaxHits, random);
            if (p.Type is TypeUnique or TypeRepeat) AlnMainPosition(p, AlnReadMaxDiff(sai.Options, p.Length));
            AlnMultiPositions(p);
            AlnRefineGapped(p, matrix);
            records.Add(AlnRecord(p, null, sai.Options.EffectiveMaxTop2, rg, o.OmitOptionalFields));
        }

        return records;
    }

    /// <summary><c>bwa aln | bwa samse</c> with default options, as SAM lines without header (see <see cref="AlnSamHeader"/>).</summary>
    public IReadOnlyList<string> AlignAlnSamse(IReadOnlyList<(string Name, string Sequence, string? Quality)> reads)
    {
        ArgumentNullException.ThrowIfNull(reads);
        var list = reads.Select(r => new BwaMemRead(r.Name, r.Sequence, r.Quality)).ToList();
        return Samse(AlignAln(list), list).Select(r => r.ToSamLine()).ToList();
    }

    // ------------------------------------------------------------------ bwa sampe (bwape.c)

    private sealed class AlnInsert
    {
        public long Low, High, HighBayesian;
        public double Mean = -1.0, Std = -1.0, Prior;
    }

    /// <summary><c>infer_isize</c>.</summary>
    private static AlnInsert AlnInferInsert(List<AlnSeq> first, List<AlnSeq> second, int from, int to, double priorOption, long length)
    {
        var ii = new AlnInsert();
        var sizes = new List<ulong>();
        int maxLength = 1;
        for (int i = from; i < to; i++)
        {
            AlnSeq a = first[i], b = second[i];
            if (a.Mapq >= 20 && b.Mapq >= 20)
            {
                // unsigned arithmetic: a bridging hit has position -1
                ulong p0 = unchecked((ulong)a.Position), p1 = unchecked((ulong)b.Position);
                ulong x = unchecked(p0 < p1 ? p1 + (ulong)b.Length - p0 : p0 + (ulong)a.Length - p1);
                if (x < 100000) sizes.Add(x);
            }

            maxLength = Math.Max(maxLength, Math.Max(a.Length, b.Length));
        }

        int tot = sizes.Count;
        if (tot < 20) return ii;
        sizes.Sort();
        int p25 = (int)sizes[(int)(tot * 0.25 + 0.5)], p50 = (int)sizes[(int)(tot * 0.50 + 0.5)], p75 = (int)sizes[(int)(tot * 0.75 + 0.5)];
        _ = p50;
        int tmp = (int)(p25 - 2.0 * (p75 - p25) + .499);
        ii.Low = tmp > maxLength ? tmp : maxLength;
        ii.High = (int)(p75 + 2.0 * (p75 - p25) + .499);
        if (ii.Low > ii.High) return ii;
        ulong sum = 0;
        int n = 0;
        foreach (ulong v in sizes)
            if (v >= (ulong)ii.Low && v <= (ulong)ii.High) { ++n; sum += v; }
        ii.Mean = (double)sum / n;
        // ii.Std keeps its initial -1.0 and the squared deviations are added to it, as in infer_isize
        foreach (ulong v in sizes)
            if (v >= (ulong)ii.Low && v <= (ulong)ii.High) ii.Std += (v - ii.Mean) * (v - ii.Mean);
        ii.Std = Math.Sqrt(ii.Std / n);
        double y;
        for (y = 1.0; y < 10.0; y += 0.01)
            if (.5 * StatisticsHelper.Erfc(y / Math.Sqrt(2.0)) < priorOption / length * (y * ii.Std + ii.Mean)) break;
        ii.HighBayesian = (long)(y * ii.Std + ii.Mean + .499);
        int beyond = 0;
        foreach (ulong v in sizes)
            if (v > (ulong)ii.HighBayesian) ++beyond;
        ii.Prior = .01 * (beyond + .01) / tot;
        if (ii.Prior < priorOption) ii.Prior = priorOption;
        if (double.IsNaN(ii.Std) || p75 > 100000)
        {
            ii.Low = ii.High = ii.HighBayesian = 0;
            ii.Mean = ii.Std = -1.0;
        }

        return ii;
    }

    private static ulong AlnHash64(ulong key)
    {
        unchecked
        {
            key += ~(key << 32);
            key ^= key >> 22;
            key += ~(key << 13);
            key ^= key >> 8;
            key += key << 3;
            key ^= key >> 15;
            key += ~(key << 27);
            key ^= key >> 31;
            return key;
        }
    }

    /// <summary><c>pairing</c>: the best pair among the hits of both ends (positions sorted), its MAPQ, and the move of the ends to it.</summary>
    private static void AlnPairing(AlnSeq[] p, IReadOnlyList<BwaAlnHit>[] hits, List<(ulong X, ulong Y)> positions, BwaSampeOptions opt, int mismatchPenalty, AlnInsert ii)
    {
        ulong maxLength = (ulong)Math.Max(p[0].FullLength, p[1].FullLength);
        ulong bestScore = ulong.MaxValue, subScore = ulong.MaxValue;
        int bestN = 0, subN = 0;
        var best = new (ulong X, ulong Y)[2];
        var last = new (ulong X, ulong Y)[2, 2];
        for (int j = 0; j < 2; ++j) last[j, 0] = last[j, 1] = (ulong.MaxValue, ulong.MaxValue);
        positions.Sort();

        void Try((ulong X, ulong Y) u, (ulong X, ulong Y) v)
        {
            if (u.X == ulong.MaxValue || v.X <= u.X) return;
            ulong l = unchecked(v.X + (ulong)p[v.Y & 1].Length - u.X);
            if (l < maxLength || !((ii.High != 0 && l <= (ulong)ii.HighBayesian) || (ii.High == 0 && l <= (ulong)opt.MaxInsertSize))) return;
            ulong s = (ulong)(hits[v.Y & 1][(int)(v.Y >> 2)].Score + hits[u.Y & 1][(int)(u.Y >> 2)].Score);
            s *= 10;
            if (ii.High != 0) s += (ulong)(int)(-4.343 * Math.Log(.5 * StatisticsHelper.Erfc(Math.Sqrt(0.5) * Math.Abs(l - ii.Mean) / ii.Std)) + .499);
            s = s << 32 | (uint)AlnHash64(u.X << 32 | v.X);
            if (s >> 32 == bestScore >> 32) ++bestN;
            else if (s >> 32 < bestScore >> 32)
            {
                subN += bestN;
                bestN = 1;
            }
            else ++subN;

            if (s < bestScore)
            {
                subScore = bestScore;
                bestScore = s;
                best[u.Y & 1] = u;
                best[v.Y & 1] = v;
            }
            else if (s < subScore) subScore = s;
        }

        foreach (var x in positions)
        {
            if ((x.Y >> 1 & 1) == 1) // reverse strand: check
            {
                int y = 1 - (int)(x.Y & 1);
                Try(last[y, 1], x);
                Try(last[y, 0], x);
            }
            else
            {
                last[x.Y & 1, 0] = last[x.Y & 1, 1];
                last[x.Y & 1, 1] = x;
            }
        }

        if (bestScore == ulong.MaxValue) return;
        int mapQp = 0; // the maximum mapping quality when one end is moved
        if (bestN == 1)
        {
            if (subScore == ulong.MaxValue) mapQp = 29;
            else if ((subScore >> 32) - (bestScore >> 32) > (ulong)(mismatchPenalty * 10)) mapQp = 23;
            else
            {
                mapQp = (int)(((subScore >> 32) - (bestScore >> 32)) / 2) - AlnLogN(Math.Min(subN, 255));
                if (mapQp < 0) mapQp = 0;
            }
        }

        bool Same(int e) => unchecked((ulong)p[e].Position) == best[e].X && p[e].Reverse == ((best[e].Y >> 1 & 1) == 1);
        bool same0 = Same(0), same1 = Same(1);
        if (same0 && same1)
        {
            if (p[0].Mapq > 0 && p[1].Mapq > 0) p[0].Mapq = p[1].Mapq = Math.Min(60, p[0].Mapq + p[1].Mapq);
            else
            {
                if (p[0].Mapq == 0) p[0].Mapq = mapQp + 7 < p[1].Mapq ? mapQp + 7 : p[1].Mapq;
                if (p[1].Mapq == 0) p[1].Mapq = mapQp + 7 < p[0].Mapq ? mapQp + 7 : p[0].Mapq;
            }
        }
        else if (same0)
        {
            p[1].SeQ = 0;
            p[1].Mapq = Math.Min(p[0].Mapq, mapQp);
        }
        else if (same1)
        {
            p[0].SeQ = 0;
            p[0].Mapq = Math.Min(p[1].Mapq, mapQp);
        }
        else
        {
            p[0].SeQ = p[1].SeQ = 0;
            p[0].Mapq = p[1].Mapq = Math.Max(0, mapQp - 20);
        }

        for (int e = 0; e < 2; e++)
        {
            var r = hits[best[e].Y & 1][(int)(best[e].Y >> 2)];
            var q = p[e];
            q.ExtraFlag |= SamFpp;
            bool reverse = (best[e].Y >> 1 & 1) == 1;
            if (unchecked((ulong)q.Position) != best[e].X || q.Reverse != reverse)
            {
                q.Mismatches = r.Mismatches;
                q.GapOpens = r.GapOpens;
                q.GapExtensions = r.GapExtensions;
                q.Reverse = reverse;
                q.Position = unchecked((long)best[e].X);
            }
        }
    }

    /// <summary><c>bwa_sw_core</c>: local alignment of a mate in a window of the reference.</summary>
    private (List<(int Length, int Op)> Cigar, long Begin, int Mismatches, int GapOpens, int GapExtensions)? AlnMateSw(byte[] seq, long begin, long end, sbyte[] matrix)
    {
        const int MinMatch = 20;
        int len = seq.Length, regionLength = (int)(end - begin);
        if (regionLength < MinMatch || _lPac - begin < len) return null;
        int n = 0;
        foreach (byte c in seq)
            if (c >= 4) ++n;
        if ((float)n / len >= 0.25 || len - n < MinMatch) return null;
        var target = new byte[(int)Math.Min(regionLength, _lPac - begin)];
        for (int i = 0; i < target.Length; i++) target[i] = PacBase(begin + i);
        int xtra = BwaMemKswAlign.XSubo | BwaMemKswAlign.XStart | (len < 250 ? BwaMemKswAlign.XByte : 0);
        var r = BwaMemKswAlign.Align(seq, target, 5, matrix, 5, 1, 5, 1, xtra);
        if (r.Score < MinMatch || r.SecondScore == r.Score || r.QueryBegin < 0 || r.TargetBegin < 0) return null; // poor or tandem hit
        var cigar = new List<(int Length, int Op)>();
        int global = BwaMemKswAlign.Global(r.QueryEnd - r.QueryBegin + 1, seq.AsSpan(r.QueryBegin, r.QueryEnd - r.QueryBegin + 1), r.TargetEnd - r.TargetBegin + 1,
            target.AsSpan(r.TargetBegin, r.TargetEnd - r.TargetBegin + 1), 5, matrix, 5, 1, 5, 1, 50, cigar);
        if (global != r.Score) return null;
        int x = 0, y = 0;
        foreach (var (length, op) in cigar)
        {
            if (op == 0) { x += length; y += length; }
            else if (op == 2) x += length;
            else y += length;
        }

        if (x < MinMatch || y < MinMatch) return null;
        int start = r.QueryBegin, stop = r.QueryEnd + 1;
        if (start != 0) cigar.Insert(0, (start, 3));
        if (stop < len) cigar.Add((len - stop, 3));
        int mismatches = 0, gapOpens = 0, gapExtensions = 0;
        x = r.TargetBegin;
        y = r.QueryBegin;
        foreach (var (length, op) in cigar)
        {
            if (op == 0)
            {
                for (int l = 0; l < length; ++l)
                    if (target[x + l] < 4 && seq[y + l] < 4 && target[x + l] != seq[y + l]) ++mismatches;
                x += length;
                y += length;
            }
            else if (op == 2) { x += length; ++gapOpens; gapExtensions += length - 1; }
            else if (op == 1) { y += length; ++gapOpens; gapExtensions += length - 1; }
        }

        return (cigar, begin + r.TargetBegin, mismatches, gapOpens, gapExtensions);
    }

    /// <summary><c>bwa_paired_sw</c>: rescue of the mate of a confidently mapped end that is not properly paired.</summary>
    private void AlnPairedSw(AlnSeq[] p, AlnInsert ii, sbyte[] matrix)
    {
        const int MinMapq = 17;
        if (!((p[0].Mapq >= MinMapq || p[1].Mapq >= MinMapq) && (p[0].ExtraFlag & SamFpp) == 0)) return;
        var found = new (List<(int Length, int Op)> Cigar, long Begin, int Mismatches, int GapOpens, int GapExtensions)?[2];
        var adjust = new[] { 255, 255 };
        for (int k = 0; k < 2; ++k)
        {
            AlnSeq reference = p[1 - k], read = p[k];
            if (reference.Type == TypeNoMatch) continue;
            long a, b;
            byte[] seq;
            if (!reference.Reverse) // the mate is on the reverse strand, at larger coordinates
            {
                a = (long)(reference.Position + ii.Mean - 3 * ii.Std - read.Length * 1.5);
                b = (long)(a + 6 * ii.Std + 2 * read.Length);
                if (a < reference.Position + reference.Length) a = reference.Position + reference.Length;
                if (b > _lPac) b = _lPac;
                seq = read.Oriented(true);
            }
            else
            {
                a = (long)(reference.Position + reference.Length - ii.Mean - 3 * ii.Std - read.Length * 0.5);
                b = (long)(a + 6 * ii.Std + 2 * read.Length);
                if (a < 0) a = 0;
                if (unchecked((ulong)b > (ulong)reference.Position)) b = reference.Position;
                seq = read.Oriented(false);
            }

            found[k] = AlnMateSw(seq, a, b, matrix);
            if (found[k] is { } hit && read.Type != TypeNoMatch)
            {
                int clip = 0;
                if (hit.Cigar[0].Op == 3) clip += hit.Cigar[0].Length;
                if (hit.Cigar[^1].Op == 3) clip += hit.Cigar[^1].Length;
                int sOld = (int)((read.Mismatches * 9 + read.GapOpens * 13 + read.GapExtensions * 2) / 3.0 * 8.0 + .499);
                int sNew = (int)((hit.Mismatches * 9 + hit.GapOpens * 13 + hit.GapExtensions * 2 + clip * 3) / 3.0 * 8.0 + .499);
                sOld = (int)(sOld + -4.343 * Math.Log(ii.Prior / _lPac));
                sNew += (int)(-4.343 * Math.Log(.5 * StatisticsHelper.Erfc(Math.Sqrt(0.5) * 1.5) + .499));
                if (sOld < sNew) // reject the Smith-Waterman alignment
                {
                    adjust[k] = sNew - sOld;
                    found[k] = null;
                }
                else adjust[k] = sOld - sNew;
            }
        }

        int fix = -1, mapq = 0;
        if (found[0] != null && found[1] != null)
        {
            fix = p[0].Mapq < p[1].Mapq ? 0 : 1;
            mapq = Math.Abs(p[1].Mapq - p[0].Mapq);
        }
        else if (found[0] != null) { fix = 0; mapq = p[1].Mapq; }
        else if (found[1] != null) { fix = 1; mapq = p[0].Mapq; }

        if (fix < 0 || p[fix].Position == found[fix]!.Value.Begin) return;
        AlnSeq q = p[fix], pref = p[1 - fix];
        var sw = found[fix]!.Value;
        int tmp = pref.Mapq - q.Mapq / 2 - 8;
        if (tmp <= 0) tmp = 1;
        if (mapq > tmp) mapq = tmp;
        q.Mapq = pref.Mapq = mapq;
        q.SeQ = pref.SeQ = Math.Min(pref.SeQ, mapq);
        if (q.Mapq > adjust[fix]) q.Mapq = adjust[fix];
        if (q.SeQ > adjust[fix]) q.SeQ = adjust[fix];
        q.Cigar = sw.Cigar;
        q.Type = TypeMateSw;
        q.Position = sw.Begin;
        q.SeQ = pref.SeQ;
        q.Reverse = !pref.Reverse;
        q.Mismatches = sw.Mismatches;
        q.GapOpens = sw.GapOpens;
        q.GapExtensions = sw.GapExtensions;
        q.ExtraFlag |= SamFpp;
        pref.ExtraFlag |= SamFpp;
    }

    /// <summary>
    /// <c>bwa sampe index sai1 sai2 reads1 reads2</c> (BWA 0.7.17): insert-size estimate per batch of 262144 pairs, pairing of the hits, Smith-Waterman rescue of
    /// unmapped or discordant mates, and two SAM records per pair.
    /// </summary>
    /// <param name="first">The hits of <paramref name="reads1"/>.</param>
    /// <param name="reads1">The first reads.</param>
    /// <param name="second">The hits of <paramref name="reads2"/>.</param>
    /// <param name="reads2">The second reads, in the same order.</param>
    /// <param name="options">Options (<c>null</c> = defaults).</param>
    /// <exception cref="ArgumentException">The two files have different numbers of reads, or the names of a pair differ.</exception>
    public BwaSampeResult Sampe(BwaSai first, IReadOnlyList<BwaMemRead> reads1, BwaSai second, IReadOnlyList<BwaMemRead> reads2, BwaSampeOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(first);
        ArgumentNullException.ThrowIfNull(second);
        var o = options ?? new BwaSampeOptions();
        string? rg = ReadGroupId(new BwaMemSamOptions { ReadGroupLine = o.ReadGroupLine });
        var a = AlnReadSequences(reads1, first.Options);
        var b = AlnReadSequences(reads2, second.Options);
        CheckSai(first, a);
        CheckSai(second, b);
        if (a.Count != b.Count) throw new ArgumentException("The two read files hold different numbers of reads.", nameof(reads2));
        for (int i = 0; i < a.Count; i++)
            if (a[i].Name != b[i].Name) throw new ArgumentException($"paired reads have different names: \"{a[i].Name}\", \"{b[i].Name}\"", nameof(reads2));
        var gap = second.Options; // bwa keeps the options of the second .sai
        var sai = new[] { first, second };
        var reads = new[] { a, b };
        var random = new BwaLrand48(11);
        var matrix = BwaMemKsw.FillScoreMatrix(1, 3);
        var pairs = new List<(BwaMemSamRecord, BwaMemSamRecord)>(a.Count);
        var statistics = new List<BwaSampeInsertSize>();
        AlnInsert last = new();
        for (int from = 0, batch = 0; from < a.Count; from += AlnChunk, batch++)
        {
            int to = Math.Min(a.Count, from + AlnChunk);
            for (int i = from; i < to; i++)
                for (int j = 0; j < 2; ++j)
                {
                    var p = reads[j][i];
                    p.ExtraFlag |= SamFpd | (j == 0 ? SamFr1 : SamFr2);
                    AlnToSeq(sai[j].Hits[i], p, setMain: true, 0, random);
                    if (p.Type is TypeUnique or TypeRepeat) AlnMainPosition(p, AlnReadMaxDiff(gap, p.Length));
                }

            var ii = AlnInferInsert(a, b, from, to, o.ChimericPrior, _lPac);
            if (ii.Mean < 0.0 && last.Mean > 0.0) ii = last;
            if (o.DisableInsertSizeEstimate) ii = new AlnInsert { HighBayesian = ii.HighBayesian, Prior = ii.Prior };
            statistics.Add(new BwaSampeInsertSize(batch, ii.Mean < 0, ii.Low, ii.High, ii.HighBayesian, ii.Mean, ii.Std, ii.Prior));
            last = ii;

            for (int i = from; i < to; i++)
            {
                var p = new[] { a[i], b[i] };
                var hits = new[] { first.Hits[i], second.Hits[i] };
                if (p[0].Type is TypeUnique or TypeRepeat && p[1].Type is TypeUnique or TypeRepeat)
                {
                    long n0 = hits[0].Sum(h => h.L - h.K + 1), n1 = hits[1].Sum(h => h.L - h.K + 1);
                    if (n0 > o.MaxOccurrences || n1 > o.MaxOccurrences) continue; // as bwa: neither pairing nor XA
                    var positions = new List<(ulong X, ulong Y)>();
                    for (int j = 0; j < 2; ++j)
                        for (int k = 0; k < hits[j].Count; ++k)
                            for (long row = hits[j][k].K; row <= hits[j][k].L; ++row)
                            {
                                long position = AlnSaToPosition(row, p[j].Length + p[j].RefShift, out bool reverse);
                                positions.Add((unchecked((ulong)position), (ulong)(uint)k << 2 | (reverse ? 2UL : 0UL) | (ulong)(uint)j));
                            }

                    AlnPairing(p, hits, positions, o, gap.MismatchPenalty, ii);
                }

                if (o.MaxHitsDiscordant != 0 || o.MaxHits != 0)
                {
                    for (int j = 0; j < 2; ++j)
                    {
                        if (p[j].Type == TypeNoMatch) continue;
                        int maxMulti = o.MaxHits;
                        if ((p[j].ExtraFlag & SamFpp) == 0 && p[1 - j].Type != TypeNoMatch && p[j].Top1 + p[j].Top2 - 1 <= o.MaxHitsDiscordant)
                            maxMulti = o.MaxHitsDiscordant;
                        AlnToSeq(hits[j], p[j], setMain: false, maxMulti, random);
                        AlnMultiPositions(p[j]);
                    }
                }
            }

            for (int i = from; i < to; i++)
            {
                var p = new[] { a[i], b[i] };
                if (o.SmithWaterman && ii.Mean >= 0.0) AlnPairedSw(p, ii, matrix);
                AlnRefineGapped(p[0], matrix);
                AlnRefineGapped(p[1], matrix);
                if (p[0].Barcode.Length != 0 || p[1].Barcode.Length != 0) p[0].Barcode = p[1].Barcode = p[0].Barcode + p[1].Barcode;
                var one = AlnRecord(p[0], p[1], gap.EffectiveMaxTop2, rg, o.OmitOptionalFields);
                var two = AlnRecord(p[1], p[0], gap.EffectiveMaxTop2, rg, o.OmitOptionalFields);
                pairs.Add((one, two));
            }
        }

        return new BwaSampeResult(pairs, statistics);
    }
}
