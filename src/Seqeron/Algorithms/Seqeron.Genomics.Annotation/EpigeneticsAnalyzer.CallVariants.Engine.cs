using System.Globalization;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Annotation;

// EPIGEN-CHROM-001 — the engine of `macs3 callvar` (see EpigeneticsAnalyzer.CallVariants.cs): read alignments from SAM text (BAM.py __fw_binary_parse,
// ReadAlignment.py), the per-peak collection (RACollection.py), the per-position allele statistics (PosReadsInfo.py) and the likelihood models (VariantStat.py).
public static partial class EpigeneticsAnalyzer
{
    private const double CallvarLn10 = 2.3025850929940458;
    private const double CallvarLn10Tenth = 0.23025850929940458;

    private sealed class CallvarSettings(CallVariantsOptions options)
    {
        public int MinBaseQuality { get; } = options.MinBaseQuality;
        public float Top2AllelesMinRatio { get; } = (float)options.Top2AllelesMinRatio;
        public int MinAlternativeAlleleCount { get; } = options.MinAlternativeAlleleCount;
        public float MaxAlleleRatio { get; } = (float)options.MaxAlleleRatio;
        public int MinHomozygousGq { get; } = (int)options.MinHomozygousGenotypeQuality;
        public int MinHeterozygousGq { get; } = (int)options.MinHeterozygousGenotypeQuality;
    }

    #region SAM text -> ReadAlignment

    private const string CallvarCigarCodes = "MIDNSHP=X";
    // htslib seq_nt16_table: "=ACMGRSVTWYHKDBN" for both cases, everything else N
    private static int Nt16Code(char c)
    {
        int index = CallvarBamBases.IndexOf(SequenceCase.ToUpperAscii(c));
        return index < 0 ? 15 : index;
    }

    private const string CallvarBamBases = "=ACMGRSVTWYHKDBN";

    private sealed class CallvarAlignment
    {
        public int Lpos { get; init; }
        public int Rpos { get; init; }
        public int Strand { get; init; }
        public int[] Cigar { get; init; } = [];   // length << 4 | operation
        public byte[] Seq { get; init; } = [];
        public byte[] Qual { get; init; } = [];
        public byte[] Md { get; init; } = [];
        public int Edits { get; init; }
        public string? Error { get; init; }       // the reason MACS3 raises while parsing the record (the peak is then skipped)

        public int Length => Qual.Length;

        /// <summary><c>ReadAlignment.get_REFSEQ</c>: the reference bases under the alignment, from SEQ, CIGAR and MD.</summary>
        public List<byte> ReferenceSequence()
        {
            var seq = new List<byte>(Seq);
            int ind = 0;
            foreach (int i in Cigar)
            {
                int op = i & 15, length = i >> 4;
                if (op is 2 or 5 or 6)
                    continue;
                if (op is 0 or 7 or 8)
                    ind += length;
                else if (op is 1 or 4)
                    SliceAssign(seq, ind, ind + length, []);
            }

            ind = 0;
            var digits = new System.Text.StringBuilder();
            bool inDeletion = false;
            foreach (byte c in Md)
            {
                if (c is > 47 and < 58)
                {
                    inDeletion = false;
                    digits.Append((char)c);
                }
                else if (c is > 64 and < 91 && !inDeletion)
                {
                    ind += ParseMdNumber(digits);
                    if (ind < 0 || ind >= seq.Count)
                        throw new InvalidDataException("MD does not fit the read.");
                    seq[ind] = c;
                    ind++;
                    digits.Clear();
                }
                else if (c is > 64 and < 91)
                {
                    SliceAssign(seq, ind, ind, [c]);
                    ind++;
                }
                else if (c == 94)
                {
                    inDeletion = true;
                    ind += ParseMdNumber(digits);
                    digits.Clear();
                }
                else
                {
                    throw new InvalidDataException("Don't understand this operator in MD.");
                }
            }

            return seq;
        }

        private static int ParseMdNumber(System.Text.StringBuilder digits) =>
            digits.Length > 0 && int.TryParse(digits.ToString(), NumberStyles.None, CultureInfo.InvariantCulture, out int value)
                ? value
                : throw new InvalidDataException("Empty number in MD.");

        /// <summary><c>ReadAlignment.get_variant_bq_by_ref_pos</c>: the allele at the reference position (a base, <c>*</c> for a deletion, or the base followed by the inserted bases), its first quality, and whether it sits at a read tip.</summary>
        public (string Allele, int Quality, bool Tip) VariantAt(int refPos)
        {
            int res = refPos - Lpos;
            int p = 0, pos = 0;
            var allele = new System.Text.StringBuilder();
            int quality = 0;
            bool first = true;
            for (int m = 0; m < Cigar.Length; m++)
            {
                int op = Cigar[m] & 15, opLength = Cigar[m] >> 4;
                if (op is 0 or 7 or 8)
                {
                    if (res < opLength - 1)
                    {
                        p += res;
                        pos = p;
                        allele.Append((char)Seq[p]);
                        quality = Qual[p];
                        first = false;
                        break;
                    }

                    if (res == opLength - 1)
                    {
                        p += res;
                        pos = p;
                        allele.Append((char)Seq[p]);
                        quality = Qual[p];
                        first = false;
                        if (m + 1 == Cigar.Length)
                            break;
                        int next = Cigar[m + 1];
                        if ((next & 15) == 1)
                        {
                            for (int n = 0; n < (next >> 4); n++)
                            {
                                p++;
                                allele.Append((char)Seq[p]);
                            }
                        }

                        break;
                    }

                    p += opLength;
                    res -= opLength;
                }
                else if (op is 2 or 3)
                {
                    if (res < opLength)
                    {
                        pos = p;
                        allele.Append('*');
                        quality = 93;
                        first = false;
                        break;
                    }

                    res -= opLength;
                }
                else if (op is 1 or 4)
                {
                    p += opLength;
                }
            }

            if (first)
                throw new InvalidDataException("Position outside of the alignment.");
            return (allele.ToString(), quality, pos == 0 || pos == Length - 1);
        }
    }

    // Python slice assignment seq[start:stop] = replacement, with its clamping of the indices.
    private static void SliceAssign(List<byte> seq, int start, int stop, IReadOnlyList<byte> replacement)
    {
        start = Math.Clamp(start, 0, seq.Count);
        stop = Math.Clamp(stop, 0, seq.Count);
        if (stop < start)
            stop = start;
        seq.RemoveRange(start, stop - start);
        seq.InsertRange(start, replacement);
    }

    private sealed class CallvarAlignments
    {
        private readonly Dictionary<string, List<CallvarAlignment>> reads = new(StringComparer.Ordinal);

        public List<string> References { get; } = [];

        public static CallvarAlignments Parse(IEnumerable<string> lines)
        {
            var result = new CallvarAlignments();
            bool declared = false;
            var lastPosition = new Dictionary<string, int>(StringComparer.Ordinal);
            int lastReference = -1;
            foreach (var raw in lines)
            {
                var line = raw.TrimEnd('\r');
                if (line.Length == 0)
                    continue;
                if (line[0] == '@')
                {
                    if (line.StartsWith("@SQ", StringComparison.Ordinal))
                    {
                        string? name = line.Split('\t').Skip(1).FirstOrDefault(f => f.StartsWith("SN:", StringComparison.Ordinal))?[3..];
                        if (name != null)
                        {
                            result.References.Add(name);
                            declared = true;
                        }
                    }

                    continue;
                }

                var f = line.Split('\t');
                if (f.Length < 11)
                    throw new FormatException($"SAM record has fewer than 11 fields: '{line}'.");
                int flag = ParseInt(f[1], line);
                int position = ParseInt(f[3], line);
                int mapq = ParseInt(f[4], line);
                string reference = f[2];
                if (reference != "*")
                {
                    int index = result.References.IndexOf(reference);
                    if (index < 0)
                    {
                        if (declared)
                            throw new FormatException($"Reference '{reference}' is not in the @SQ header lines.");
                        result.References.Add(reference);
                        index = result.References.Count - 1;
                    }

                    if (index < lastReference || (index == lastReference && position < lastPosition[reference]))
                        throw new FormatException("The alignments are not sorted by coordinate.");
                    lastReference = index;
                    lastPosition[reference] = position;
                }

                if ((flag & 4) != 0 || (flag & 512) != 0 || (flag & 256) != 0 || (flag & 2048) != 0)
                    continue;
                if ((flag & 1) != 0 && ((flag & 2) == 0 || (flag & 8) != 0))
                    continue;
                if (mapq < 1 || mapq == 255)
                    continue;
                if (reference == "*" || position < 1)
                    throw new FormatException($"A mapped record needs RNAME and POS: '{line}'.");
                if (!Cigar.TryParse(f[5], out var operations, out string? cigarError) || operations.Count == 0)
                    throw new FormatException($"SAM record with an invalid CIGAR ({cigarError}): '{line}'.");

                var alignment = Build(f, flag, position - 1, operations, line);
                if (!result.reads.TryGetValue(reference, out var list))
                    result.reads[reference] = list = [];
                list.Add(alignment);
            }

            return result;
        }

        private static CallvarAlignment Build(string[] f, int flag, int leftmost, IReadOnlyList<CigarOperation> operations, string line)
        {
            var cigar = new int[operations.Count];
            int rightmost = leftmost;
            for (int i = 0; i < cigar.Length; i++)
            {
                int op = CallvarCigarCodes.IndexOf(operations[i].Operation);
                cigar[i] = (operations[i].Length << 4) | op;
                if (op is 0 or 2 or 3 or 7 or 8)
                    rightmost += operations[i].Length;
            }

            string sequence = f[9], qualities = f[10];
            string? error = null;
            byte[] seq = [];
            byte[] qual = [];
            if (sequence == "*")
            {
                error = "SEQ is empty.";
            }
            else
            {
                var bases = new List<byte>(sequence.Length + 1);
                foreach (char c in sequence)
                    bases.Add((byte)CallvarBamBases[Nt16Code(c)]);
                // the BAM nibble padding of an odd length is '='; MACS3 removes a last '=' and asserts that SEQ and QUAL agree
                if (bases.Count % 2 == 1)
                    bases.Add((byte)'=');
                if (bases[^1] == (byte)'=')
                    bases.RemoveAt(bases.Count - 1);
                seq = bases.ToArray();
                if (qualities == "*")
                {
                    qual = Enumerable.Repeat((byte)255, sequence.Length).ToArray();
                }
                else
                {
                    if (qualities.Length != sequence.Length)
                        throw new FormatException($"SEQ and QUAL lengths differ: '{line}'.");
                    qual = qualities.Select(c => (byte)(c - 33)).ToArray();
                }

                if (seq.Length != qual.Length)
                    error = "Lengths of seq and qual are not consistent!";
            }

            string? md = f.Skip(11).FirstOrDefault(t => t.StartsWith("MD:Z:", StringComparison.Ordinal));
            if (error == null && md == null)
                error = "The MD tag is missing.";
            byte[] mdBytes = md == null ? [] : System.Text.Encoding.Latin1.GetBytes(md[5..]);

            int edits = 0;
            foreach (int i in cigar)
            {
                if ((i & 15) is 1 or 4)
                    edits += i >> 4;
            }

            foreach (byte c in mdBytes)
            {
                if (c is > 64 and < 91)
                    edits++;
            }

            return new CallvarAlignment
            {
                Lpos = leftmost, Rpos = rightmost, Strand = (flag & 16) != 0 ? 1 : 0, Cigar = cigar, Seq = seq, Qual = qual, Md = mdBytes, Edits = edits, Error = error,
            };
        }

        /// <summary><c>BAMaccessor.get_reads_in_region</c> on the records of one chromosome: reads with rpos &gt; left up to the first read starting after right, consecutive identical reads capped at <paramref name="maxDuplicates"/>.</summary>
        public List<CallvarAlignment> ReadsInRegion(string chromosome, int left, int right, int maxDuplicates)
        {
            if (!References.Contains(chromosome))
                throw new InvalidDataException($"{chromosome} is not a reference of this file.");
            var result = new List<CallvarAlignment>();
            if (!reads.TryGetValue(chromosome, out var list))
                return result;
            CallvarAlignment? previous = null;
            int duplicates = 0;
            foreach (var read in list)
            {
                if (read.Error != null)
                    throw new InvalidDataException(read.Error);
                if (read.Lpos > right)
                    break;
                if (read.Rpos > left)
                {
                    if (previous != null && previous.Lpos == read.Lpos && previous.Rpos == read.Rpos && previous.Strand == read.Strand && previous.Cigar.AsSpan().SequenceEqual(read.Cigar))
                        duplicates++;
                    else
                        duplicates = 1;
                    if (duplicates <= maxDuplicates)
                        result.Add(read);
                    previous = read;
                }
            }

            return result;
        }
    }

    #endregion

    #region RACollection

    private sealed class CallvarCollection
    {
        private readonly List<CallvarAlignment>[] lists;

        public int Left { get; }
        public int Right { get; }
        public byte[] PeakReference { get; }

        /// <summary><c>peak_refseq_ext</c>: the reference rebuilt from the reads between <see cref="ReadsLeft"/> and <see cref="ReadsRight"/> (the peak extended to every read).</summary>
        public byte[] ExtendedReference { get; }

        public int ReadsLeft { get; }
        public int ReadsRight { get; }
        public IReadOnlyList<CallvarAlignment> Treatment => lists[0];
        public IReadOnlyList<CallvarAlignment> Control => lists[1];

        public CallvarCollection(string chromosome, int left, int right, List<CallvarAlignment> treatment, List<CallvarAlignment> control)
        {
            Chromosome = chromosome;
            Left = left;
            Right = right;
            lists = [treatment.OrderBy(r => r.Lpos).ToList(), control.OrderBy(r => r.Lpos).ToList()];
            int readsLeft = lists[0].Min(r => r.Lpos), readsRight = lists[0].Max(r => r.Rpos);
            if (lists[1].Count > 0)
            {
                readsLeft = Math.Min(readsLeft, lists[1].Min(r => r.Lpos));
                readsRight = Math.Max(readsRight, lists[1].Max(r => r.Rpos));
            }

            ReadsLeft = readsLeft;
            ReadsRight = readsRight;
            int start = Math.Min(readsLeft, left), end = Math.Max(readsRight, right);
            var extended = new List<byte>(Enumerable.Repeat((byte)'N', end - start));
            Fill(extended, lists[0], start);
            if (lists[1].Count > 0)
                Fill(extended, lists[1], start);
            int from = Math.Clamp(left - start, 0, extended.Count), to = Math.Clamp(right - start, from, extended.Count);
            PeakReference = extended.GetRange(from, to - from).ToArray();
            ExtendedReference = [.. extended];
        }

        public string Chromosome { get; }

        // RACollection.__fill_refseq: the reference text of a read is written when the next read starts beyond the end of the last filled one
        private static void Fill(List<byte> seq, List<CallvarAlignment> reads, int start)
        {
            int previousRight = reads[0].Lpos;
            for (int i = 0; i < reads.Count; i++)
            {
                if (reads[i].Lpos > previousRight)
                {
                    var read = reads[i - 1];
                    int ind = read.Lpos - start;
                    SliceAssign(seq, ind, ind + read.Rpos - read.Lpos, read.ReferenceSequence());
                    previousRight = read.Rpos;
                }
            }

            var last = reads[^1];
            int lastIndex = last.Lpos - start;
            SliceAssign(seq, lastIndex, lastIndex + last.Rpos - last.Lpos, last.ReferenceSequence());
        }

        /// <summary><c>RACollection.remove_outliers</c>: reads whose edit count exceeds the (1 − percent %) quantile position of all edit counts are dropped.</summary>
        public void RemoveOutliers(int percent)
        {
            var edits = lists.SelectMany(l => l).Select(r => r.Edits).Order().ToList();
            double fraction = 1 - percent * .01;
            int highest = edits[(int)(edits.Count * fraction)];
            for (int i = 0; i < lists.Length; i++)
                lists[i] = lists[i].Where(r => r.Edits <= highest).ToList();
        }

        public CallvarPosInfo GetPosReadsInfo(int refPos, string refAllele, int minQuality)
        {
            var info = new CallvarPosInfo(refAllele);
            foreach (var read in lists[0])
            {
                if (read.Lpos <= refPos && read.Rpos > refPos)
                {
                    var (allele, quality, tip) = read.VariantAt(refPos);
                    info.AddTreatment(allele, quality, read.Strand, tip, minQuality);
                }
            }

            foreach (var read in lists[1])
            {
                if (read.Lpos <= refPos && read.Rpos > refPos)
                {
                    var (allele, quality, _) = read.VariantAt(refPos);
                    info.AddControl(allele, quality, minQuality);
                }
            }

            return info;
        }
    }

    #endregion

    #region PosReadsInfo

    private sealed class CallvarAlleleCounts
    {
        public List<int> TreatmentQualities = [];
        public List<int> ControlQualities = [];
        public int Treatment;
        public int Control;
        public int Total;
        public int PlusStrand;
        public int MinusStrand;
        public int Tips;

        public void ClearReads()
        {
            TreatmentQualities = [];
            ControlQualities = [];
            Treatment = 0;
            Control = 0;
            Total = 0;
            Tips = 0;
        }
    }

    private sealed class CallvarPosInfo
    {
        private readonly string reference;
        private readonly Dictionary<string, CallvarAlleleCounts> alleles = new(StringComparer.Ordinal);
        private readonly List<string> order = [];

        private string top1 = string.Empty, top2 = string.Empty;
        private string type = string.Empty, mutationType = string.Empty, genotype = "unsure", alternate = ".";
        private double lnLHomoMajor, lnLHomoMinor, lnLHeterNoAs, lnLHeterAs;
        private double bicHomoMajor, bicHomoMinor, bicHeterNoAs, bicHeterAs, deltaBic, pl00, pl01, pl11, gq;

        public bool FilterOut { get; private set; }

        public CallvarPosInfo(string referenceAllele)
        {
            reference = referenceAllele;
            // dict literal {ref: .., 'A': .., 'C': .., 'G': .., 'T': .., 'N': .., '*': ..}: the reference first, then the others in this order
            foreach (string key in new[] { referenceAllele, "A", "C", "G", "T", "N", "*" })
                Ensure(key);
        }

        private CallvarAlleleCounts Ensure(string allele)
        {
            if (!alleles.TryGetValue(allele, out var counts))
            {
                alleles[allele] = counts = new CallvarAlleleCounts();
                order.Add(allele);
            }

            return counts;
        }

        public int TreatmentDepth => alleles.Values.Sum(a => a.Treatment);

        public void AddTreatment(string allele, int quality, int strand, bool tip, int minQuality)
        {
            if (quality <= minQuality)
                return;
            var counts = Ensure(allele);
            counts.TreatmentQualities.Add(quality);
            counts.Treatment++;
            counts.Total++;
            if (strand == 0)
                counts.PlusStrand++;
            else
                counts.MinusStrand++;
            if (tip)
                counts.Tips++;
        }

        public void AddControl(string allele, int quality, int minQuality)
        {
            if (quality <= minQuality)
                return;
            var counts = Ensure(allele);
            counts.ControlQualities.Add(quality);
            counts.Control++;
            counts.Total++;
        }

        /// <summary><c>PosReadsInfo.update_top_alleles</c>.</summary>
        public void UpdateTopAlleles(CallvarSettings s)
        {
            // sorted(n_reads, key=n_reads_T.get, reverse=True)[:2]: stable, ties keep the dictionary order
            var ranked = order.Select((a, i) => (Allele: a, Index: i)).OrderByDescending(x => alleles[x.Allele].Treatment).ThenBy(x => x.Index).Select(x => x.Allele).ToList();
            top1 = ranked[0];
            top2 = ranked[1];
            var a1 = alleles[top1];
            var a2 = alleles[top2];
            if (a1.Treatment + a2.Treatment == 0)
            {
                FilterOut = true;
                return;
            }

            if (top1.Length == 1 && top2.Length == 1
                && ((top2 != reference && a2.Treatment - a2.Tips < s.MinAlternativeAlleleCount)
                    || (double)a1.Treatment / (a1.Treatment + a2.Treatment) > s.MaxAlleleRatio))
            {
                a2.ClearReads();
                if (top1 != reference && a1.Treatment - a1.Tips < s.MinAlternativeAlleleCount)
                    a1.ClearReads();
            }

            if (a1.Treatment + a2.Treatment == 0)
            {
                FilterOut = true;
                return;
            }

            float ratio = (float)((double)(a1.Total + a2.Total) / alleles.Values.Sum(a => a.Total));
            if (ratio < s.Top2AllelesMinRatio)
            {
                FilterOut = true;
                return;
            }

            if (top1 == reference && a2.Total == 0)
            {
                type = "homo_ref";
                FilterOut = true;
            }
        }

        public void ApplyGenotypeQualityCutoff(int minHomozygous, int minHeterozygous)
        {
            if (FilterOut)
                return;
            if (type.StartsWith("homo", StringComparison.Ordinal) && gq < minHomozygous)
                FilterOut = true;
            else if (type.StartsWith("heter", StringComparison.Ordinal) && gq < minHeterozygous)
                FilterOut = true;
        }

        /// <summary><c>PosReadsInfo.call_GT</c>.</summary>
        public void CallGenotype(float maxAlleleRatio)
        {
            if (FilterOut)
                return;
            var a1 = alleles[top1];
            var a2 = alleles[top2];
            int[] t1 = a1.TreatmentQualities.ToArray(), c1 = a1.ControlQualities.ToArray();
            int[] t2 = a2.TreatmentQualities.ToArray(), c2 = a2.ControlQualities.ToArray();
            (lnLHomoMajor, bicHomoMajor) = ModelHomozygous(t1, c1, t2, c2);
            (lnLHomoMinor, bicHomoMinor) = ModelHomozygous(t2, c2, t1, c1);
            (lnLHeterNoAs, bicHeterNoAs) = ModelHeterozygousNoAs(t1, c1, t2, c2);
            (lnLHeterAs, bicHeterAs) = ModelHeterozygousAs(t1, c1, t2, c2, maxAlleleRatio);

            if (top1 != reference && a2.Total == 0)
            {
                // no minor allele at all: 1/1 when it passes the BIC test (delta BIC >= 2)
                deltaBic = Math.Min(Math.Min(bicHeterNoAs, bicHeterAs), bicHomoMinor) - bicHomoMajor;
                if (deltaBic < 2)
                {
                    FilterOut = true;
                    return;
                }

                type = "homo";
                genotype = "1/1";
                pl00 = -10.0 * lnLHomoMinor / CallvarLn10;
                pl01 = -10.0 * Math.Max(lnLHeterNoAs, lnLHeterAs) / CallvarLn10;
                pl11 = -10.0 * lnLHomoMajor / CallvarLn10;
                pl00 = PythonMaxZero(pl00 - pl11);
                pl01 = PythonMaxZero(pl01 - pl11);
                pl11 = 0;
                gq = Math.Min(pl00, pl01);
                alternate = top1;
            }
            else
            {
                if (reference != top1 && bicHomoMajor + 2 <= bicHomoMinor && bicHomoMajor + 2 <= bicHeterNoAs && bicHomoMajor + 2 <= bicHeterAs)
                {
                    type = "homo";
                    deltaBic = Math.Min(Math.Min(bicHeterNoAs, bicHeterAs), bicHomoMinor) - bicHomoMajor;
                    genotype = "1/1";
                    alternate = top1;
                    pl00 = -10.0 * lnLHomoMinor / CallvarLn10;
                    pl01 = -10.0 * Math.Max(lnLHeterNoAs, lnLHeterAs) / CallvarLn10;
                    pl11 = -10.0 * lnLHomoMajor / CallvarLn10;
                    pl00 -= pl11;
                    pl01 -= pl11;
                    pl11 = 0;
                    gq = Math.Min(pl00, pl01);
                }
                else if (bicHeterNoAs + 2 <= bicHomoMajor && bicHeterNoAs + 2 <= bicHomoMinor && bicHeterNoAs + 2 <= bicHeterAs)
                {
                    type = "heter_noAS";
                    deltaBic = Math.Min(bicHomoMajor, bicHomoMinor) - bicHeterNoAs;
                    HeterozygousLikelihoods(lnLHeterNoAs);
                }
                else if (bicHeterAs + 2 <= bicHomoMajor && bicHeterAs + 2 <= bicHomoMinor && bicHeterAs + 2 <= bicHeterNoAs)
                {
                    type = "heter_AS";
                    deltaBic = Math.Min(bicHomoMajor, bicHomoMinor) - bicHeterAs;
                    HeterozygousLikelihoods(lnLHeterAs);
                }
                else if (bicHeterAs + 2 <= bicHomoMajor && bicHeterAs + 2 <= bicHomoMinor)
                {
                    type = "heter_unsure";
                    deltaBic = Math.Min(bicHomoMajor, bicHomoMinor) - Math.Max(bicHeterAs, bicHeterNoAs);
                    HeterozygousLikelihoods(Math.Max(lnLHeterNoAs, lnLHeterAs));
                }
                else if (reference == top1 && bicHomoMajor < bicHomoMinor && bicHomoMajor < bicHeterNoAs && bicHomoMajor < bicHeterAs)
                {
                    type = "homo_ref";
                    genotype = "0/0";
                    FilterOut = true;
                }
                else
                {
                    type = "unsure";
                    FilterOut = true;
                }

                if (type.StartsWith("heter", StringComparison.Ordinal))
                {
                    if (reference == top1)
                    {
                        alternate = top2;
                        genotype = "0/1";
                    }
                    else if (reference == top2)
                    {
                        alternate = top1;
                        genotype = "0/1";
                    }
                    else
                    {
                        alternate = top1 + "," + top2;
                        genotype = "1/2";
                    }
                }
            }

            mutationType = string.Join(',', alternate.Split(',').Select(MutationTypeOf));
        }

        private static string MutationTypeOf(string allele)
        {
            if (allele == "*")
                return "Deletion";
            return allele.Length > 1 ? "Insertion" : "SNV";
        }

        private void HeterozygousLikelihoods(double lnLHeter)
        {
            pl00 = -10.0 * lnLHomoMinor / CallvarLn10;
            pl01 = -10.0 * lnLHeter / CallvarLn10;
            pl11 = -10.0 * lnLHomoMajor / CallvarLn10;
            pl00 -= pl01;
            pl11 -= pl01;
            pl01 = 0;
            gq = Math.Min(pl00, pl11);
        }

        // max(0, x) of Python: 0 unless x is larger
        private static double PythonMaxZero(double x) => x > 0 ? x : 0;

        /// <summary><c>PosReadsInfo.toVariant</c>: the Variant constructor converts GQ and PL to <c>int</c> (truncation) and the BIC / AR members to <c>float</c>.</summary>
        public PeakVariant ToVariant(string chromosome, int position)
        {
            var a1 = alleles[top1];
            var a2 = alleles[top2];
            return new PeakVariant(
                chromosome, position, reference, alternate, (int)gq, ".", type, mutationType, top1, top2,
                alleles.Values.Sum(a => a.Treatment), alleles.Values.Sum(a => a.Control), a1.Treatment, a2.Treatment, a1.Control, a2.Control,
                a1.PlusStrand, a2.PlusStrand, a1.MinusStrand, a2.MinusStrand, (float)deltaBic, (float)bicHomoMajor, (float)bicHomoMinor, (float)bicHeterNoAs, (float)bicHeterAs,
                (float)((double)a1.Treatment / (a1.Treatment + a2.Treatment)), genotype, alleles.Values.Sum(a => a.Total), (int)pl00, (int)pl01, (int)pl11);
        }
    }

    #endregion

    #region VariantStat

    private static (double LnL, double Bic) ModelHomozygous(int[] top1Treatment, int[] top1Control, int[] top2Treatment, int[] top2Control)
    {
        double lnL = 0;
        foreach (int q in top1Treatment)
            lnL += StatisticsHelper.Log1P(-Math.Exp(-q * CallvarLn10Tenth));
        foreach (int q in top1Control)
            lnL += StatisticsHelper.Log1P(-Math.Exp(-q * CallvarLn10Tenth));
        foreach (int q in top2Treatment)
            lnL += Math.Log(Math.Exp(-q * CallvarLn10Tenth));
        foreach (int q in top2Control)
            lnL += Math.Log(Math.Exp(-q * CallvarLn10Tenth));
        return (lnL, -2 * lnL);
    }

    private static (double LnL, double Bic) ModelHeterozygousNoAs(int[] top1Treatment, int[] top1Control, int[] top2Treatment, int[] top2Control)
    {
        double lnL = 0, bic = 0;
        int treatment = top1Treatment.Length + top2Treatment.Length;
        if (treatment == 0)
            throw new InvalidOperationException("Total number of treatment reads is 0!");
        double lnLTreatment = GreedyNoAs(top1Treatment.Length, top2Treatment.Length, treatment, top1Treatment, top2Treatment);
        lnL += lnLTreatment;
        bic += -2 * lnLTreatment;
        int control = top1Control.Length + top2Control.Length;
        if (control != 0)
        {
            double lnLControl = GreedyNoAs(top1Control.Length, top2Control.Length, control, top1Control, top2Control);
            lnL += lnLControl;
            bic += -2 * lnLControl;
        }

        bic += control == 0 ? Math.Log(treatment) : Math.Log(treatment) + Math.Log(control);
        return (lnL, bic);
    }

    private static (double LnL, double Bic) ModelHeterozygousAs(int[] top1Treatment, int[] top1Control, int[] top2Treatment, int[] top2Control, float maxAlleleRatio)
    {
        double lnL = 0, bic = 0;
        int treatment = top1Treatment.Length + top2Treatment.Length;
        if (treatment == 0)
            throw new InvalidOperationException("Total number of treatment reads is 0!");
        double lnLTreatment = GreedyAs(top1Treatment.Length, top2Treatment.Length, treatment, top1Treatment, top2Treatment, maxAlleleRatio);
        lnL += lnLTreatment;
        bic += -2 * lnLTreatment;
        int control = top1Control.Length + top2Control.Length;
        if (control != 0)
        {
            // the control is assumed to have no allele preference
            double lnLControl = GreedyNoAs(top1Control.Length, top2Control.Length, control, top1Control, top2Control);
            lnL += lnLControl;
            bic += -2 * lnLControl;
        }

        bic += control == 0 ? 2 * Math.Log(treatment) : 2 * Math.Log(treatment) + Math.Log(control);
        return (lnL, bic);
    }

    // GreedyMaxFunctionAS: the maximum of the log likelihood over k (read counts of the top1 allele) by hill climbing from k0 = m; only the likelihood is used.
    private static double GreedyAs(int m, int n, int tn, int[] me, int[] ne, float maxAlleleRatio)
    {
        if (tn == 1)
        {
            double dl = CalculateLn(m, n, tn, me, ne, 0, 0);
            double dr = CalculateLn(m, n, tn, me, ne, 1, 1);
            return dl > dr ? dl : dr;
        }

        if (m == 0)
            return CalculateLn(m, n, tn, me, ne, 0, m, maxAlleleRatio);
        if (m == tn)
            return CalculateLn(m, n, tn, me, ne, 1, m, maxAlleleRatio);

        int k0 = m;
        double d0 = CalculateLn(m, n, tn, me, ne, (double)k0 / tn, k0, maxAlleleRatio);
        double d1l = CalculateLn(m, n, tn, me, ne, (double)(k0 - 1) / tn, k0 - 1, maxAlleleRatio);
        double d1r = CalculateLn(m, n, tn, me, ne, (double)(k0 + 1) / tn, k0 + 1, maxAlleleRatio);
        if (d0 > d1l - 1e-8 && d0 > d1r - 1e-8)
            return d0;
        if (d1l > d0)
        {
            double dold = d1l;
            int kold = k0 - 1;
            while (kold > 1)
            {
                int knew = kold - 1;
                double dnew = CalculateLn(m, n, tn, me, ne, (double)knew / tn, knew, maxAlleleRatio);
                if (dnew - 1e-8 < dold)
                    break;
                kold = knew;
                dold = dnew;
            }

            return dold;
        }

        if (d1r > d0)
        {
            double dold = d1r;
            int kold = k0 + 1;
            while (kold < tn - 1)
            {
                int knew = kold + 1;
                double dnew = CalculateLn(m, n, tn, me, ne, (double)knew / tn, knew, maxAlleleRatio);
                if (dnew - 1e-8 < dold)
                    break;
                kold = knew;
                dold = dnew;
            }

            return dold;
        }

        throw new InvalidOperationException("error in GreedyMaxFunctionAS");
    }

    // GreedyMaxFunctionNoAS: the same with the allele ratio fixed to 0.5.
    private static double GreedyNoAs(int m, int n, int tn, int[] me, int[] ne)
    {
        const double background = 0.5;
        if (tn == 1)
        {
            double dl = CalculateLn(m, n, tn, me, ne, background, 0);
            double dr = CalculateLn(m, n, tn, me, ne, background, 1);
            return dl > dr ? dl : dr;
        }

        if (m == 0 || m == tn)
            return CalculateLn(m, n, tn, me, ne, background, m);

        int k0 = m;
        double d0 = CalculateLn(m, n, tn, me, ne, background, k0);
        double d1l = CalculateLn(m, n, tn, me, ne, background, k0 - 1);
        double d1r = CalculateLn(m, n, tn, me, ne, background, k0 + 1);
        if (d0 > d1l - 1e-8 && d0 > d1r - 1e-8)
            return d0;
        if (d1l > d0)
        {
            double dold = d1l;
            int kold = k0 - 1;
            while (kold >= 1)
            {
                int knew = kold - 1;
                double dnew = CalculateLn(m, n, tn, me, ne, background, knew);
                if (dnew - 1e-8 < dold)
                    break;
                kold = knew;
                dold = dnew;
            }

            return dold;
        }

        if (d1r > d0)
        {
            double dold = d1r;
            int kold = k0 + 1;
            while (kold <= tn - 1)
            {
                int knew = kold + 1;
                double dnew = CalculateLn(m, n, tn, me, ne, background, knew);
                if (dnew - 1e-8 < dold)
                    break;
                kold = knew;
                dold = dnew;
            }

            return dold;
        }

        throw new InvalidOperationException("error in GreedyMaxFunctionNoAS");
    }

    // calculate_ln: binomial log likelihood of k top1 reads out of tn at allele ratio r (clipped to [1 - max, max], single precision max) plus the quality terms.
    private static double CalculateLn(int m, int n, int tn, int[] me, int[] ne, double r, int k, float maxAllowedRatio = 0.99f)
    {
        double lnL = 0;
        float oneMinusMax = 1f - maxAllowedRatio;
        if (r > maxAllowedRatio || r < oneMinusMax)
            lnL += (k * Math.Log(maxAllowedRatio)) + ((tn - k) * Math.Log(oneMinusMax));
        else
            lnL += (k * Math.Log(r)) + ((tn - k) * Math.Log(1 - r));

        if (k != 0 && k != tn && k <= tn / 2.0)
        {
            for (int i = 0; i < k; i++)
                lnL += Math.Log((double)(tn - i) / (k - i));
        }
        else if (k != 0 && k != tn)
        {
            for (int i = 0; i < tn - k; i++)
                lnL += Math.Log((double)(tn - i) / (tn - k - i));
        }

        for (int i = 0; i < m; i++)
        {
            double e = Math.Exp(-me[i] * CallvarLn10Tenth);
            lnL += Math.Log(((1 - e) * ((double)k / tn)) + (e * (1 - ((double)k / tn))));
        }

        for (int i = 0; i < n; i++)
        {
            double e = Math.Exp(-ne[i] * CallvarLn10Tenth);
            lnL += Math.Log(((1 - e) * (1 - ((double)k / tn))) + (e * ((double)k / tn)));
        }

        return lnL;
    }

    #endregion
}
