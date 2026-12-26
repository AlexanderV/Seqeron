// Port of the point-mutation model of NCBI AMRFinderPlus 4.2.22 (seq.cpp Mutation, alignment.cpp AmrMutation / SeqChange /
// Alignment::setSeqChanges / refMutation2refSeq_pos; public domain, National Center for Biotechnology Information), used by
// amr_report (protein mutations, susceptible proteins) and dna_mutation (nucleotide mutations).
using System.Globalization;

namespace Seqeron.Genomics.Metagenomics;

public static partial class MetagenomicsAnalyzer
{
    private const int AmrNoIndex = -1;
    private const string AmrTerminatorWord = "Ter";   // Mutation::terminatorWord (PD-5423)
    private const double AmrNeighborhoodMismatchMax = 0.04; // SeqChange::finishPos (PD-3191)

    /// <summary>seq.hpp Mutation + alignment.hpp AmrMutation: one row of AMRProt-mutation.tsv or AMR_DNA-&lt;organism&gt;.tsv.</summary>
    private sealed class AmrMutation
    {
        public bool Prot;
        public int PosReal;              // 0-based position in the reference sequence
        public string GeneMutationStd = string.Empty, GeneMutation = string.Empty;
        public string Reference = string.Empty, Allele = string.Empty, Gene = string.Empty;
        public int PosStd;
        public int Frameshift = AmrNoIndex;       // position of the stop codon after the frameshift, relative to PosReal
        public int FrameshiftInsertion;
        public string Class = string.Empty, Subclass = string.Empty, Name = string.Empty;

        public int Stop => PosReal + Reference.Length;

        /// <summary>Mutation::wildtype.</summary>
        public string Wildtype => $"{Gene}_{(Reference.Length == 0 ? "ins" : Reference)}{(PosStd + 1).ToString(CultureInfo.InvariantCulture)}{Reference}";

        public bool SameMutation(AmrMutation other) => Prot == other.Prot && GeneMutationStd == other.GeneMutationStd;

        /// <summary>Mutation::operator&lt; (prot, gene, pos_real, geneMutation_std).</summary>
        public static int Compare(AmrMutation a, AmrMutation b)
        {
            int c = a.Prot.CompareTo(b.Prot);
            if (c != 0) return c;
            c = string.CompareOrdinal(a.Gene, b.Gene);
            if (c != 0) return c;
            c = a.PosReal.CompareTo(b.PosReal);
            return c != 0 ? c : string.CompareOrdinal(a.GeneMutationStd, b.GeneMutationStd);
        }

        /// <summary>Mutation(prot, pos_real_arg [1-based], geneMutation_std, geneMutation) and AmrMutation's class / subclass / name.</summary>
        public static AmrMutation Create(bool prot, int position, string geneMutationStd, string geneMutation, string classText,
            string subclass, string name)
        {
            if (position <= 0)
                throw new FormatException($"Mutation position must be positive in '{geneMutationStd}'.");
            var m = Parse(prot, geneMutationStd, geneMutation);
            m.PosReal = position - 1;
            m.Class = classText.Replace('_', ' ');
            m.Subclass = subclass.Replace('_', ' ');
            m.Name = name.Replace('_', ' ');
            return m;
        }

        // Mutation::Mutation(prot, geneMutation_std, geneMutation) and Mutation::parse
        public static AmrMutation Parse(bool prot, string std, string reported)
        {
            if (std.Length == 0)
                throw new FormatException("An empty mutation symbol.");
            var m = new AmrMutation { Prot = prot, GeneMutationStd = std, GeneMutation = reported };
            string pure = std;
            const string fsInfix = "fsTer";
            int fsPos = std.IndexOf(fsInfix, StringComparison.Ordinal);
            if (fsPos >= 0)
            {
                pure = std[..fsPos];
                string suffix = std[(fsPos + fsInfix.Length)..]; // <N>{ins|del}<M>
                int indel = suffix.IndexOf("ins", StringComparison.Ordinal);
                bool ins = true;
                if (indel < 0)
                {
                    indel = suffix.IndexOf("del", StringComparison.Ordinal);
                    ins = false;
                }

                if (indel < 0)
                    throw new FormatException($"Mutation '{std}' has no ins/del after fsTer.");
                m.FrameshiftInsertion = int.Parse(suffix[(indel + 3)..], CultureInfo.InvariantCulture);
                if (!ins)
                    m.FrameshiftInsertion = -m.FrameshiftInsertion;
                if (m.FrameshiftInsertion % 3 == 0)
                    throw new FormatException($"Mutation '{std}': the frameshift insertion must not be a multiple of 3.");
                m.Frameshift = int.Parse(suffix[..indel], CultureInfo.InvariantCulture);
            }

            // reverse scan: allele letters, position (digits and '-'), reference letters, '_'
            var allele = new System.Text.StringBuilder();
            var position = new System.Text.StringBuilder();
            var reference = new System.Text.StringBuilder();
            int state = 0; // 0 allele, 1 position, 2 reference
            bool done = false;
            for (int i = pure.Length - 1; i >= 0 && !done; i--)
            {
                char c = pure[i];
                switch (state)
                {
                    case 0:
                        if (char.IsAsciiLetter(c))
                            allele.Append(c);
                        else
                        {
                            position.Append(c);
                            state = 1;
                        }

                        break;
                    case 1:
                        if (char.IsAsciiLetter(c))
                        {
                            reference.Append(c);
                            state = 2;
                        }
                        else
                            position.Append(c);
                        break;
                    default:
                        if (char.IsAsciiLetter(c))
                        {
                            reference.Append(c);
                        }
                        else
                        {
                            if (c != '_' || i == 0)
                                throw new FormatException($"Mutation '{std}' is not <gene>_<reference><position><allele>.");
                            m.Gene = pure[..i];
                            done = true;
                        }

                        break;
                }
            }

            if (!done)
                throw new FormatException($"Mutation '{std}' is not <gene>_<reference><position><allele>.");
            m.Allele = Reverse(allele.ToString());
            m.Reference = Reverse(reference.ToString());
            m.PosStd = int.Parse(Reverse(position.ToString()), CultureInfo.InvariantCulture) - 1;
            if (m.Allele == AmrTerminatorWord)
                m.Allele = "*";
            else if (m.Allele == "del")
                m.Allele = string.Empty;
            m.PosReal = m.PosStd;
            return m;

            static string Reverse(string s)
            {
                char[] a = s.ToCharArray();
                Array.Reverse(a);
                return new string(a);
            }
        }
    }

    /// <summary>alignment.hpp SeqChange: a difference of an observed alignment, its matching database mutations, or a disruption.</summary>
    private sealed class AmrSeqChange
    {
        public AmrHsp? Al;
        public int Start, Len;                  // in the alignment
        public string Reference = string.Empty; // no gaps
        public string Allele = string.Empty;
        public int StartRef, StopRef, StartTarget;
        public double NeighborhoodMismatch;
        public List<AmrMutation> Mutations = [];
        public AmrDisruption? Disruption;
        public AmrSeqChange? Replacement;

        public AmrSeqChange Clone()
        {
            var copy = (AmrSeqChange)MemberwiseClone();
            copy.Mutations = [.. Mutations];
            return copy;
        }

        public bool IsEmpty => Len == 0 && Disruption is null;
        public bool HasMutation => !IsEmpty && Mutations.Count > 0 && Replacement is null;
        public bool HasFrameshift => HasMutation && Mutations[0].Frameshift != AmrNoIndex;
        public int Stop => Start + Len;

        /// <summary>SeqChange::getMutationStr.</summary>
        public string MutationString()
        {
            if (Disruption is { } d)
                return d.GeneSymbolRaw();
            string allele = Allele;
            if (Al!.AProt)
            {
                if (allele.Length == 0)
                    allele = "del";
                else if (allele == "*")
                    allele = AmrTerminatorWord;
            }
            else if (allele.Length == 0)
            {
                allele = "DEL";
            }

            return Reference + (StartRef + 1).ToString(CultureInfo.InvariantCulture) + allele;
        }

        /// <summary>SeqChange::better: more matching mutation, fewer neighbouring mismatches, more identical alignment.</summary>
        public bool Better(AmrSeqChange other)
        {
            if (HasMutation != other.HasMutation)
                return HasMutation;
            if (NeighborhoodMismatch != other.NeighborhoodMismatch)
                return NeighborhoodMismatch < other.NeighborhoodMismatch;
            double a = Al!.RelIdentity, b = other.Al!.RelIdentity;
            return a != b && a > b;
        }

        // SeqChange::setSeq
        private void SetSeq()
        {
            string q = new string(Al!.QSeq, Start, Len).Replace("-", string.Empty, StringComparison.Ordinal);
            string s = new string(Al.SSeq, Start, Len).Replace("-", string.Empty, StringComparison.Ordinal);
            Reference = q.ToUpperInvariant();
            Allele = s.ToUpperInvariant();
            if (Reference == Allele)
                throw new InvalidOperationException("A sequence change without a difference.");
        }

        /// <summary>SeqChange::finish: returns true for a good match.</summary>
        public bool Finish(char[] refSeq, int flankingLength)
        {
            SetSeq();
            if (refSeq[Start] == '-')
            {
                Start--;
                Len++;
                SetSeq();
            }

            return FinishPos(flankingLength);
        }

        /// <summary>SeqChange::finishPos.</summary>
        public bool FinishPos(int flankingLength)
        {
            var al = Al!;
            // setStartStopRef
            StartRef = al.QStart;
            for (int i = 0; i < Start; i++)
            {
                if (al.QSeq[i] != '-')
                    StartRef += A2Q(al);
            }

            StopRef = StartRef;
            for (int i = Start; i < Start + Len; i++)
            {
                if (al.QSeq[i] != '-')
                    StopRef += A2Q(al);
            }

            // setStartTarget
            StartTarget = al.SStart;
            if (al.Strand == 1)
            {
                for (int i = 0; i < Start; i++)
                {
                    if (al.SSeq[i] != '-')
                        StartTarget += al.A2S;
                }
            }
            else
            {
                for (int i = al.SSeq.Length; i-- > Start + Len;)
                {
                    if (al.SSeq[i] != '-')
                        StartTarget += al.A2S;
                }
            }

            SetNeighborhoodMismatch(flankingLength);
            return NeighborhoodMismatch <= AmrNeighborhoodMismatchMax;
        }

        // Hsp::a2q = aProt && !qProt ? 3 : 1 (the query is a protein for every alignment here)
        private static int A2Q(AmrHsp al) => 1;

        private void SetNeighborhoodMismatch(int flankingLength)
        {
            var al = Al!;
            NeighborhoodMismatch = 0;
            if (flankingLength <= 0)
                return;
            long span = 0, mismatches = 0;
            int j = 0;
            if (Start > 0)
            {
                j = Start - 1;
                while (Start - j <= flankingLength)
                {
                    span++;
                    if (al.SSeq[j] != al.QSeq[j])
                        mismatches++;
                    if (j == 0)
                        break;
                    j--;
                }
            }

            long missedLeft = Math.Min(Math.Min(al.STail(true), al.QStart), flankingLength + 1 - (Start - j));
            span += missedLeft;
            mismatches += missedLeft;

            int stop = Stop;
            for (j = stop + 1; j < al.SSeq.Length && j - stop <= flankingLength; j++)
            {
                span++;
                if (al.SSeq[j] != al.QSeq[j])
                    mismatches++;
            }

            long missedRight = Math.Min(Math.Min(al.STail(false), al.QLen - al.QStop), flankingLength + 1 - (j - stop));
            span += missedRight;
            mismatches += missedRight;
            NeighborhoodMismatch = (double)mismatches / span;
        }

        /// <summary>SeqChange::matchesMutation.</summary>
        public bool MatchesMutation(AmrMutation mut)
        {
            if (IsEmpty)
                return false;
            if (mut.PosReal < StartRef || mut.Stop > StopRef)
                return false;
            int head = mut.PosReal - StartRef;
            int tail = StopRef - mut.Stop;
            if (head + mut.Reference.Length + tail != Reference.Length)
                throw new InvalidOperationException($"The reference span of '{mut.GeneMutationStd}' does not fit the alignment.");
            string refSegment = Reference.Substring(head, mut.Reference.Length);
            if (refSegment != mut.Reference)
                throw new InvalidOperationException(
                    $"Reference sequence has '{refSegment}', but mutation is: {mut.GeneMutationStd}");
            if (head + mut.Allele.Length + tail != Allele.Length)
                return false;
            return string.CompareOrdinal(Allele, head, mut.Allele, 0, mut.Allele.Length) == 0;
        }
    }

    // The gene symbol and name of a row of a mutation reference: a matching mutation, the wild type or an unknown change.
    private static (string Symbol, string Name) AmrMutationLabel(AmrSeqChange change, AmrMutation? mutation, string gene, string label)
    {
        if (mutation is null)
            return (gene + "_" + change.MutationString(), label + " [UNKNOWN]");
        if (change.IsEmpty)
            return (mutation.Wildtype, label + " [WILDTYPE]");
        return (mutation.GeneMutation, mutation.Name);
    }

    // c[i] of a std::string: '\0' at the end
    private static char AmrAt(char[] s, int i) => i < s.Length ? s[i] : '\0';

    private static bool AmrStartsWithAt(char[] s, int i, string prefix)
    {
        if (i + prefix.Length > s.Length)
            return false;
        for (int k = 0; k < prefix.Length; k++)
        {
            if (s[i + k] != prefix[k])
                return false;
        }

        return true;
    }

    // Alignment::refMutation2refSeq_pos: index of the declarative mutation in the alignment, or AmrNoIndex.
    private static int AmrRefMutationPosition(AmrHsp h, AmrMutation refMutation)
    {
        if (refMutation.PosReal < h.QStart || refMutation.PosReal + refMutation.Allele.Length > h.QStop)
            return AmrNoIndex;
        int pos = h.QStart;
        int frameshiftIndex = AmrNoIndex;
        int i = 0;
        var q = h.QSeq;
        var s = h.SSeq;
        while (i < q.Length)
        {
            if (q[i] != '-')
            {
                if (pos == refMutation.PosReal)
                {
                    if (AmrStartsWithAt(q, i, refMutation.Allele) && AmrStartsWithAt(s, i, refMutation.Allele)
                        && (pos == 0 || (i > 0 && q[i - 1] == s[i - 1])))
                    {
                        if (refMutation.Frameshift != AmrNoIndex)
                        {
                            frameshiftIndex = i;
                            i += refMutation.Allele.Length;
                            pos = refMutation.Stop;
                            break;
                        }

                        int alignStop = i + refMutation.Allele.Length;
                        int refStop = pos + refMutation.Allele.Length;
                        if (refStop == h.QLen || AmrAt(q, alignStop) == AmrAt(s, alignStop))
                            return i;
                    }

                    return AmrNoIndex;
                }

                pos++;
            }

            i++;
        }

        while (i < q.Length)
        {
            if (frameshiftIndex == AmrNoIndex)
                return AmrNoIndex;
            if (q[i] != '-')
            {
                if (pos == refMutation.PosReal + refMutation.Frameshift)
                    return q[i] == '*' && s[i] == '*' ? frameshiftIndex : AmrNoIndex;
                pos++;
            }

            i++;
        }

        return AmrNoIndex;
    }

    /// <summary>
    /// Alignment::setSeqChanges. <paramref name="refMutation"/> is the declarative mutation of the reference protein (resolved to the
    /// table entry); <paramref name="refMutations"/> are the organism's mutations of the reference, sorted.
    /// </summary>
    private static List<AmrSeqChange> AmrSetSeqChanges(AmrHsp h, ref AmrMutation? refMutation, IReadOnlyList<AmrMutation> refMutations,
        int flankingLength)
    {
        var changes = new List<AmrSeqChange>();
        bool blastx = !h.SProt && h.AProt;
        if (refMutation is not null)
        {
            if (refMutation.Frameshift != AmrNoIndex && !blastx)
                return changes;
            var declared = refMutation;
            int index = -1;
            for (int k = 0; k < refMutations.Count && index < 0; k++)
            {
                if (refMutations[k].SameMutation(declared))
                    index = k;
            }

            if (index < 0)
                throw new FormatException($"Declarative mutation '{refMutation.GeneMutationStd}' is not in the mutation table.");
            refMutation = refMutations[index];
            int start = AmrRefMutationPosition(h, refMutation);
            if (start != AmrNoIndex)
            {
                var change = new AmrSeqChange
                {
                    Al = h,
                    Start = start,
                    Len = refMutation.Allele.Length,
                    Reference = refMutation.Reference,
                    Allele = refMutation.Allele,
                };
                if (change.FinishPos(flankingLength))
                {
                    change.StartRef = refMutation.PosReal;
                    change.StopRef = refMutation.Stop;
                    if (change.MatchesMutation(refMutation))
                    {
                        change.Mutations.Add(refMutation);
                        changes.Add(change);
                    }
                }
            }

            return changes;
        }

        var q = h.QSeq;
        var s = h.SSeq;
        {
            var change = new AmrSeqChange { Al = h };
            bool inside = false;
            for (int i = 0; i <= q.Length; i++)
            {
                if (inside)
                {
                    if (AmrAt(s, i) == AmrAt(q, i))
                    {
                        if (change.Finish(q, flankingLength))
                            changes.Add(change);
                        change = new AmrSeqChange { Al = h };
                        inside = false;
                    }
                    else
                    {
                        change.Len++;
                    }
                }
                else if (AmrAt(s, i) != AmrAt(q, i))
                {
                    change.Start = i;
                    change.Len = 1;
                    inside = true;
                }
            }
        }

        int j = 0;
        while (j < refMutations.Count && refMutations[j].PosReal < h.QStart)
            j++;
        foreach (var change in changes)
        {
            while (j < refMutations.Count)
            {
                var mut = refMutations[j];
                if (mut.PosReal >= change.StopRef)
                    break;
                if (change.MatchesMutation(mut))
                {
                    bool bad = false;
                    foreach (var d in h.Disruptions)
                    {
                        if (d.SStopCodon)
                        {
                            if (mut.PosReal > d.QInt.Start)
                                bad = true;
                            break;
                        }
                    }

                    if (!bad) // PD-3272
                        change.Mutations.Add(mut);
                }

                j++;
            }
        }

        // WILDTYPE: the alignment shows the reference residues at the position of a mutation
        {
            int refPos = h.QStart;
            int i = 0;
            foreach (var mut in refMutations)
            {
                bool end = false;
                while (refPos < mut.PosReal)
                {
                    i++;
                    while (AmrAt(q, i) == '-')
                        i++;
                    if (AmrAt(q, i) == '\0')
                    {
                        end = true;
                        break;
                    }

                    refPos++;
                }

                if (end || AmrAt(q, i) == '\0')
                    break;
                if (refPos == mut.PosReal && AmrStartsWithAt(q, i, mut.Reference) && AmrStartsWithAt(s, i, mut.Reference))
                {
                    var wildtype = new AmrSeqChange { Al = h };
                    wildtype.Mutations.Add(mut);
                    changes.Add(wildtype);
                }
            }
        }

        return [.. changes.OrderBy(c => c.StartTarget)];
    }
}
