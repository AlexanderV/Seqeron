using Seqeron.Genomics.Core;

namespace Seqeron.Genomics.Metagenomics;

/// <summary>
/// Mismatch calling of PointFinder on one aligned hit: a port of <c>find_mismatches</c>,
/// <c>find_nucleotid_mismatches</c> and <c>find_codon_mismatches</c> of ResFinder 4.7.3 <c>cge/pointfinder.py</c>.
/// Python slicing semantics (negative and out-of-range indices) are kept.
/// </summary>
public static partial class MetagenomicsAnalyzer
{
    /// <summary>One difference as PointFinder lists it (<c>[type, pos, pos2, change, name, ref, alt, refAa, altAa]</c>).</summary>
    private sealed record PointMismatch(
        string Type, int Position, int EndPosition, string Change, string Name, string Ref, string Alt,
        string? RefAa = null, string? AltAa = null)
    {
        public string Name { get; set; } = Name;

        public string LastReference => RefAa ?? Ref;

        public string LastAlternative => AltAa ?? Alt;
    }

    private static readonly System.Text.RegularExpressions.Regex GapRun =
        new("-+", System.Text.RegularExpressions.RegexOptions.Compiled);

    private const string PrematureStopTag = " - Premature stop codon";

    private sealed class PointMismatchCaller(PointFinderDatabase database, bool ignoreIndels, bool ignoreStopCodons)
    {
        // find_mismatches; `gene` is the key of the results (promoter genes renamed "x-promoter").
        public List<PointMismatch> Find(string gene, int subjectStart, string subject, string query)
        {
            string name = gene.Split('_')[0];
            if (database.RnaGeneSet.Contains(name))
                return Nucleotides(subjectStart, subject, query, promoter: false);

            if (!database.Promoters.TryGetValue(name, out int length))
                return Codons(subjectStart, subject, query);

            if (subjectStart > length)
                return Codons(subjectStart - length, subject, query);

            // Split the alignment at the last promoter position.
            int end = 0, count = subjectStart - 1;
            foreach (char c in subject)
            {
                end++;
                if (c != '-')
                    count++;
                if (count == length)
                    break;
            }

            int promoterStart = count < length ? count - length : -1;
            var found = Nucleotides(promoterStart, PySlice(subject, 0, end), PySlice(query, 0, end), promoter: true);
            if (subjectStart + subject.Count(c => c != '-') > length)
                found.AddRange(Codons(1, PySlice(subject, end), PySlice(query, end)));
            return found;
        }

        private static List<PointMismatch> Nucleotides(int subjectStart, string subject, string query, bool promoter)
        {
            var mismatches = new List<PointMismatch>();
            subjectStart = Math.Abs(subjectStart);
            int position = 1;
            int factor = 1;
            string prefix = "r.";
            if (promoter)
            {
                position = subjectStart;
                factor = -1;
                prefix = "n.";
                subject = Reverse(subject);
                query = Reverse(query);
            }

            int shift = 0;
            for (int index = position - 1; index < subject.Length; index++)
            {
                string name = prefix;
                string mut = string.Empty;
                int i = index + shift;
                if (i == subject.Length)
                    break;
                if (i > subject.Length)
                    throw new InvalidOperationException("PointFinder cannot compare this alignment (ResFinder stops here: index out of range).");

                char sbjct = subject[i];
                char qry = query[i];
                if (char.ToUpperInvariant(sbjct) != char.ToUpperInvariant(qry))
                {
                    if (sbjct == '-' || qry == '-')
                    {
                        int start, end;
                        string indel;
                        if (sbjct == '-')
                        {
                            mut = "ins";
                            start = (position - 1) * factor + subjectStart;
                            end = position * factor + subjectStart;
                            indel = NucleotideIndel(subject[i..], query[i..]);
                        }
                        else
                        {
                            mut = "del";
                            start = position * factor + (subjectStart - 1);
                            indel = NucleotideIndel(query[i..], subject[i..]);
                            end = (position + indel.Length - 1) * factor + (subjectStart - 1);
                            position += indel.Length - 1;
                        }

                        shift += indel.Length - 1;
                        if (indel.Length == 1 && mut == "del")
                        {
                            name += $"{start}{mut}{indel}";
                        }
                        else
                        {
                            if (promoter)
                            {
                                indel = Reverse(indel);
                                (start, end) = (end, start);
                            }

                            name += $"{start}_{end}{mut}{indel}";
                        }

                        mismatches.Add(new PointMismatch(mut, start, end, indel, name, mut, indel));
                    }
                    else
                    {
                        mut = "sub";
                        int at = position * factor + (subjectStart - 1);
                        name += $"{at}{sbjct}>{qry}";
                        mismatches.Add(new PointMismatch(mut, at, at, qry.ToString(), name, sbjct.ToString(), qry.ToString()));
                    }
                }

                if (mut != "ins")
                    position++;
            }

            return mismatches;
        }

        private static string NucleotideIndel(string gapped, string other)
        {
            var indel = new System.Text.StringBuilder().Append(other[0]);
            for (int j = 1; j < gapped.Length && gapped[j] == '-'; j++)
                indel.Append(other[j]);
            return indel.ToString();
        }

        private static string Reverse(string s) => string.Create(s.Length, s, static (span, text) =>
        {
            text.CopyTo(span);
            span.Reverse();
        });

        private static string Aa(string codon)
        {
            string upper = SequenceCase.ToUpperAscii(codon);
            return upper.Length == 3 && upper.All(c => c is 'A' or 'C' or 'G' or 'T')
                ? GeneticCode.Standard.Translate(upper).ToString()
                : "?";
        }

        private static string Codon(string sequence, int codonNumber, int startOffset)
        {
            int start = (codonNumber - 1) * 3 - startOffset;
            return PySlice(sequence.Replace("-", string.Empty, StringComparison.Ordinal), start, start + 3);
        }

        private static string Translate(string nucleotides)
        {
            var protein = new System.Text.StringBuilder();
            for (int i = 0; i < nucleotides.Length; i += 3)
                protein.Append(Aa(PySlice(nucleotides, i, i + 3)));
            return protein.ToString();
        }

        private static string NameDeletion(string subject, string subjectIndel, string subjectBases, int codonNumber,
            string altAa, int startOffset, string mutation)
        {
            string name = $"p.{Aa(Codon(subject, codonNumber, startOffset))}{codonNumber}";
            if (subjectIndel.Length == 3 && mutation == "del")
                return name + mutation;

            int end = codonNumber + (subjectBases.Length + 2) / 3 - 1;
            name += $"_{Aa(Codon(subject, end, startOffset))}{end}{mutation}";
            return mutation == "delins" ? name + altAa : name;
        }

        private static (string Name, string RefAa, string AltAa) NameIndel(
            string subject, string subjectIndel, string queryIndel, int codonNumber, string mut, int startOffset)
        {
            string subjectBases = subjectIndel.Replace("-", string.Empty, StringComparison.Ordinal);
            string queryBases = queryIndel.Replace("-", string.Empty, StringComparison.Ordinal);
            string refAa = Translate(subjectBases);
            string altAa = Translate(queryBases);
            string gapped = mut == "ins" ? subjectIndel : queryIndel;
            int gaps = gapped.Count(c => c == '-');
            string name;

            if (gaps < 3 && subjectBases.Length == 3 && queryBases.Length == 3)
            {
                name = $"p.{Aa(subjectBases)}{codonNumber}{Aa(queryBases)}";
            }
            else if (gapped.Length == gaps)
            {
                if (mut == "ins")
                {
                    int startCodon = subjectBases.Length == 3 ? codonNumber : codonNumber - 1;
                    name = $"p.{Aa(Codon(subject, startCodon, startOffset))}{startCodon}_" +
                           $"{Aa(Codon(subject, codonNumber, startOffset))}{codonNumber}ins{altAa}";
                    refAa = mut;
                }
                else
                {
                    name = NameDeletion(subject, subjectIndel, subjectBases, codonNumber, altAa, startOffset, "del");
                    altAa = mut;
                }
            }
            else
            {
                name = NameDeletion(subject, subjectIndel, subjectBases, codonNumber, altAa, startOffset, "delins");
            }

            if (gaps % 3 != 0)
                name += " - Frameshift";
            return (name, refAa, altAa);
        }

        // The shortest stretch from the start of `sequence` holding `needed` bases; a whole-codon gap stays alone.
        private static string InFrameGap(string sequence, int needed)
        {
            int count = 0, gaps = 0;
            for (int i = 0; i < sequence.Length; i++)
            {
                if (sequence[i] != '-')
                {
                    if (i > 0 && gaps == i && gaps >= 3)
                        return sequence[..i];
                    count++;
                }
                else
                {
                    gaps++;
                }

                if (count == needed)
                    return sequence[..(i + 1)];
            }

            return sequence;
        }

        private static List<(string Type, int Codon, int Position, string Indel)> Indels(string subject, string query, int start)
        {
            var indels = new List<(string, int Codon, int Position, string)>();
            string[] sequences = [subject, query];
            for (int i = 0; i < 2; i++)
            {
                foreach (System.Text.RegularExpressions.Match gap in GapRun.Matches(sequences[i]))
                {
                    int position = PySlice(subject, 0, gap.Index).Count(c => c != '-') + start;
                    // get_aa_indels: the third field is the codon in which the gap ends.
                    indels.Add((i == 0 ? "ins" : "del", (position + 2) / 3, (position + gap.Length + 2) / 3,
                        PySlice(sequences[1 - i], gap.Index, gap.Index + gap.Length)));
                }
            }

            return indels.OrderBy(x => x.Codon).ThenBy(x => x.Position).ToList();
        }

        private List<PointMismatch> Codons(int subjectStart, string subject, string query)
        {
            var mismatches = new List<PointMismatch>();
            int offset = (subjectStart - 1) % 3;
            int first = offset != 0 ? 3 - offset : 0;
            subjectStart += first;
            subject = PySlice(subject, first);
            query = PySlice(query, first);

            if (ignoreIndels)
            {
                var kept = Enumerable.Range(0, subject.Length).Where(i => subject[i] != '-').ToList();
                query = new string(kept.Select(i => query[i]).ToArray());
                subject = new string(kept.Select(i => subject[i]).ToArray());
            }

            int codonNumber = (subjectStart - 1) / 3;
            int queryShift = 0, subjectShift = 0, indelNumber = 0;
            var indels = ignoreIndels ? [] : Indels(subject, query, subjectStart);

            for (int index = 0; index < subject.Length; index += 3)
            {
                codonNumber++;
                int s = index + subjectShift;
                int q = index + queryShift;
                string subjectCodon = PySlice(subject, s, s + 3);
                string queryCodon = PySlice(query, q, q + 3);

                if (PySlice(subject, s).Count(c => c != '-') + PySlice(queryCodon, q).Count(c => c != '-') < 6)
                    break;
                if (string.Equals(subjectCodon, queryCodon, StringComparison.OrdinalIgnoreCase))
                    continue;

                if (!ignoreIndels && (subjectCodon.Contains('-') || queryCodon.Contains('-')))
                {
                    var indel = IndelAt(indels, indelNumber++);
                    string mut = indel.Type;
                    int indelCodon = indel.Codon, position = indel.Position;
                    string bases = indel.Indel;
                    string subjectIndel, queryIndel;
                    if (mut == "ins")
                    {
                        subjectIndel = InFrameGap(PySlice(subject, s), 3);
                        queryIndel = InFrameGap(PySlice(query, q), subjectIndel.Length / 3 * 3);
                    }
                    else
                    {
                        queryIndel = InFrameGap(PySlice(query, q), 3);
                        subjectIndel = InFrameGap(PySlice(subject, s), queryIndel.Length / 3 * 3);
                    }

                    var (name, refAa, altAa) = NameIndel(subject, subjectIndel, queryIndel, codonNumber, mut, subjectStart - 1);

                    int differenceBefore = Math.Abs(subjectShift - queryShift);
                    subjectShift += subjectIndel.Length - 3;
                    queryShift += queryIndel.Length - 3;
                    int difference = Math.Abs(subjectShift - queryShift);

                    if (differenceBefore != 0 && difference % 3 == 0)
                    {
                        if (subjectShift > queryShift)
                        {
                            int previous = queryIndel.Length;
                            queryIndel = InFrameGap(PySlice(query, q), subjectIndel.Length + difference);
                            queryShift += queryIndel.Length - previous;
                        }
                        else if (queryShift > subjectShift)
                        {
                            int previous = subjectIndel.Length;
                            subjectIndel = InFrameGap(PySlice(subject, s), queryIndel.Length + difference);
                            subjectShift += subjectIndel.Length - previous;
                        }

                        (name, refAa, altAa) = NameIndel(subject, subjectIndel, queryIndel, codonNumber, mut, subjectStart - 1);
                        if (name.Contains("Frameshift", StringComparison.Ordinal))
                            name = name.Split('-')[0] + "- Frame restored";
                    }

                    mismatches.Add(new PointMismatch(mut, indelCodon, position, bases, name, subjectIndel, queryIndel, refAa, altAa));

                    int further = GapThenBase(subjectIndel) + GapThenBase(queryIndel);
                    if (further > 1)
                    {
                        int last = indelNumber + further - 1;
                        for (int j = indelNumber; j < last; j++)
                        {
                            var next = IndelAt(indels, j);
                            mut = next.Type;
                            indelNumber++;
                            mismatches.Add(new PointMismatch(mut, next.Codon, next.Position + subjectStart - 1, next.Indel,
                                name, subjectIndel, queryIndel, refAa, altAa));
                        }
                    }

                    if (mut == "del")
                        codonNumber += (subjectIndel.Length - 3) / 3;
                    else if (subjectIndel.All(c => c == '-'))
                        codonNumber--;
                }
                else
                {
                    string refAa = Aa(subjectCodon), altAa = Aa(queryCodon);
                    if (refAa != altAa)
                    {
                        mismatches.Add(new PointMismatch("sub", codonNumber, codonNumber, altAa, $"p.{refAa}{codonNumber}{altAa}",
                            subjectCodon, queryCodon, refAa, altAa));
                    }
                }

                if (!ignoreStopCodons && mismatches.Count > 0 && mismatches[^1].LastAlternative == "*")
                {
                    mismatches[^1].Name = mismatches[^1].Name.Split('-')[0] + PrematureStopTag;
                    break;
                }
            }

            return mismatches.OrderBy(m => m.Position).ToList();
        }

        private static (string Type, int Codon, int Position, string Indel) IndelAt(
            List<(string Type, int Codon, int Position, string Indel)> indels, int index)
            => index < indels.Count
                ? indels[index]
                : throw new InvalidOperationException("PointFinder cannot name the indels of this alignment (ResFinder stops here: 'indel_data list is out of range').");

        // re.findall(r"\-\w")
        private static int GapThenBase(string s)
        {
            int count = 0;
            for (int i = 0; i + 1 < s.Length; i++)
            {
                if (s[i] == '-' && char.IsLetterOrDigit(s[i + 1]))
                    count++;
            }

            return count;
        }
    }

    /// <summary><c>s[start:end]</c> of Python.</summary>
    private static string PySlice(string s, int start, int? end = null)
    {
        int Clamp(int i) => Math.Clamp(i < 0 ? i + s.Length : i, 0, s.Length);
        int from = Clamp(start);
        int to = end is { } e ? Clamp(e) : s.Length;
        return to > from ? s[from..to] : string.Empty;
    }
}
