using System.Diagnostics.CodeAnalysis;
using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Analysis;

public static partial class ProteinMotifFinder
{
    /// <summary>
    /// A motif regular expression whose residue-matching atoms are wrapped in named groups, so that every
    /// hit tells which atom matched which residues. This gives the per-position accepted residue sets of
    /// the path actually taken (alternation branch, number of repeats), which the hit statistics and the
    /// ps_scan <c>-x</c> count need.
    /// </summary>
    private sealed class PatternRegex
    {
        private const string AtomPrefix = "__atom";
        private const string AnchorPrefix = "__anchor";

        private static readonly Regex Quantifier =
            new(@"\G(?:[*+?]|\{\d+(?:,\d*)?\})\??", RegexOptions.CultureInvariant);

        private static readonly double MaxBits = Math.Log2(AminoAcidAlphabetSize);

        private readonly string _pattern;
        private readonly RegexOptions _options;
        private readonly Regex _regex;
        private readonly List<Atom> _atoms = [];
        private int _anchorCount;
        private Regex? _linearTimeLocator;

        /// <param name="Bits">Information content per matched residue: log2(20 / accepted residues).</param>
        /// <param name="LnProbability">ln of the summed Swiss-Prot frequency of the accepted residues; null
        /// for a back-reference, whose residue is fixed by an earlier part of the hit.</param>
        /// <param name="CountsUnknown">A sequence X matched here counts towards the ps_scan <c>-x</c> limit.</param>
        private readonly record struct Atom(double Bits, double? LnProbability, bool CountsUnknown);

        private PatternRegex(string pattern, RegexOptions options, Regex plain)
        {
            _pattern = pattern;
            _options = options;
            _regex = new Regex(Instrument(plain), options, RegexMatchTimeout);
        }

        /// <summary>Compiles the pattern; false when it is not a valid .NET regular expression.</summary>
        public static bool TryCreate(string pattern, bool ignoreCase, [NotNullWhen(true)] out PatternRegex? result)
        {
            result = null;
            // Culture-invariant: under tr-TR a culture-sensitive IgnoreCase would not equate 'i' and 'I' (Ile).
            var options = RegexOptions.CultureInvariant | (ignoreCase ? RegexOptions.IgnoreCase : RegexOptions.None);
            Regex plain;
            try
            {
                plain = new Regex(pattern, options);
            }
            catch (ArgumentException)
            {
                return false;
            }

            result = new PatternRegex(pattern, options, plain);
            return true;
        }

        /// <summary>
        /// First match at or after <paramref name="start"/>. When the backtracking engine exceeds its time
        /// budget (only failing start positions can be exponential), the start is located with the
        /// linear-time <see cref="RegexOptions.NonBacktracking"/> engine, which finds the same match.
        /// </summary>
        /// <param name="sequence">Upper-cased sequence.</param>
        /// <param name="start">First index searched.</param>
        /// <param name="startIsNTerminus">True when <c>^</c> matches at <paramref name="start"/> instead of index 0.</param>
        /// <exception cref="RegexMatchTimeoutException">
        /// The time budget is exceeded and the pattern uses a construct the linear-time engine does not
        /// support (back-reference, lookaround, atomic group, conditional).
        /// </exception>
        public Match Match(string sequence, int start, bool startIsNTerminus)
        {
            if (_linearTimeLocator is null)
            {
                try
                {
                    return Search(_regex, start);
                }
                catch (RegexMatchTimeoutException)
                {
                    try
                    {
                        _linearTimeLocator = new Regex(_pattern, _options | RegexOptions.NonBacktracking, RegexMatchTimeout);
                    }
                    catch (NotSupportedException)
                    {
                        // Rethrown below: an unfinished scan must not look like "no matches".
                    }

                    if (_linearTimeLocator is null)
                        throw;
                }
            }

            Match located = Search(_linearTimeLocator, start);
            if (!located.Success)
                return located;
            return located.Index == start ? Search(_regex, start) : _regex.Match(sequence, located.Index);

            Match Search(Regex regex, int from) => startIsNTerminus
                ? regex.Match(sequence, from, sequence.Length - from)
                : regex.Match(sequence, from);
        }

        /// <summary>Number of X residues of the hit that lie on accepting (not <c>x</c> / <c>{...}</c>) positions.</summary>
        public int CountUnknownResidues(Match match)
        {
            int count = 0;
            for (int i = 0; i < _atoms.Count; i++)
            {
                if (!_atoms[i].CountsUnknown)
                    continue;
                foreach (Capture capture in match.Groups[AtomPrefix + i.ToString(CultureInfo.InvariantCulture)].Captures)
                    count += capture.ValueSpan.Count('X');
            }

            return count;
        }

        /// <summary>Score and E-value of a hit as defined on <see cref="MotifMatch"/>.</summary>
        public (double Score, double EValue) Evaluate(Match match, int sequenceLength)
        {
            double bits = 0;
            double lnProbability = 0;
            for (int i = 0; i < _atoms.Count; i++)
            {
                Atom atom = _atoms[i];
                foreach (Capture capture in match.Groups[AtomPrefix + i.ToString(CultureInfo.InvariantCulture)].Captures)
                {
                    if (capture.Length == 0)
                        continue;
                    bits += capture.Length * atom.Bits;
                    if (atom.LnProbability is { } ln)
                        lnProbability += capture.Length * ln;
                    else
                        foreach (char residue in capture.ValueSpan)
                            lnProbability += Math.Log(ResidueProbability(residue));
                }
            }

            bool anchored = false;
            for (int i = 0; i < _anchorCount && !anchored; i++)
            {
                Group anchor = match.Groups[AnchorPrefix + i.ToString(CultureInfo.InvariantCulture)];
                anchored = anchor.Success && (anchor.Index == 0 || anchor.Index >= match.Index + match.Length);
            }

            int positions = anchored ? 1 : sequenceLength - match.Length + 1;
            return (bits, positions * Math.Exp(lnProbability));
        }

        #region Instrumentation

        private string Instrument(Regex plain)
        {
            string p = _pattern;
            var sb = new StringBuilder(p.Length * 4);
            bool ignoreWhitespace = false; // (?x)
            int i = 0;
            while (i < p.Length)
            {
                char c = p[i];
                int end;
                if (c == '(')
                {
                    end = GroupHeaderEnd(p, i, out bool verbatimGroup);
                    if (!verbatimGroup && p.AsSpan(i, end - i) is ['(', '?', not ('<' or '\'' or '('), ..] header)
                    {
                        int minus = header.IndexOf('-');
                        ignoreWhitespace |= (minus < 0 ? header : header[..minus]).Contains('x');
                    }

                    if (verbatimGroup)
                        end = QuantifierEnd(p, end);
                    sb.Append(p, i, end - i);
                }
                else if (c == ')')
                {
                    end = QuantifierEnd(p, i + 1);
                    sb.Append(p, i, end - i);
                }
                else if (c is '^' or '$' || (c == '\\' && p[i + 1] is 'A' or 'z' or 'Z'))
                {
                    end = i + (c == '\\' ? 2 : 1);
                    sb.Append("(?<").Append(AnchorPrefix).Append(_anchorCount++).Append('>').Append(p, i, end - i).Append(')');
                }
                else if (c is '|' or '*' or '+' or '?' || (c == '\\' && p[i + 1] is 'b' or 'B' or 'G'))
                {
                    end = i + (c == '\\' ? 2 : 1);
                    sb.Append(p, i, end - i);
                }
                else if (ignoreWhitespace && (char.IsWhiteSpace(c) || c == '#'))
                {
                    end = i + 1;
                    if (c == '#')
                    {
                        int newline = p.IndexOf('\n', i);
                        end = newline < 0 ? p.Length : newline + 1;
                    }

                    sb.Append(p, i, end - i);
                }
                else
                {
                    end = AtomEnd(p, i, out bool backReference);
                    string atom = p[i..end];
                    // The added named groups would shift the numbers of the pattern's own named groups.
                    if (backReference && int.TryParse(atom.AsSpan(1), NumberStyles.None, CultureInfo.InvariantCulture, out int group)
                        && plain.GroupNameFromNumber(group) is { Length: > 0 } name)
                        atom = @"\k<" + name + ">";
                    sb.Append("(?<").Append(AtomPrefix).Append(_atoms.Count).Append('>').Append(atom);
                    int quantified = QuantifierEnd(p, end);
                    sb.Append(p, end, quantified - end).Append(')');
                    _atoms.Add(backReference ? new Atom(MaxBits, null, false) : DescribeAtom(atom));
                    end = quantified;
                }

                i = end;
            }

            return sb.ToString();
        }

        private static int QuantifierEnd(string p, int i)
        {
            Match quantifier = Quantifier.Match(p, i);
            return quantifier.Success ? i + quantifier.Length : i;
        }

        /// <summary>
        /// End of a group's opening token, or of the whole group when it consumes no residues of the hit
        /// (lookaround, comment): that is <paramref name="verbatim"/>.
        /// </summary>
        private static int GroupHeaderEnd(string p, int i, out bool verbatim)
        {
            verbatim = false;
            if (i + 1 >= p.Length || p[i + 1] != '?')
                return i + 1;

            ReadOnlySpan<char> rest = p.AsSpan(i + 2);
            if (rest.StartsWith("#"))
            {
                verbatim = true;
                return p.IndexOf(')', i) + 1;
            }

            if (rest.StartsWith("=") || rest.StartsWith("!") || rest.StartsWith("<=") || rest.StartsWith("<!"))
            {
                verbatim = true;
                return BalancedEnd(p, i);
            }

            return rest[0] switch
            {
                '(' => BalancedEnd(p, i + 2), // conditional (?(test)yes|no): the test consumes nothing
                '<' => p.IndexOf('>', i) + 1,
                '\'' => p.IndexOf('\'', i + 3) + 1,
                _ => p.AsSpan(i).IndexOfAny(":>)") + i + 1,
            };
        }

        /// <summary>Index after the parenthesis that closes the group opened at <paramref name="i"/>.</summary>
        private static int BalancedEnd(string p, int i)
        {
            int depth = 0;
            while (i < p.Length)
            {
                switch (p[i])
                {
                    case '\\': i += 2; continue;
                    case '[': i = ClassEnd(p, i); continue;
                    case '(': depth++; break;
                    case ')' when --depth == 0: return i + 1;
                }

                i++;
            }

            return p.Length;
        }

        /// <summary>Index after the bracket that closes the class opened at <paramref name="i"/> (nested subtraction allowed).</summary>
        private static int ClassEnd(string p, int i)
        {
            i++;
            if (i < p.Length && p[i] == '^') i++;
            if (i < p.Length && p[i] == ']') i++; // a leading ']' is a literal member
            while (i < p.Length && p[i] != ']')
            {
                if (p[i] == '\\') i += 2;
                else if (p[i] == '[' && p[i - 1] == '-') i = ClassEnd(p, i);
                else i++;
            }

            return Math.Min(i + 1, p.Length);
        }

        private static int AtomEnd(string p, int i, out bool backReference)
        {
            backReference = false;
            if (p[i] == '[')
                return ClassEnd(p, i);
            if (p[i] != '\\')
                return i + 1;

            char escape = p[i + 1];
            switch (escape)
            {
                case 'k':
                    backReference = true;
                    return p.IndexOf(p[i + 2] == '<' ? '>' : '\'', i + 3) + 1;
                case 'p' or 'P':
                    return p.IndexOf('}', i) + 1;
                case 'x':
                    return i + 4;
                case 'u':
                    return i + 6;
                case 'c':
                    return i + 3;
                case >= '0' and <= '9':
                    backReference = escape != '0';
                    int end = i + 2;
                    while (end < p.Length && char.IsAsciiDigit(p[end])) end++;
                    return end;
                default:
                    return i + 2;
            }
        }

        private Atom DescribeAtom(string atom)
        {
            int accepted = 0;
            double probability = 0;

            // Plain sets (A, ., [ABC], [^ABC]: all that PROSITE patterns produce) are read directly; anything else is asked.
            bool excluded = atom.StartsWith("[^", StringComparison.Ordinal);
            int first = excluded ? 2 : 1;
            string letters = atom[0] == '[' ? atom[first..^1] : atom;
            bool plain = letters.All(char.IsAsciiLetterUpper);
            Regex? single = atom == "." || plain ? null : new Regex("^" + atom, _options);
            for (int r = 0; r < MatrixResidues.Length; r++)
            {
                char residue = MatrixResidues[r];
                bool accepts = atom == "." || (single?.IsMatch(residue.ToString()) ?? (letters.Contains(residue) != excluded));
                if (!accepts)
                    continue;
                accepted++;
                probability += Plan7ProfileHmm.HmmerAminoBackground[r];
            }

            if (accepted == AminoAcidAlphabetSize)
                probability = 1;

            // A position that accepts no standard residue (e.g. literal U) is as specific as a single residue.
            return new Atom(
                Bits: Math.Log2((double)AminoAcidAlphabetSize / Math.Max(1, accepted)),
                LnProbability: Math.Log(probability),
                CountsUnknown: atom != "." && !excluded);
        }

        #endregion
    }

    /// <summary>Swiss-Prot frequency of a residue; 0 for a character that is not a standard amino acid.</summary>
    private static double ResidueProbability(char residue)
    {
        int index = MatrixResidues.IndexOf(SequenceCase.ToUpperAscii(residue));
        return index < 0 ? 0 : Plan7ProfileHmm.HmmerAminoBackground[index];
    }
}
