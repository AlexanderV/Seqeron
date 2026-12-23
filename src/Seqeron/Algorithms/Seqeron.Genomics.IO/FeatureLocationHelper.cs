using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.IO
{
    /// <summary>
    /// Helper methods for extracting feature sequences from genomic records.
    /// </summary>
    public static partial class FeatureLocationHelper
    {
        /// <summary>
        /// One contiguous piece of an INSDC feature location, in biological (5'-to-3') order.
        /// Coordinates are 1-based and inclusive, as written in the flat file.
        /// </summary>
        /// <param name="Start">First base (lower bound of a fuzzy "(a.b)" / "one-of(..)" position).</param>
        /// <param name="End">Last base (upper bound of a fuzzy position). For a between-site "n^m" this is m.</param>
        /// <param name="IsComplement">True when this piece is read on the complementary strand.</param>
        /// <param name="Accession">Remote entry accession (without version), or null for a local span.</param>
        /// <param name="Version">Remote entry version, or null.</param>
        /// <param name="IsBetween">True for a site between two bases ("n^m"); it covers no base.</param>
        /// <param name="IsStartBefore">The start carries a "&lt;" or "&gt;" marker (true endpoint lies beyond it).</param>
        /// <param name="IsEndAfter">The end carries a "&lt;" or "&gt;" marker.</param>
        public readonly record struct LocationSegment(
            int Start,
            int End,
            bool IsComplement,
            string? Accession = null,
            int? Version = null,
            bool IsBetween = false,
            bool IsStartBefore = false,
            bool IsEndAfter = false);

        /// <summary>
        /// Canonical INSDC Feature Table location parser (FT definition 3.4), shared by the GenBank and
        /// EMBL paths. Returns the segments in biological order: the pieces of
        /// <c>complement(join(a,b))</c> come back as complement(b), complement(a), exactly as
        /// Biopython <c>Location.fromstring</c> orders its <c>CompoundLocation.parts</c>. Handles
        /// spans, single bases, <c>n^n+1</c> sites, remote <c>accession[.version]:</c> references,
        /// <c>&lt;</c>/<c>&gt;</c> fuzzy ends and the legacy <c>(a.b)</c>, <c>one-of(..)</c>,
        /// <c>n.m</c>, <c>bond(..)</c> and <c>replace(n,"x")</c> forms.
        /// </summary>
        /// <returns>False for a malformed location (mixed join/order nesting, double complement,
        /// non-adjacent "n^m", unbalanced parentheses, non-numeric positions).</returns>
        public static bool TryParseLocation(string? location, out IReadOnlyList<LocationSegment> segments)
        {
            var result = new List<LocationSegment>();
            segments = result;
            if (string.IsNullOrWhiteSpace(location))
                return false;

            // A location contains no significant whitespace (wrapped lines are concatenated).
            string text = new(location.Where(c => !char.IsWhiteSpace(c)).ToArray());

            // Legacy replace(n,"bases"): only the replaced location is meaningful (as in Biopython).
            if (text.StartsWith("replace(", StringComparison.OrdinalIgnoreCase))
            {
                int comma = text.IndexOf(',');
                if (comma < 0)
                    return false;
                text = text[8..comma];
            }

            if (!ParseNode(text, result, insideCompound: false, depth: 0))
            {
                result.Clear();
                return false;
            }
            return result.Count > 0;
        }

        private static bool TryUnwrap(string text, string op, out string inner)
        {
            if (text.Length > op.Length + 1 && text[^1] == ')' && text[op.Length] == '(' &&
                text.StartsWith(op, StringComparison.OrdinalIgnoreCase))
            {
                inner = text[(op.Length + 1)..^1];
                return true;
            }
            inner = "";
            return false;
        }

        private static bool ParseNode(string text, List<LocationSegment> output, bool insideCompound, int depth)
        {
            // complement > join/order > complement > span is the deepest legal nesting.
            if (depth > 3)
                return false;

            if (TryUnwrap(text, "complement", out var inner))
            {
                var sub = new List<LocationSegment>();
                if (!ParseNode(inner, sub, insideCompound, depth + 1))
                    return false;
                if (sub.Any(s => s.IsComplement))
                    return false; // double complement
                sub.Reverse();
                output.AddRange(sub.Select(s => s with { IsComplement = true }));
                return true;
            }

            if (TryUnwrap(text, "join", out inner) || TryUnwrap(text, "order", out inner) ||
                TryUnwrap(text, "bond", out inner))
            {
                if (insideCompound)
                    return false; // join/order cannot be nested
                var items = SplitTopLevel(inner);
                if (items is null)
                    return false;
                // A trailing comma ("...,)") occurs in old records; drop it as Biopython does.
                if (items.Count > 1 && items[^1].Length == 0)
                    items.RemoveAt(items.Count - 1);
                foreach (var item in items)
                {
                    if (!ParseNode(item, output, insideCompound: true, depth + 1))
                        return false;
                }
                return true;
            }

            if (!TryParseSpan(text, out var segment))
                return false;
            output.Add(segment);
            return true;
        }

        private static List<string>? SplitTopLevel(string text)
        {
            var items = new List<string>();
            int depth = 0, start = 0;
            for (int i = 0; i < text.Length; i++)
            {
                char c = text[i];
                if (c == '(') depth++;
                else if (c == ')') { if (--depth < 0) return null; }
                else if (c == ',' && depth == 0)
                {
                    items.Add(text[start..i]);
                    start = i + 1;
                }
            }
            if (depth != 0)
                return null;
            items.Add(text[start..]);
            return items;
        }

        private static bool TryParseSpan(string text, out LocationSegment segment)
        {
            segment = default;
            string? accession = null;
            int? version = null;

            var remote = SegmentRemoteRegex().Match(text);
            if (remote.Success)
            {
                accession = remote.Groups["acc"].Value;
                if (remote.Groups["ver"].Success)
                {
                    if (!int.TryParse(remote.Groups["ver"].Value, NumberStyles.None, CultureInfo.InvariantCulture, out var v))
                        return false;
                    version = v;
                }
                text = text[remote.Length..];
            }

            var match = SpanRegex().Match(text);
            if (!match.Success)
                return false;

            if (!TryParsePosition(match.Groups["a"].Value, lower: true, out var start, out var startMarked))
                return false;

            string separator = match.Groups["sep"].Value;
            if (separator.Length == 0)
            {
                // Single base "n" (possibly fuzzy).
                if (!TryParsePosition(match.Groups["a"].Value, lower: false, out var last, out _))
                    return false;
                segment = new LocationSegment(start, last, false, accession, version,
                    IsStartBefore: startMarked);
                return true;
            }

            if (!TryParsePosition(match.Groups["b"].Value, lower: false, out var end, out var endMarked))
                return false;

            if (separator == "^")
            {
                // INSDC 3.4.2: a site between two ADJOINING bases; "n^1" is the origin of a circular molecule.
                if (startMarked || endMarked || (end != start + 1 && end != 1))
                    return false;
                segment = new LocationSegment(start, end, false, accession, version, IsBetween: true);
                return true;
            }

            // ".." span, or the deprecated single-base-from-range "n.m" (kept as the range it lies in).
            segment = new LocationSegment(start, end, false, accession, version,
                IsStartBefore: startMarked, IsEndAfter: endMarked);
            return true;
        }

        private static bool TryParsePosition(string text, bool lower, out int value, out bool marked)
        {
            value = 0;
            marked = text.Length > 0 && (text[0] == '<' || text[0] == '>');
            if (marked)
                text = text[1..];
            else if (text.Length > 0 && (text[^1] == '<' || text[^1] == '>'))
            {
                marked = true; // "123>" (common third-party spelling)
                text = text[..^1];
            }

            var numbers = DigitsRegex().Matches(text);
            if (numbers.Count == 0)
                return false;

            bool first = true;
            foreach (Match m in numbers)
            {
                if (!int.TryParse(m.Value, NumberStyles.None, CultureInfo.InvariantCulture, out var n))
                    return false;
                if (first || (lower ? n < value : n > value))
                    value = n;
                first = false;
            }
            return true;
        }

        internal static bool IsDescending(LocationSegment s) =>
            s.Accession is null && !s.IsBetween && s.End < s.Start;

        /// <summary>
        /// Splits segments that run over the origin of a circular molecule (written "2644..159") into
        /// start..length followed by 1..end, as Biopython does for circular records.
        /// </summary>
        internal static List<LocationSegment> WrapOrigin(IReadOnlyList<LocationSegment> segments, int length)
        {
            var result = new List<LocationSegment>(segments.Count);
            foreach (var s in segments)
            {
                if (IsDescending(s) && s.Start <= length && length > 0)
                {
                    var head = s with { End = length, IsEndAfter = false };
                    var tail = s with { Start = 1, IsStartBefore = false };
                    result.Add(s.IsComplement ? tail : head);
                    result.Add(s.IsComplement ? head : tail);
                }
                else
                {
                    result.Add(s);
                }
            }
            return result;
        }

        private static string Assemble(
            IReadOnlyList<LocationSegment> segments,
            string? localSequence,
            RemoteSequenceResolver? remoteResolver)
        {
            var sb = new StringBuilder();
            foreach (var s in segments)
            {
                if (s.IsBetween)
                    continue;
                var source = localSequence ?? string.Empty;
                if (s.Accession is not null)
                    source = remoteResolver?.Invoke(s.Accession, s.Version) ?? string.Empty;

                int realStart = Math.Max(0, s.Start - 1); // 1-based inclusive
                int realEnd = Math.Min(source.Length, s.End);
                if (realStart >= realEnd)
                    continue;

                var slice = source[realStart..realEnd];
                // IUPAC-aware reverse complement (real records carry N, R, Y, ...); soft-masking is kept on both strands,
                // as Biopython location.extract does.
                sb.Append(s.IsComplement ? SequenceExtensions.ReverseComplementKeepingCase(slice) : slice);
            }
            return sb.ToString();
        }

        private static string ExtractSequenceInternal(
            string fullSequence,
            string? rawLocation,
            IReadOnlyList<(int Start, int End)> parts,
            int start,
            int end,
            bool isComplement,
            bool isCircular)
        {
            if (string.IsNullOrEmpty(fullSequence))
                return "";

            if (TryParseLocation(rawLocation, out var segments))
            {
                if (isCircular)
                    segments = WrapOrigin(segments, fullSequence.Length);
                // A descending span only means something across the origin of a circular molecule.
                else if (segments.Any(IsDescending))
                    return "";
                return Assemble(segments, fullSequence, remoteResolver: null);
            }

            // A Location built by hand (no location string): use its numeric parts.
            var spans = parts ?? Array.Empty<(int, int)>();
            if (spans.Count == 0 && start > 0 && end > 0)
                spans = new[] { (start, end) };
            var forward = Assemble(spans.Select(p => new LocationSegment(p.Item1, p.Item2, false)).ToList(),
                fullSequence, remoteResolver: null);
            return isComplement ? SequenceExtensions.ReverseComplementKeepingCase(forward) : forward;
        }

        /// <summary>
        /// Extracts the sequence for a GenBank feature. Per-segment strands are honoured
        /// (<c>join(complement(a),b)</c>); remote segments contribute nothing (see
        /// <see cref="ResolveLocationSequence(string, string, RemoteSequenceResolver?)"/>).
        /// </summary>
        public static string ExtractSequence(string fullSequence, GenBankParser.Location location)
            => ExtractSequenceInternal(fullSequence, location.RawLocation, location.Parts, location.Start,
                location.End, location.IsComplement, isCircular: false);

        /// <summary>
        /// Extracts the sequence for a GenBank feature of a circular molecule: a span written
        /// across the origin ("2644..159") is read through it.
        /// </summary>
        public static string ExtractSequence(string fullSequence, GenBankParser.Location location, bool isCircular)
            => ExtractSequenceInternal(fullSequence, location.RawLocation, location.Parts, location.Start,
                location.End, location.IsComplement, isCircular);

        /// <summary>
        /// Extracts the sequence for an EMBL feature.
        /// </summary>
        public static string ExtractSequence(string fullSequence, EmblParser.Location location)
            => ExtractSequenceInternal(fullSequence, location.RawLocation, location.Parts, location.Start,
                location.End, location.IsComplement, isCircular: false);

        /// <summary>
        /// Extracts the sequence for an EMBL feature of a circular molecule: a span written
        /// across the origin ("2644..159") is read through it.
        /// </summary>
        public static string ExtractSequence(string fullSequence, EmblParser.Location location, bool isCircular)
            => ExtractSequenceInternal(fullSequence, location.RawLocation, location.Parts, location.Start,
                location.End, location.IsComplement, isCircular);

        #region Remote-aware assembly (INSDC FT 3.4 / 3.5)

        /// <summary>
        /// Resolves a remote-entry span for <see cref="ResolveLocationSequence"/>.
        /// </summary>
        /// <param name="accession">
        /// The remote entry accession (the part before the first '.'/':' in
        /// "accession[.version]:span"), e.g. <c>J00194</c>.
        /// </param>
        /// <param name="version">
        /// The sequence version following the accession ('.N'), or <c>null</c> when the
        /// reference carries no explicit version (INSDC FT 3.4.2.1(e)).
        /// </param>
        /// <returns>
        /// The FULL sequence (5'-to-3', base 1 first) of the referenced remote entry, or
        /// <c>null</c> when the caller cannot supply it. The library performs the 1-based
        /// inclusive slicing and any strand handling itself; the resolver only fetches.
        /// </returns>
        public delegate string? RemoteSequenceResolver(string accession, int? version);

        /// <summary>
        /// Assembles the FULL feature sequence for a parsed location, splicing local spans
        /// (taken from <paramref name="localSequence"/>) together with remote spans (fetched
        /// through the caller-supplied <paramref name="remoteResolver"/>), honouring the
        /// INSDC Feature Table location semantics: segment order under <c>join</c>/<c>order</c>,
        /// reverse-complement under <c>complement(...)</c>, 1-based inclusive coordinates, and
        /// the <c>&lt;</c>/<c>&gt;</c> partial markers.
        /// </summary>
        /// <remarks>
        /// <para>
        /// The library is offline-first and performs NO network I/O itself. Resolving the
        /// sequence of a remote entry referenced in a location is delegated to the caller via
        /// <paramref name="remoteResolver"/> (the caller does any network/database access);
        /// this method does the assembly. When the location contains no remote reference the
        /// resolver is never invoked and the result is identical to a local extraction.
        /// </para>
        /// <para>
        /// Assembly rules (INSDC FT Definition v11.x, §3.4–3.5):
        /// </para>
        /// <list type="bullet">
        /// <item><description>
        /// Base 1 is the first base (5' end); a span <c>n..m</c> selects bases n..m inclusive
        /// (1-based). A single base number <c>n</c> selects base n.
        /// </description></item>
        /// <item><description>
        /// <c>join(a,b,...)</c> places the elements end-to-end in the listed order;
        /// <c>order(a,b,...)</c> assembles the same ordered concatenation.
        /// </description></item>
        /// <item><description>
        /// <c>complement(location)</c> reads the complement of the span in its 5'-to-3'
        /// direction, i.e. the reverse complement. <c>complement(join(a,b))</c> joins the
        /// elements first and then reverse-complements the whole result — equivalent to
        /// <c>join(complement(b),complement(a))</c> (segment order is reversed).
        /// </description></item>
        /// <item><description>
        /// A remote element <c>accession[.version]:span</c> is sliced from the resolver-supplied
        /// remote sequence with the same 1-based inclusive convention.
        /// </description></item>
        /// <item><description>
        /// The <c>&lt;</c>/<c>&gt;</c> partial markers mean the true endpoint lies beyond the
        /// stated number; the stated number is the only available coordinate, so assembly uses
        /// it as written.
        /// </description></item>
        /// </list>
        /// <para>
        /// Missing-resolver / resolver-returns-null behaviour: when a remote element is present
        /// and <paramref name="remoteResolver"/> is <c>null</c>, or the resolver returns
        /// <c>null</c>/empty for that accession, the remote element contributes nothing (empty
        /// string) to the assembly — the local spans are still spliced in their correct
        /// positions. This mirrors the existing local extraction, which clamps out-of-range
        /// spans rather than throwing.
        /// </para>
        /// </remarks>
        /// <param name="rawLocation">
        /// The raw location string as parsed from the feature table, e.g.
        /// <c>join(1..10,J00194.1:5..14)</c> or <c>complement(join(1..5,X.1:1..4))</c>.
        /// </param>
        /// <param name="localSequence">The full sequence of the local entry (base 1 first).</param>
        /// <param name="remoteResolver">
        /// Caller-supplied delegate that returns the full sequence of a remote entry, or
        /// <c>null</c>. May be <c>null</c> when the caller knows the location is local-only.
        /// </param>
        /// <returns>The assembled feature sequence.</returns>
        public static string ResolveLocationSequence(
            string rawLocation,
            string localSequence,
            RemoteSequenceResolver? remoteResolver)
        {
            return TryParseLocation(rawLocation, out var segments)
                ? Assemble(segments, localSequence, remoteResolver)
                : string.Empty;
        }

        /// <summary>
        /// Convenience overload that assembles directly from a parsed
        /// <see cref="EmblParser.Location"/> using its preserved <c>RawLocation</c>.
        /// </summary>
        public static string ResolveLocationSequence(
            EmblParser.Location location,
            string localSequence,
            RemoteSequenceResolver? remoteResolver)
            => ResolveLocationSequence(location.RawLocation, localSequence, remoteResolver);

        [GeneratedRegex(@"^(?<a>[<>]?(?:\d+|\(\d+\.\d+\)|one-of\(\d+(?:,\d+)*\))[<>]?)(?:(?<sep>\.\.|\.|\^)(?<b>[<>]?(?:\d+|\(\d+\.\d+\)|one-of\(\d+(?:,\d+)*\))[<>]?))?$")]
        private static partial Regex SpanRegex();

        [GeneratedRegex(@"\d+")]
        private static partial Regex DigitsRegex();

        // INSDC FT 3.4.2.1(e): a remote-entry prefix "accession[.version]:" on a segment.
        [GeneratedRegex(@"^(?<acc>[A-Za-z][A-Za-z0-9_]*)(?:\.(?<ver>\d+))?:")]
        private static partial Regex SegmentRemoteRegex();

        #endregion
    }
}

