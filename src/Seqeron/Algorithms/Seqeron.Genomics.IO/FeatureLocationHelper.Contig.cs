using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.IO
{
    public static partial class FeatureLocationHelper
    {
        /// <summary>
        /// One element of a GenBank CONTIG / EMBL CO <c>join()</c>: either a span of another entry or a gap.
        /// </summary>
        /// <param name="Segment">The referenced span, or null for a gap.</param>
        /// <param name="GapLength">
        /// Number of bases of a <c>gap(n)</c> / <c>gap(unkn)</c>; null for a span and for <c>gap()</c>.
        /// </param>
        /// <param name="IsUnknownGapLength">True for <c>gap()</c> and <c>gap(unkn)</c>.</param>
        public readonly record struct ContigElement(
            LocationSegment? Segment,
            int? GapLength = null,
            bool IsUnknownGapLength = false)
        {
            /// <summary>True when this element is a gap.</summary>
            public bool IsGap => Segment is null;
        }

        /// <summary>
        /// Parses a CONTIG / CO expression (GenBank release notes 3.4.15; EMBL User Manual 3.4.14):
        /// <c>join()</c> of remote <c>accession[.version]:span</c> elements, optionally under
        /// <c>complement()</c>, and of the gap operators <c>gap()</c>, <c>gap(n)</c>, <c>gap(unkn)</c>.
        /// </summary>
        /// <returns>False for a malformed expression or an element without an accession.</returns>
        public static bool TryParseContig(string? contig, out IReadOnlyList<ContigElement> elements)
        {
            var result = new List<ContigElement>();
            elements = result;
            if (string.IsNullOrWhiteSpace(contig))
                return false;

            string text = new(contig.Where(c => !char.IsWhiteSpace(c)).ToArray());
            if (!ParseContigNode(text, result, depth: 0) || result.Count == 0)
            {
                result.Clear();
                return false;
            }
            return true;
        }

        private static bool ParseContigNode(string text, List<ContigElement> output, int depth)
        {
            // complement(join(complement(span),..)) is the deepest meaningful nesting.
            if (depth > 3)
                return false;

            if (TryUnwrap(text, "complement", out var inner))
            {
                var sub = new List<ContigElement>();
                if (!ParseContigNode(inner, sub, depth + 1) ||
                    sub.Any(e => e.Segment is { IsComplement: true }))
                {
                    return false;
                }
                sub.Reverse();
                output.AddRange(sub.Select(e => e.Segment is { } s
                    ? e with { Segment = s with { IsComplement = true } }
                    : e));
                return true;
            }

            if (TryUnwrap(text, "join", out inner))
            {
                var items = SplitTopLevel(inner);
                return items is not null && items.All(item => ParseContigNode(item, output, depth + 1));
            }

            var gap = ContigGapRegex().Match(text);
            if (gap.Success)
            {
                bool unknown = gap.Groups["unk"].Success;
                if (gap.Groups["n"].Value.Length == 0)
                {
                    if (unknown)
                        return false; // "unk" must be followed by an integer
                    output.Add(new ContigElement(null, null, IsUnknownGapLength: true));
                    return true;
                }
                if (!int.TryParse(gap.Groups["n"].Value, NumberStyles.None, CultureInfo.InvariantCulture, out int n))
                    return false;
                output.Add(new ContigElement(null, n, unknown));
                return true;
            }

            if (!TryParseSpan(text, out var segment) || segment.Accession is null || segment.IsBetween ||
                segment.Start < 1 || segment.End < segment.Start)
            {
                return false;
            }
            output.Add(new ContigElement(segment));
            return true;
        }

        // The longest string .NET can create (System.String.MaxLength, which is not public).
        private const int MaxAssembledLength = 0x3FFFFFDF;

        /// <summary>
        /// Builds the sequence of a CONTIG / CO expression: the referenced spans (reverse-complemented
        /// under <c>complement()</c>, letter case as supplied) joined in order, each gap written as a run
        /// of <c>N</c> of its stated length. No network I/O: entries come from
        /// <paramref name="resolver"/> (a referenced entry that is itself a CON record must be resolved
        /// to its assembled sequence by the caller).
        /// </summary>
        /// <param name="contig">The CONTIG / CO expression.</param>
        /// <param name="resolver">Returns the full sequence of an entry.</param>
        /// <param name="unknownGapLength">
        /// Number of <c>N</c> written for <c>gap()</c>, which states no length. Required only when the
        /// expression contains <c>gap()</c>.
        /// </param>
        /// <exception cref="FormatException">The expression is malformed.</exception>
        /// <exception cref="InvalidOperationException">
        /// An entry cannot be resolved, is shorter than the referenced span, a <c>gap()</c> has no
        /// length, or the stated spans and gaps add up to more than a string can hold (1,073,741,791
        /// characters; checked before any entry is resolved). A partial assembly is never returned.
        /// </exception>
        public static string AssembleContig(
            string contig,
            RemoteSequenceResolver resolver,
            int? unknownGapLength = null)
        {
            ArgumentNullException.ThrowIfNull(resolver);
            if (unknownGapLength is < 0)
                throw new ArgumentOutOfRangeException(nameof(unknownGapLength));
            if (!TryParseContig(contig, out var elements))
                throw new FormatException("Malformed CONTIG/CO expression.");

            // The stated lengths give the result length up front; refuse what cannot be built.
            long total = 0;
            foreach (var element in elements)
            {
                total += element.Segment is { } span
                    ? (long)span.End - span.Start + 1
                    : element.GapLength ?? unknownGapLength ?? 0;
                if (total > MaxAssembledLength)
                    throw new InvalidOperationException(
                        $"The CONTIG/CO expression describes more than {MaxAssembledLength} residues, " +
                        "the longest sequence that can be assembled.");
            }

            var cache = new Dictionary<(string, int?), string?>();
            var sb = new StringBuilder();
            foreach (var element in elements)
            {
                if (element.Segment is not { } s)
                {
                    int length = element.GapLength ?? unknownGapLength
                        ?? throw new InvalidOperationException(
                            "gap() states no length; pass unknownGapLength to assemble the sequence.");
                    sb.Append('N', length);
                    continue;
                }

                var key = (s.Accession!, s.Version);
                if (!cache.TryGetValue(key, out var source))
                    cache[key] = source = resolver(s.Accession!, s.Version);

                string name = s.Version is { } v ? $"{s.Accession}.{v}" : s.Accession!;
                if (string.IsNullOrEmpty(source))
                    throw new InvalidOperationException($"CONTIG entry {name} could not be resolved.");
                if (s.End > source.Length)
                    throw new InvalidOperationException(
                        $"CONTIG span {s.Start}..{s.End} exceeds the {source.Length} residues of {name}.");

                var slice = source[(s.Start - 1)..s.End];
                sb.Append(s.IsComplement ? SequenceExtensions.ReverseComplementKeepingCase(slice) : slice);
            }
            return sb.ToString();
        }

        [GeneratedRegex(@"^gap\((?<unk>unk)?(?<n>\d*)\)$")]
        private static partial Regex ContigGapRegex();
    }
}
