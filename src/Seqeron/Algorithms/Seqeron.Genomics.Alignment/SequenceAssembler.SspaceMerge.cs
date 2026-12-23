using System.Text;

namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-SCAFFOLD-001 R16-WP8 (A23-8): the contig merging of SSPACE-Basic 2.0/2.1.1 (SSPACE_Basic_v2.0.pl, sub mergeContigs: chunk 50, -n minimum overlap,
// $max_count_trim 10), verified against the real scaffolds of apt sspace 2.1.1+dfsg-7 on generated genomes. The Perl source ships in the distro package and was read as text.

public static partial class SequenceAssembler
{
    private const int SspaceChunk = 50, SspaceMaxCountTrim = 10;

    /// <summary>
    /// Spells a path as SSPACE-Basic's <c>mergeContigs</c> does. A positive estimate is that many <c>N</c>. For an estimate ≤ 0 SSPACE does not use the number: it looks
    /// for the last 50 bases of the previous contig (the "word") inside the first 50 bases of the next contig, dropping bases from the left of the word down to
    /// <paramref name="minOverlap"/> (<c>-n</c>, default 15) and then, up to ten times, from its right; when the (shortened) word starts within the first ten bases of the
    /// next contig the two are merged on it (the overlap is written in lower case), otherwise a single <c>n</c> joins them.
    /// </summary>
    private static string SpellScaffoldSspace(
        List<PlacedContig> path, IReadOnlyList<string> contigs, int[] joinGap, char gapCharacter, int minOverlap, int[]? mergedOverlaps = null)
    {
        var prevSeq = new StringBuilder();
        string word = "";
        for (int i = 0; i < path.Count; i++)
        {
            string seq = contigs[path[i].Contig];
            if (path[i].Reversed) seq = SspaceReverseComplement(seq);   // Perl tr/ATGC/TACG/: lower-case merged bases are reversed but not complemented
            if (i == 0)
            {
                prevSeq.Append(seq);
            }
            else
            {
                int gap = joinGap[path[i].EntryEnd];
                if (gap > 0)
                {
                    prevSeq.Append(gapCharacter, gap).Append(seq);
                }
                else
                {
                    string template = seq.Length <= SspaceChunk ? seq : seq[..SspaceChunk];
                    string dw = word;
                    int countTrim = 0;
                    while (dw.Length > 0 && !template.Contains(dw, StringComparison.Ordinal))
                    {
                        dw = dw[1..];
                        if (dw.Length < minOverlap)
                        {
                            countTrim++;
                            if (countTrim >= SspaceMaxCountTrim) break;
                            dw = word[..Math.Max(0, word.Length - countTrim)];
                        }
                    }

                    int start = -1;
                    if (dw.Length > 0)
                    {
                        // ^\S{0,10}dw(.*): the greedy prefix prefers the largest offset.
                        for (int off = Math.Min(SspaceMaxCountTrim, seq.Length); off >= 0 && start < 0; off--)
                        {
                            if (off + dw.Length <= seq.Length && string.CompareOrdinal(seq, off, dw, 0, dw.Length) == 0) start = off;
                        }
                    }

                    int last = start >= 0 ? prevSeq.ToString().LastIndexOf(dw, StringComparison.OrdinalIgnoreCase) : -1;
                    if (last >= 0)
                    {
                        prevSeq.Length = last;
                        prevSeq.Append(dw.ToLowerInvariant()).Append(seq, start + dw.Length, seq.Length - start - dw.Length);
                        if (mergedOverlaps is not null) mergedOverlaps[i] = dw.Length;
                    }
                    else
                    {
                        prevSeq.Append('n').Append(seq);
                    }
                }
            }

            word = seq.Length <= SspaceChunk ? seq : seq[^SspaceChunk..];
        }

        return prevSeq.ToString();
    }
}
