using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-SCAFFOLD-001 B10 P35: ABySS 2.3.7 abyss-fatoagp (the Perl script of the abyss-pe goal scaftigs), verified byte for byte against the real one.
// Its contig names, masking and part numbering are its own: it is not the quast-style split of GenomeAssemblyAnalyzer.SplitScaffoldsToAgp.

/// <summary>Parameters of <see cref="SequenceAssembler.AbyssFatoAgp"/> (<c>FATOAGP_OPTIONS</c>).</summary>
public sealed record AbyssFatoAgpOptions
{
    /// <summary><c>-s</c>: scaffolds with fewer A, C, G, T than this are left out.</summary>
    public int MinScaffoldLength { get; init; } = 200;
    /// <summary><c>-S</c>: scaftigs shorter than this are turned into <c>N</c>s (and joined with the gaps around them).</summary>
    public int MinScaftigLength { get; init; } = 50;
}

/// <summary>Result of <see cref="SequenceAssembler.AbyssFatoAgp"/>.</summary>
/// <param name="Contigs">The scaftig FASTA (<c>-f</c>), names <c>contigSCAFFOLD_n</c>.</param>
/// <param name="Agp">The AGP rows, object <c>scaffoldSCAFFOLD</c>.</param>
public sealed record AbyssFatoAgpResult(string Contigs, string Agp);

public static partial class SequenceAssembler
{
    /// <summary>
    /// ABySS 2.3.7 <c>abyss-fatoagp -s N -S N -f contigs.fa scaffolds.fa &gt; scaffolds.agp</c>: splits scaffolds at their runs of <c>N</c> into scaftigs and
    /// describes the scaffolds in AGP. Every record is a header line and one sequence line. Leading and trailing <c>N</c>s are removed, gaps are
    /// <c>N ... scaffold yes paired-ends</c> rows.
    /// </summary>
    /// <param name="fasta">The scaffolds.</param>
    /// <param name="options">The length limits.</param>
    /// <exception cref="ArgumentException">A record does not start with a header line (the script dies; a sequence on several lines does this).</exception>
    public static AbyssFatoAgpResult AbyssFatoAgp(string fasta, AbyssFatoAgpOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(fasta);
        var o = options ?? new AbyssFatoAgpOptions();
        var contigs = new StringBuilder();
        var agp = new StringBuilder();
        var lines = fasta.Split('\n');
        int n = lines[^1].Length == 0 ? lines.Length - 1 : lines.Length;
        for (int i = 0; i < n; i += 2)
        {
            if (lines[i].Length == 0 || lines[i][0] != '>') throw new ArgumentException("fasta: expected a header line (abyss-fatoagp reads one sequence line per record).", nameof(fasta));
            if (i + 1 >= n) break;
            int space = 0;
            while (space < lines[i].Length && !char.IsWhiteSpace(lines[i][space])) space++;
            string id = lines[i][1..space];

            // mask the scaftigs shorter than -S, then trim the N's
            var sequence = lines[i + 1].ToCharArray();
            foreach (var (start, length, gap) in AbyssRuns(sequence))
                if (!gap && length < o.MinScaftigLength) Array.Fill(sequence, 'N', start, length);
            string scaffold = new string(sequence).Trim('N', 'n');
            if (scaffold.Length == 0 || scaffold.Count(c => "ACGTacgt".Contains(c, StringComparison.Ordinal)) < o.MinScaffoldLength) continue;

            int part = 0;
            foreach (var (start, length, gap) in AbyssRuns(scaffold))
            {
                agp.Append(CultureInfo.InvariantCulture, $"scaffold{id}\t{start + 1}\t{start + length}\t{part + 1}\t");
                if (gap)
                {
                    agp.Append(CultureInfo.InvariantCulture, $"N\t{length}\tscaffold\tyes\tpaired-ends\n");
                }
                else
                {
                    string name = string.Create(CultureInfo.InvariantCulture, $"contig{id}_{part / 2}");
                    agp.Append(CultureInfo.InvariantCulture, $"W\t{name}\t1\t{length}\t+\n");
                    contigs.Append('>').Append(name).Append('\n').Append(scaffold, start, length).Append('\n');
                }

                part++;
            }
        }

        return new AbyssFatoAgpResult(contigs.ToString(), agp.ToString());
    }

    /// <summary>The maximal runs of <c>[Nn]</c> and of other characters.</summary>
    private static IEnumerable<(int Start, int Length, bool Gap)> AbyssRuns(IReadOnlyList<char> sequence)
    {
        for (int start = 0; start < sequence.Count;)
        {
            bool gap = sequence[start] is 'N' or 'n';
            int end = start + 1;
            while (end < sequence.Count && sequence[end] is 'N' or 'n' == gap) end++;
            yield return (start, end - start, gap);
            start = end;
        }
    }

    private static IEnumerable<(int Start, int Length, bool Gap)> AbyssRuns(string sequence) => AbyssRuns(sequence.ToCharArray());
}
