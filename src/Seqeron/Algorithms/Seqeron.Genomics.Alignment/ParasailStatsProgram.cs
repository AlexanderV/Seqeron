// Port of parasail 2.6.2 apps/parasail_stats.c (BSD-style licence, THIRD-PARTY-NOTICES.md).
using System.Globalization;
using System.Text;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Alignment;

/// <summary>The outcome of one run of the <c>parasail_stats</c> command line.</summary>
/// <param name="ExitCode">The exit status.</param>
/// <param name="StdOut">The standard output.</param>
/// <param name="StdErr">The standard error.</param>
public sealed record ParasailStatsRunResult(int ExitCode, string StdOut, string StdErr);

/// <summary>
/// The command line <c>parasail_stats file</c> of parasail 2.6.2 on in-memory files: the number of records, the residues, the shortest and longest record and the mean and standard deviation of the lengths
/// (<see cref="ParasailSequenceStatistics"/>) of a FASTA / FASTQ file, gzip included, with the program's messages and exit status.
/// </summary>
public static class ParasailStatsProgram
{
    private const string Usage = "\nusage: parasail_stats file \n\n";

    /// <summary>Runs the program.</summary>
    /// <param name="args">The arguments after the program name: exactly one, the file; a name beginning with <c>stdin</c> reads the standard input.</param>
    /// <param name="files">The content of the files.</param>
    /// <param name="standardInput">What is piped to the program, or null for nothing.</param>
    /// <param name="cancellationToken">Cancellation token.</param>
    public static ParasailStatsRunResult Run(IReadOnlyList<string> args, IReadOnlyDictionary<string, byte[]> files, byte[]? standardInput = null, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(args);
        ArgumentNullException.ThrowIfNull(files);
        if (args.Count != 1)
            return Failed((args.Count > 1 ? "Too many arguments.\n" : "Missing input file.\n") + Usage);
        string name = args[0] ?? throw new ArgumentException("An argument is null.", nameof(args));
        byte[]? content;
        if (name.StartsWith("stdin", StringComparison.Ordinal))
            content = standardInput ?? [];
        else if (!files.TryGetValue(name, out content))
            return Failed(ParasailSequenceFile.OpenFailure + "parasail_sequences_from_file(" + name + ") failed\n" + Usage);

        var s = ParasailSequenceStatistics.FromSequenceFile(content, cancellationToken);
        var output = new StringBuilder();
        void Line(string label, string value) => output.Append(label.PadLeft(25)).Append(": ").Append(value).Append('\n');
        // %f of a float; 0.0 / 0.0 of the x86-64 build is the negative quiet NaN, which glibc prints as -nan
        static string Real(float value) => float.IsNaN(value) ? "-nan" : CFormat.Fixed(value, 6);
        Line("sequence count", s.Count.ToString(CultureInfo.InvariantCulture));
        Line("character count", s.Characters.ToString(CultureInfo.InvariantCulture));
        Line("shortest sequence", s.Shortest.ToString(CultureInfo.InvariantCulture));
        Line("longest sequence", s.Longest.ToString(CultureInfo.InvariantCulture));
        Line("sequence length mean", Real(s.Mean));
        Line("sequence length stddev", Real(s.StandardDeviation));
        return new ParasailStatsRunResult(0, output.ToString(), string.Empty);
    }

    private static ParasailStatsRunResult Failed(string message) => new(1, string.Empty, message);
}
