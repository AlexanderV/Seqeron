// Port of parasail 2.6.2 apps/parasail_aligner.cpp, with what it uses of src/parser.c (parasail_sequences_from_file, parasail_sequences_pack) and src/io.c (parasail_open) - BSD-style licence, THIRD-PARTY-NOTICES.md.
#pragma warning disable S3776, S107, S1199, S3358, S1121 // the control flow of the ported program is kept
#pragma warning disable S3871 // the two exceptions are the exit() and the signal of the program and never leave Run
using System.Diagnostics;
using System.Globalization;
using System.IO.Compression;
using System.Text;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Alignment;

/// <summary>The outcome of one run of the <c>parasail_aligner</c> command line.</summary>
/// <param name="ExitCode">The exit status.</param>
/// <param name="StdOut">The standard output.</param>
/// <param name="StdErr">The standard error.</param>
/// <param name="Files">The files the program wrote: the output file and, for the <c>_table</c> functions, one <c>parasail_i_j.txt</c> per pair.</param>
public sealed record ParasailAlignerRunResult(int ExitCode, string StdOut, string StdErr, IReadOnlyDictionary<string, string> Files);

/// <summary>What <c>parasail_aligner</c> reads from the machine it runs on.</summary>
/// <param name="PhysicalMemoryBytes">The physical memory (half of it is the default memory budget, printed by <c>-h</c>, <c>-v</c> and <c>-V</c>); 0 = the memory available to this process.</param>
/// <param name="Processors">The default number of OpenMP threads (printed by <c>-v</c>); 0 = the processors of this process.</param>
/// <param name="InstructionSet">What the dispatcher finds on the processor: it chooses the vector width of a function whose name has none.</param>
public sealed record ParasailAlignerHost(long PhysicalMemoryBytes = 0, int Processors = 0, ParasailInstructionSet InstructionSet = ParasailInstructionSet.Avx2);

/// <summary>
/// The command line <c>parasail_aligner</c> of parasail 2.6.2 (the x86-64 build) on in-memory files: the options <c>a A b c C d e E f g G h i k l m M o O p q r s t v V x X</c> with glibc <c>getopt</c>, the function names of the library
/// (<see cref="ParasailFunction"/>), built-in and file matrices, FASTA / FASTQ input as <c>kseq</c> reads it (gzip included), the exact-match filter of its suffix array, and every output: the CSV lines, edges, graph,
/// EMBOSS, SAM, SAMH, SSW and the score tables, with the program's messages and exit status. Alignments run one after another, whatever <c>-t</c> says.
/// </summary>
/// <remarks>
/// Where the program reads or writes outside its buffers its behaviour is undefined; the port then reads zeros, or refuses the run with a message of its own: a <c>$</c> inside a sequence with a traceback format,
/// <c>sw_blocked</c> with a position-specific matrix or a matrix of more than 24 columns.
/// </remarks>
public static class ParasailAlignerProgram
{
    private const string ProgramName = "parasail_aligner";
    private const string OptionString = "a:A:b:c:Cde:Ef:g:Ghi:k:l:m:M:o:O:pq:r:s:t:vVxX:";
    private const string SegmentationFault = "Caught SIGSEGV: Segmentation Fault\n";
    private const double GB = 1.0E-9;

    /// <summary>Runs the program.</summary>
    /// <param name="args">The arguments after the program name.</param>
    /// <param name="files">The content of the files named by <c>-f</c>, <c>-q</c> and <c>-m</c>.</param>
    /// <param name="standardInput">What is piped to the program, or null when nothing is: with a text the program reads it as the <c>-f</c> file, or as the <c>-q</c> file when <c>-f</c> is given.</param>
    /// <param name="host">The memory, processors and instruction set of the machine.</param>
    /// <param name="cancellationToken">Cancellation token.</param>
    public static ParasailAlignerRunResult Run(IReadOnlyList<string> args, IReadOnlyDictionary<string, string> files, string? standardInput = null, ParasailAlignerHost? host = null, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(files);
        return Run(args, files.ToDictionary(f => f.Key, f => Encoding.UTF8.GetBytes(f.Value), StringComparer.Ordinal),
            standardInput is null ? null : Encoding.UTF8.GetBytes(standardInput), host, cancellationToken);
    }

    /// <summary>Runs the program on files of bytes (gzip-compressed sequence files are read as parasail's zlib reader reads them).</summary>
    public static ParasailAlignerRunResult Run(IReadOnlyList<string> args, IReadOnlyDictionary<string, byte[]> files, byte[]? standardInput, ParasailAlignerHost? host = null, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(args);
        ArgumentNullException.ThrowIfNull(files);
        var run = new Session(files, standardInput, host ?? new ParasailAlignerHost(), cancellationToken);
        int exit;
        try
        {
            exit = run.Main([.. args.Select(a => Latin1(Encoding.UTF8.GetBytes(a ?? throw new ArgumentException("An argument is null."))))]);
        }
        catch (ExitException e)
        {
            exit = e.Code;
        }
        catch (CrashException e)
        {
            // _exit in the signal handler: what stdio had not flushed is lost
            run.DropUnflushed();
            run.Error.Append(e.Message);
            exit = 1;
        }

        return new ParasailAlignerRunResult(exit, Utf8(run.Out), Utf8(run.Error), run.Files.ToDictionary(f => Utf8(f.Key), f => Utf8(f.Value), StringComparer.Ordinal));
    }

    private static string Latin1(byte[] bytes) => Encoding.Latin1.GetString(bytes);

    private static string Utf8(string latin1) => Encoding.UTF8.GetString(Encoding.Latin1.GetBytes(latin1));

    private static string Utf8(StringBuilder latin1) => Utf8(latin1.ToString());

    private sealed class ExitException(int code) : Exception
    {
        internal int Code { get; } = code;
    }

    private sealed class CrashException(string message = SegmentationFault) : Exception(message);

    private sealed class Options
    {
        internal string FunctionName = "sw_stats_striped_16";
        internal string? FileName, QueryName, MatrixName, OutputFormat, Aliases;
        internal string OutputName = "parasail.csv";
        internal bool OutputFromUser, UseFilter = true, CaseSensitive, UseDna, PairsOnly, Edges, Graph, Verbose, VerboseMemory;
        internal int Cutoff = 7, Threads = -1, BandSize = 3, GapOpen = 10, GapExtend = 1, Match = 1, Mismatch, Aol = 80, Sim = 40, Os = 30;
        internal long BatchSize;
        internal ulong MemoryBudget;
    }

    // one record of parasail_sequences_from_file
    private readonly record struct Sequence(string? Name, string? Residues, string? Quality);

    // the result of one call: null Result = parasail returned NULL; Striped = the trace table has the layout of the vectors
    private sealed record Call(ParasailResult? Result, bool Striped = false);

    private sealed class Session(IReadOnlyDictionary<string, byte[]> input, byte[]? standardInput, ParasailAlignerHost host, CancellationToken cancellationToken)
    {
        internal readonly StringBuilder Out = new();
        internal readonly StringBuilder Error = new();
        internal readonly Dictionary<string, StringBuilder> Files = new(StringComparer.Ordinal);

        private StringBuilder? _fop;
        // the lengths at the last fflush (the program's eprintf flushes, its fprintf does not)
        private int _outFlushed, _fopFlushed;
        private byte[]? _stdin = standardInput;
        private Options _o = new();
        private ParasailFunction _function = null!;
        private ParasailMatrix _matrix = null!;
        private string _packed = "";
        private List<int> _begin = [];
        private List<int> _end = [];
        private List<Sequence> _sequences = [];
        private List<Sequence> _queries = [];
        private int _crossover = -1;
        private bool _hasQuery;

        private ulong PhysicalMemory => (ulong)(host.PhysicalMemoryBytes > 0 ? host.PhysicalMemoryBytes : GC.GetGCMemoryInfo().TotalAvailableMemoryBytes);

        // what stdio still held when the process ended: the text after the last flush, less the whole blocks already written out
        internal void DropUnflushed()
        {
            static void Drop(StringBuilder s, int flushed) => s.Length = flushed + (s.Length - flushed) / 4096 * 4096;

            Drop(Out, _outFlushed);
            if (_fop is not null && !ReferenceEquals(_fop, Out))
                Drop(_fop, _fopFlushed);
        }

        private void Flush()
        {
            _outFlushed = Out.Length;
            _fopFlushed = _fop?.Length ?? 0;
        }

        private static string Seconds(long since) => CFormat.Fixed(Stopwatch.GetElapsedTime(since).TotalSeconds, 4);

        private static string Label(string label) => label.PadLeft(20) + ": ";

        private void Say(string label, string value)
        {
            Out.Append(Label(label)).Append(value).Append('\n');
            _outFlushed = Out.Length;
        }

        private void EdgesCount(ulong edges) => Out.Append(Label("edges count")).Append(edges).Append('\n');

        private static string Number(long value) => value.ToString(CultureInfo.InvariantCulture);

        private static string Memory(ulong bytes) => CFormat.Fixed(bytes * GB, 4) + " GB";

        private ExitException Fail(string message)
        {
            Error.Append(message);
            return new ExitException(1);
        }

        private ExitException Help()
        {
            Error.Append("\nusage: " + ProgramName + " [-a funcname] [-c cutoff] [-x] [-e gap_extend] [-o gap_open] [-m matrix] [-t threads] [-d] [-M match] [-X mismatch] [-k band size (for nw_banded)] [-l AOL] [-s SIM] "
                + "[-i OS] [-v] [-V] -f file [-q query_file] [-g output_file] [-O output_format {EMBOSS,SAM,SAMH,SSW}] [-b batch_size] [-r memory_budget] [-C] [-A alphabet_aliases] \n\n");
            Error.Append("Defaults:\n"
                + "        funcname: sw_stats_striped_16\n"
                + "          cutoff: 7, must be >= 1, exact match length cutoff\n"
                + "              -x: if present, don't use suffix array filter\n"
                + "      gap_extend: 1, must be >= 0\n"
                + "        gap_open: 10, must be >= 0\n"
                + "          matrix: blosum62\n"
                + "              -d: if present, assume DNA alphabet ACGT\n"
                + "           match: 1, must be >= 0\n"
                + "        mismatch: 0, must be >= 0\n"
                + "      threads: system-specific default, must be >= 1\n"
                + "             AOL: 80, must be 0 <= AOL <= 100, percent alignment length\n"
                + "             SIM: 40, must be 0 <= SIM <= 100, percent exact matches\n"
                + "              OS: 30, must be 0 <= OS <= 100, percent optimal score\n"
                + "                                              over self score\n"
                + "              -v: verbose output, report input parameters and timing\n"
                + "              -V: verbose memory output, report memory use\n"
                + "            file: no default, must be in FASTA format\n"
                + "      query_file: no default, must be in FASTA format\n"
                + "     output_file: parasail.csv\n"
                + "   output_format: no default, must be one of {EMBOSS,SAM,SAMH,SSW}\n"
                + "      batch_size: 0 (calculate based on memory budget),\n"
                + "                  how many alignments before writing output\n"
                + "   memory_budget: 2GB or half available from system query (" + CFormat.Fixed(PhysicalMemory / 2.0 * GB, 3) + " GB)\n"
                + "              -C: if present, use case sensitive alignments, matrices, etc.\n"
                + "alphabet_aliases: traceback will treat these pairs of characters as matches,\n"
                + "                  for example, 'TU' for one pair, or multiple pairs as 'XYab'\n");
            return new ExitException(1);
        }

        // ------------------------------------------------------------------------------------------- options

        // strtol, truncated to int as atoi does
        private static int Atoi(string s)
        {
            int i = 0;
            while (i < s.Length && s[i] is ' ' or >= '\t' and <= '\r')
                i++;
            bool negative = i < s.Length && s[i] == '-';
            if (i < s.Length && s[i] is '+' or '-')
                i++;
            long value = 0;
            bool overflow = false;
            for (; i < s.Length && char.IsAsciiDigit(s[i]); i++)
            {
                if (value > (long.MaxValue - (s[i] - '0')) / 10)
                    overflow = true;
                else
                    value = value * 10 + (s[i] - '0');
            }

            if (overflow)
                return unchecked((int)(negative ? long.MinValue : long.MaxValue));
            return unchecked((int)(negative ? -value : value));
        }

        // istream >> long long: 0 when no number can be read, the limit on overflow
        private static long ReadLong(string s)
        {
            int i = 0;
            while (i < s.Length && s[i] is ' ' or >= '\t' and <= '\r')
                i++;
            bool negative = i < s.Length && s[i] == '-';
            if (i < s.Length && s[i] is '+' or '-')
                i++;
            long value = 0;
            for (; i < s.Length && char.IsAsciiDigit(s[i]); i++)
            {
                if (value > (long.MaxValue - (s[i] - '0')) / 10)
                    return negative ? long.MinValue : long.MaxValue;
                value = value * 10 + (s[i] - '0');
            }

            return negative ? -value : value;
        }

        // parse_bytes: istream >> double >> unit
        private ulong ParseBytes(string s)
        {
            int i = 0;
            bool Space(int k) => s[k] is ' ' or >= '\t' and <= '\r';
            while (i < s.Length && Space(i))
                i++;
            int start = i;
            if (i < s.Length && s[i] is '+' or '-')
                i++;
            int digits = 0;
            while (i < s.Length && char.IsAsciiDigit(s[i]))
            {
                i++;
                digits++;
            }

            if (i < s.Length && s[i] == '.')
            {
                i++;
                while (i < s.Length && char.IsAsciiDigit(s[i]))
                {
                    i++;
                    digits++;
                }
            }

            bool brokenExponent = false;
            if (digits > 0 && i < s.Length && s[i] is 'e' or 'E')
            {
                i++;
                if (i < s.Length && s[i] is '+' or '-')
                    i++;
                int exponent = 0;
                for (; i < s.Length && char.IsAsciiDigit(s[i]); i++)
                    exponent++;
                brokenExponent = exponent == 0;
            }

            if (digits == 0 || brokenExponent || !double.TryParse(s.AsSpan(start, i - start), NumberStyles.Float, CultureInfo.InvariantCulture, out double number) || double.IsInfinity(number))
            {
                Error.Append("could not parse memory value\n");
                return 0;
            }

            while (i < s.Length && Space(i))
                i++;
            int unitStart = i;
            while (i < s.Length && !Space(i))
                i++;
            string unit = s[unitStart..i];
            if (unit.Length == 0)
            {
                Error.Append("could not parse memory unit, default to bytes\n");
                unit = "b";
            }

            ulong multiplier = SequenceCase.ToLowerAscii(unit) switch
            {
                "b" or "byte" or "bytes" => 1UL,
                "kb" or "kbyte" or "kbytes" or "kilobyte" or "kilobytes" => 1000UL,
                "mb" or "mbyte" or "mbytes" or "megabyte" or "megabytes" => 1000UL * 1000,
                "gb" or "gbyte" or "gbytes" or "gigabyte" or "gigabytes" => 1000UL * 1000 * 1000,
                _ => 0,
            };
            if (multiplier == 0)
            {
                Error.Append("could not parse byte unit\n");
                return 0;
            }

            // the conversion of a double to size_t as x86-64 does it
            double bytes = multiplier * number;
            const double Half = 9223372036854775808.0;
            static long Truncate(double v) => v >= -Half && v < Half ? (long)v : long.MinValue;
            return bytes >= Half ? unchecked((ulong)Truncate(bytes - Half)) ^ 0x8000000000000000UL : unchecked((ulong)Truncate(bytes));
        }

        private void ParseOptions(IReadOnlyList<string> args)
        {
            int index = -1;
            while (++index < args.Count)
            {
                string arg = args[index];
                if (arg == "--")
                    return;
                if (arg.Length < 2 || arg[0] != '-')
                    continue;
                for (int at = 1; at < arg.Length; at++)
                {
                    char option = arg[at];
                    int position = option == ':' ? -1 : OptionString.IndexOf(option);
                    if (position < 0)
                    {
                        Error.Append(ProgramName + ": invalid option -- '" + option + "'\n");
                        throw BadOption(option);
                    }

                    string? value = null;
                    if (position + 1 < OptionString.Length && OptionString[position + 1] == ':')
                    {
                        if (at + 1 < arg.Length)
                            value = arg[(at + 1)..];
                        else if (index + 1 < args.Count)
                            value = args[++index];
                        else
                        {
                            Error.Append(ProgramName + ": option requires an argument -- '" + option + "'\n");
                            throw BadOption(option);
                        }

                        Apply(option, value);
                        break;
                    }

                    Apply(option, "");
                }
            }
        }

        private ExitException BadOption(char option)
        {
            if ("aAcefgiklmMoqstX".Contains(option))
                Error.Append("Option -" + option + " requires an argument.\n");
            else if (option is >= ' ' and <= '~')
                Error.Append("Unknown option `-" + option + "'.\n");
            else
                Error.Append("Unknown option character `\\x" + unchecked((uint)(sbyte)option).ToString("x", CultureInfo.InvariantCulture) + "'.\n");
            return Help();
        }

        private void Apply(char option, string value)
        {
            void Checked(bool bad, string message)
            {
                if (!bad)
                    return;
                Error.Append(message);
                throw Help();
            }

            switch (option)
            {
                case 'a': _o.FunctionName = value; break;
                case 'A': _o.Aliases = value; break;
                case 'b':
                    _o.BatchSize = ReadLong(value);
                    if (_o.BatchSize < 0)
                    {
                        Error.Append("batch size must be >= 0\n");
                        throw Help();
                    }

                    break;
                case 'c': _o.Cutoff = Atoi(value); Checked(_o.Cutoff <= 0, "cutoff must be > 0\n"); break;
                case 'C': _o.CaseSensitive = true; break;
                case 'd': _o.UseDna = true; break;
                case 'e': _o.GapExtend = Atoi(value); Checked(_o.GapExtend < 0, "gap extend must be >= 0\n"); break;
                case 'E': _o.Edges = true; break;
                case 'f': _o.FileName = value; break;
                case 'g': _o.OutputName = value; _o.OutputFromUser = true; break;
                case 'G': _o.Graph = true; break;
                case 'i': _o.Os = Atoi(value); Checked(_o.Os is < 0 or > 100, ""); break;
                case 'k': _o.BandSize = Atoi(value); Checked(_o.BandSize <= 0, "band size must be > 0\n"); break;
                case 'l': _o.Aol = Atoi(value); Checked(_o.Aol is < 0 or > 100, ""); break;
                case 'm': _o.MatrixName = value; break;
                case 'M': _o.Match = Atoi(value); Checked(_o.Match < 0, ""); break;
                case 'o': _o.GapOpen = Atoi(value); Checked(_o.GapOpen < 0, "gap open must be >= 0\n"); break;
                case 'O': _o.OutputFormat = value; break;
                case 'p': _o.PairsOnly = true; break;
                case 'q': _o.QueryName = value; break;
                case 'r': _o.MemoryBudget = ParseBytes(value); break;
                case 's': _o.Sim = Atoi(value); Checked(_o.Sim is < 0 or > 100, ""); break;
                case 't': _o.Threads = Atoi(value); break;
                case 'v': _o.Verbose = true; break;
                case 'V': _o.VerboseMemory = true; break;
                case 'x': _o.UseFilter = false; break;
                case 'X': _o.Mismatch = Atoi(value); Checked(_o.Mismatch < 0, ""); break;
                default: throw Help(); // -h
            }
        }

        // ------------------------------------------------------------------------------------------- the program

        internal int Main(IReadOnlyList<string> args)
        {
            ulong physical = PhysicalMemory;
            _o = new Options { MemoryBudget = physical == 0 ? (ulong)(2.0 / GB) : physical / 2 };
            ParseOptions(args);
            SelectFunction();

            string? fname = _o.FileName, qname = _o.QueryName;
            if (_stdin is not null)
            {
                if (fname is null)
                {
                    fname = "stdin";
                }
                else if (qname is null)
                {
                    qname = "stdin";
                    _hasQuery = true;
                }
                else
                {
                    throw Fail("input file, query file, and stdin detected; max inputs is 2\n");
                }
            }
            else if (fname is null)
            {
                Error.Append("missing input file\n");
                throw Help();
            }
            else if (qname is not null)
            {
                _hasQuery = true;
            }

            string name = _o.FunctionName;
            bool isTrace = name.Contains("trace", StringComparison.Ordinal);
            bool isStats = name.Contains("stats", StringComparison.Ordinal);
            bool isTable = name.Contains("table", StringComparison.Ordinal);
            if (_o.Edges && _o.Graph)
                throw Fail("Can only request one of edge or graph output.\n");
            if ((_o.Edges || _o.Graph) && !isStats)
                throw Fail("Edge or graph output requested, but alignment function does not return statistics.\n");
            if (_o.Graph && _hasQuery)
                throw Fail("Cannot specify a query file and output as a graph.\n");

            string? format = null;
            if (_o.OutputFormat is { } requested)
            {
                format = requested.Contains("SAMH", StringComparison.Ordinal) ? "SAMH"
                    : requested.Contains("SAM", StringComparison.Ordinal) ? "SAM"
                    : requested.Contains("EMBOSS", StringComparison.Ordinal) ? "EMBOSS"
                    : requested.Contains("SSW", StringComparison.Ordinal) ? "SSW"
                    : throw Fail("Unknown output format '" + requested + "'.\n");
                if (!isTrace)
                    throw Fail("The selected output format '" + requested + "' requires an alignment function that returns a traceback.\n");
            }
            else if (isTrace)
            {
                throw Fail("Please select trace output format.\n");
            }

            string matrixName = SelectMatrix();
            if (_matrix.IsPssm)
            {
                _o.UseFilter = false;
                if (_hasQuery)
                    throw Fail("A query file is not permitted with a pssm matrix.\n");
            }

            string outputName = isTrace && !_o.OutputFromUser ? "stdout" : _o.OutputName;
            if (_o.Verbose)
                PrintParameters(matrixName, fname, qname, outputName);
            if (_o.VerboseMemory)
                Say("memory budget", Memory(_o.MemoryBudget));

            string? truncated = null;
            if (_o.OutputFromUser || !isTrace)
            {
                if (outputName.Length == 0 || outputName.EndsWith('/'))
                {
                    throw Fail(ProgramName + ": Cannot open output file `" + outputName + "': fopen: " + (outputName.Length == 0 ? "No such file or directory" : "Is a directory") + "\n");
                }

                _fop = new StringBuilder();
                Files[outputName] = _fop;
                truncated = outputName; // fopen "w" empties the file before the sequences are read
            }
            else
            {
                _fop = Out;
            }

            var pairs = ReadAndPair(fname, qname, truncated, out ulong used);
            if (!isTrace && _o.PairsOnly)
            {
                if (pairs.Count == 0)
                    throw Fail("pairs and vpairs were empty\n");
                foreach (var (i, j) in pairs)
                    _fop.Append(CultureInfo.InvariantCulture, $"{i},{j}\n");
                Flush();
                return 0;
            }

            int threads = _o.Threads;
            if (threads == -1)
                threads = host.Processors > 0 ? host.Processors : Environment.ProcessorCount;
            else if (threads < 1)
                throw Fail("invalid number of threads chosen (" + Number(threads) + ")\n");
            if (_o.Verbose)
                Say("omp num threads", Number(threads));

            long start = Stopwatch.GetTimestamp();
            if (pairs.Count == 0)
            {
                throw Fail(_o.UseFilter
                    ? "no alignment work, either the filter removed all alignments or the input file(s) were empty\n"
                    : "no alignment work, perhaps the input file(s) were empty\n");
            }

            used += (ulong)pairs.Count * 16;
            if (_o.Verbose)
                Say("openmp prep time", Seconds(start) + " seconds");
            if (_o.VerboseMemory)
                Say("openmp prep memory", Memory(used));

            if (_function.Profile)
            {
                start = Stopwatch.GetTimestamp();
                var indices = pairs.Select(p => p.First).Distinct().ToList();
                used += 8UL * (ulong)(_begin.Count - 1);
                if (_o.Verbose)
                    Say("profile init", Seconds(start) + " seconds");
                start = Stopwatch.GetTimestamp();
                int bits = name.Contains("sat", StringComparison.Ordinal) ? 56 : _function.Width;
                foreach (int i in indices)
                    used = unchecked(used + (ulong)_matrix.Size * (ulong)(_end[i] - _begin[i]) * (ulong)bits);
                if (_o.Verbose)
                    Say("profile creation", Seconds(start) + " seconds");
                if (_o.VerboseMemory)
                    Say("profile creation memory", Memory(used));
            }

            if (used > _o.MemoryBudget)
            {
                Error.Append("memory budget exceeded prior to alignment phase\n");
                return 0;
            }

            if (isTrace && _begin.Count - 1 != _sequences.Count + (_hasQuery ? _queries.Count : 0))
                throw Fail(ProgramName + ": a sequence contains '$', the separator of the packed buffer: the traceback formats would read outside the list of sequences\n");
            if (_matrix.IsPssm && _matrix.Length == 0)
                throw Fail(ProgramName + ": a position-specific matrix without rows: parasail's kernels then read outside it\n");
            if (_function.Vectorization == ParasailVectorization.Blocked && (_matrix.IsPssm || _matrix.Size > 24))
                throw Fail(ProgramName + ": sw_blocked reads outside a position-specific matrix and a matrix of more than 24 columns\n");

            start = Stopwatch.GetTimestamp();
            var batches = Batches(pairs, _o.MemoryBudget - used, isTrace, isStats, isTable, out ulong estimate);
            used += estimate;
            var graph = _o.Graph ? Enumerable.Range(0, _begin.Count - 1).Select(_ => new List<(int To, float Value)>()).ToList() : null;
            ulong edges = 0;
            ulong work = 0;
            for (int batch = 0; batch < batches.Count - 1; batch++)
            {
                int first = batches[batch], last = batches[batch + 1];
                var results = new Call[last - first];
                for (int k = first; k < last; k++)
                {
                    cancellationToken.ThrowIfCancellationRequested();
                    var (i, j) = pairs[k];
                    long query = _function.Profile && _matrix.IsPssm ? _matrix.Length : _end[i] - _begin[i];
                    work = unchecked(work + (ulong)(query * (_end[j] - _begin[j])));
                    results[k - first] = Align(i, j);
                }

                if (graph is not null)
                {
                    for (int k = first; k < last; k++)
                        AddEdge(graph, ref edges, pairs[k], results[k - first]);
                }
                else
                {
                    Output(pairs, first, results, format, isStats, isTable);
                }

                foreach (var r in results)
                {
                    if (r.Result is null)
                        Error.Append("parasail_result_free: attempted free of NULL result pointer\n");
                }
            }

            if (graph is not null)
                WriteGraph(graph, edges);
            if (_o.Verbose)
            {
                double seconds = Stopwatch.GetElapsedTime(start).TotalSeconds;
                Say("work", work.ToString(CultureInfo.InvariantCulture) + " cells");
                Say("alignment time", CFormat.Fixed(seconds, 4) + " seconds");
                Say("gcups", Quotient(work, seconds, 1_000_000_000, 4) + " ");
            }

            if (_o.VerboseMemory)
                Say("post-result memory", Memory(used));
            if (_function.Profile && _o.Verbose)
                Say("profile cleanup", CFormat.Fixed(0, 4) + " seconds");
            return 0;
        }

        // printf of a quotient of doubles: 0/0 is the x86 default NaN ("-nan"), x/0 is infinite
        private static string Quotient(double numerator, double denominator, double divisor, int decimals)
        {
            double value = numerator / denominator / divisor;
            if (double.IsNaN(value))
                return "-nan";
            return CFormat.Fixed(value, decimals);
        }

        private void SelectFunction()
        {
            string name = _o.FunctionName;
            bool profile = name.Contains("profile", StringComparison.Ordinal);
            if (ParasailFunction.TryParse(name, out var function)
                && function!.Profile == profile
                && !function.TakesEndGaps
                && function.Vectorization != ParasailVectorization.Banded
                && function.InstructionSet is not (ParasailInstructionSet.AltiVec or ParasailInstructionSet.Neon))
            {
                _function = function;
                return;
            }

            if (profile)
                throw Fail("Specified profile function not found.\n");
            // nw_banded is not in the table of functions: the program marks it and then reads through the null pointer
            if (name.Contains("nw_banded", StringComparison.Ordinal))
                throw new CrashException();
            throw Fail("Specified function not found.\n");
        }

        private string SelectMatrix()
        {
            string? name = _o.MatrixName;
            if (name is null && _o.UseDna)
            {
                _matrix = ParasailMatrix.CreateWithWildcard("ACGT", _o.Match, -_o.Mismatch, _o.CaseSensitive);
                return "ACGT";
            }

            name ??= "blosum62";
            if (ParasailMatrix.TryGetBuiltin(name, out var builtin))
            {
                _matrix = builtin!;
                return name;
            }

            ExitException NotRead() => Fail("parasail_matrix_from_file(" + name + ") failed.\n");
            if (!input.TryGetValue(Utf8(name), out var content))
            {
                Error.Append("open: No such file or directory\nparasail_open: cannot open input file `" + name + "'\nparasail_matrix_from_file: parasail_open(" + name + ") failed\n");
                throw NotRead();
            }

            if (content.Length == 0)
            {
                Error.Append("mmap: Invalid argument\nparasail_open: cannont mmap input file `" + name + "'\nparasail_matrix_from_file: parasail_open(" + name + ") failed\n");
                throw NotRead();
            }

            try
            {
                _matrix = ParasailMatrix.Parse(Latin1(content), name, _o.CaseSensitive);
            }
            catch (FormatException e)
            {
                // without a line of letters parasail goes on with a null alphabet
                if (!HasLetters(content))
                    throw new CrashException();
                Error.Append(e.Message).Append('\n');
                throw NotRead();
            }

            return name;
        }

        private static bool HasLetters(byte[] content)
        {
            bool comment = false;
            foreach (byte b in content)
            {
                if (b is (byte)'\n' or (byte)'\r')
                    comment = false;
                else if (b == (byte)'#')
                    comment = true;
                else if (!comment && (char.IsAsciiLetterOrDigit((char)b) || b is (byte)'*' or (byte)'-'))
                    return true;
            }

            return false;
        }

        private void PrintParameters(string matrixName, string fname, string? qname, string outputName)
        {
            Say("parasail version", "2.6.2");
            Say("funcname", _o.FunctionName);
            Say("cutoff", Number(_o.Cutoff));
            Say("case sensitive", _o.CaseSensitive ? "yes" : "no");
            Say("alphabet aliases", _o.Aliases ?? "<no aliases>");
            Say("use filter", _o.UseFilter ? "yes" : "no");
            Say("gap_extend", Number(_o.GapExtend));
            Say("gap_open", Number(_o.GapOpen));
            Say("matrix", matrixName);
            Say("AOL", Number(_o.Aol));
            Say("SIM", Number(_o.Sim));
            Say("OS", Number(_o.Os));
            Say("file", fname);
            Say("query", qname ?? "<no query>");
            Say("output", outputName);
            Say("batch_size", Number(_o.BatchSize));
            Say("memory_budget", Memory(_o.MemoryBudget));
            if (_o.UseDna)
            {
                Say("match", Number(_o.Match));
                Say("mismatch", Number(_o.Mismatch));
            }
        }

        // ------------------------------------------------------------------------------------------- input

        // parasail_sequences_from_file: kseq over zlib, which passes a file that is not gzip through
        private List<Sequence> ReadSequences(string name, string? truncated)
        {
            byte[] bytes;
            if (name.StartsWith("stdin", StringComparison.Ordinal))
            {
                bytes = _stdin ?? [];
                _stdin = _stdin is null ? null : [];
            }
            else if (name == truncated)
            {
                bytes = [];
            }
            else if (!input.TryGetValue(Utf8(name), out var content))
            {
                Error.Append("gzopen: No such file or directory\nparasail_sequences_from_file: failed\n");
                throw Fail("parasail_sequences_from_file(" + name + ") failed.\n");
            }
            else
            {
                bytes = content;
            }

            var ks = new Minimap2Program.KSeq(Latin1(Inflate(bytes)));
            var records = new List<Sequence>();
            while (ks.Read() >= 0)
            {
                cancellationToken.ThrowIfCancellationRequested();
                records.Add(new Sequence(ks.Name.Length > 0 ? ks.Name : null, ks.Seq.Length > 0 ? ks.Seq : null, ks.Qual.Length > 0 ? ks.Qual : null));
            }

            return records;
        }

        private static byte[] Inflate(byte[] bytes)
        {
            if (bytes.Length < 2 || bytes[0] != 0x1F || bytes[1] != 0x8B)
                return bytes;
            using var result = new MemoryStream();
            try
            {
                using var gzip = new GZipStream(new MemoryStream(bytes), CompressionMode.Decompress);
                gzip.CopyTo(result);
            }
            catch (InvalidDataException)
            {
                // a damaged stream ends the reading where the damage is
            }

            return result.ToArray();
        }

        private static string Pack(List<Sequence> records)
        {
            var packed = new StringBuilder();
            foreach (var r in records)
                packed.Append(r.Residues).Append('$');
            return packed.ToString();
        }

        private List<(int First, int Second)> ReadAndPair(string fname, string? qname, string? truncated, out ulong used)
        {
            long start = Stopwatch.GetTimestamp();
            used = 0;
            _sequences = ReadSequences(fname, truncated);
            string database = Pack(_sequences);
            bool isTrace = _o.FunctionName.Contains("trace", StringComparison.Ordinal);
            static ulong Held(List<Sequence> records) => records.Aggregate(0UL, (sum, r) => unchecked(sum + 64 + (ulong)(r.Residues?.Length ?? 0)));
            if (isTrace)
                used += Held(_sequences);
            used += (ulong)database.Length;
            _packed = database;
            if (_hasQuery)
            {
                _queries = ReadSequences(qname!, truncated);
                string queries = Pack(_queries);
                if (isTrace)
                    used += Held(_queries);
                used += (ulong)queries.Length;
                _packed = database + queries;
            }

            int t = database.Length;
            if (_o.Verbose)
                Say("read and pack time", Seconds(start) + " seconds");
            if (_o.VerboseMemory)
                Say("read and pack memory", Memory(used));
            if (_o.UseFilter)
                used += (ulong)_packed.Length * 4;

            // the last printable character is the sentinel; an empty buffer makes the program find the '!' of the allocator's chunk size, 8 bytes before it
            char sentinel = '$';
            int n = _packed.Length;
            if (n == 0)
            {
                sentinel = '!';
                n = -7;
            }

            if (_o.Verbose)
            {
                Say("sentinal", sentinel.ToString());
                Say("end of packed buffer", Number(n));
            }

            int sid = _packed.Count(c => c == sentinel);
            if (sid == 0)
                throw Fail("no sentinal(" + sentinel + ") found in input\n");
            if (_o.Verbose)
                Say("number of sequences", Number(sid));

            _begin = new List<int>(sid + 1) { 0 };
            _end = new List<int>(sid + 1);
            used += 16UL * (ulong)(sid + 1);
            if (_o.UseFilter)
                used += 4UL * (ulong)(sid + 1);
            var owner = _o.UseFilter ? new int[n] : null;
            bool lower = false, upper = false;
            for (int i = 0; i < n; i++)
            {
                if (owner is not null)
                    owner[i] = _end.Count;
                char c = _packed[i];
                if (c == sentinel)
                {
                    if (_crossover == -1 && i >= t)
                        _crossover = _end.Count;
                    _end.Add(i);
                    _begin.Add(i + 1);
                }

                lower |= char.IsAsciiLetterLower(c);
                upper |= char.IsAsciiLetterUpper(c);
            }

            if (owner is not null && lower && upper && !_o.CaseSensitive)
                _packed = SequenceCase.ToUpperAscii(_packed);
            if (!_hasQuery)
                _crossover = -1;
            else if (_o.Verbose)
            {
                Say("number of queries", Number(sid - _crossover));
                Say("number of db seqs", Number(_crossover));
            }

            if (owner is not null)
            {
                var pairs = Filter(sid, owner);
                used -= (ulong)n * 4;
                if (_o.Verbose)
                    Say("unique pairs", Number(pairs.Count));
                return pairs;
            }

            start = Stopwatch.GetTimestamp();
            var all = new List<(int, int)>();
            if (_matrix.IsPssm)
            {
                for (int i = 0; i < sid; i++)
                    all.Add((i, i));
            }
            else if (!_hasQuery)
            {
                for (int i = 0; i < sid; i++)
                {
                    cancellationToken.ThrowIfCancellationRequested();
                    for (int j = i + 1; j < sid; j++)
                        all.Add((i, j));
                }
            }
            else
            {
                for (int i = _crossover; i < sid; i++)
                {
                    cancellationToken.ThrowIfCancellationRequested();
                    for (int j = 0; j < _crossover; j++)
                        all.Add((i, j));
                }
            }

            if (_o.Verbose)
            {
                Say("enumerate time", Seconds(start) + " seconds");
                Say("unique pairs", Number(all.Count));
            }

            return all;
        }

        // The enhanced suffix array filter: the pairs of sequences (of the database and the queries) that share an exact match of at least `cutoff` characters. The program walks the lcp-interval tree; a pair of suffixes
        // of different sequences whose common prefix reaches the cutoff is generated once, at its interval, if it is left-maximal (different preceding characters, or the sentinel).
        private List<(int First, int Second)> Filter(int sid, int[] owner)
        {
            string text = _packed;
            int n = text.Length;
            long start = Stopwatch.GetTimestamp();
            var bytes = new byte[n];
            for (int i = 0; i < n; i++)
                bytes[i] = (byte)text[i];
            int[] rows = BwaMemIndex.BuildSuffixArray(bytes);
            var sa = rows.AsSpan(1).ToArray();
            if (_o.Verbose)
            {
                Say("induced SA time", Seconds(start) + " seconds");
                Say("naive BWT time", CFormat.Fixed(0, 4) + " seconds");
            }

            // lcp, clamped at the sentinel of the sequence (Kasai)
            start = Stopwatch.GetTimestamp();
            var rank = new int[n];
            for (int i = 0; i < n; i++)
                rank[sa[i]] = i;
            var lcp = new int[n];
            for (int i = 0, h = 0; i < n; i++)
            {
                if (rank[i] == 0)
                {
                    h = 0;
                    continue;
                }

                int other = sa[rank[i] - 1];
                while (i + h < n && other + h < n && text[i + h] == text[other + h])
                    h++;
                lcp[rank[i]] = Math.Min(h, _end[owner[i]] - i);
                if (h > 0)
                    h--;
            }

            if (_o.Verbose)
                Say("clamp LCP time", CFormat.Fixed(Stopwatch.GetElapsedTime(start).TotalSeconds, 4) + " seconds");
            if (text[sa[0]] != '$' && text[sa[n - 1]] != '$')
                throw Fail("sentinels not found at beginning or end of SA\n");

            start = Stopwatch.GetTimestamp();
            var pairs = new HashSet<(int, int)>();
            ulong generated = 0;
            bool Database(int s) => _end[s] < _begin[_crossover < 0 ? _begin.Count - 1 : _crossover];
            for (int left = 0; left < n;)
            {
                int right = left;
                while (right + 1 < n && lcp[right + 1] >= _o.Cutoff)
                    right++;
                for (int a = left; a < right; a++)
                {
                    cancellationToken.ThrowIfCancellationRequested();
                    int x = owner[sa[a]];
                    char before = sa[a] > 0 ? text[sa[a] - 1] : '$';
                    for (int b = a + 1; b <= right; b++)
                    {
                        int y = owner[sa[b]];
                        char other = sa[b] > 0 ? text[sa[b] - 1] : '$';
                        if (x == y || (before == other && before != '$'))
                            continue;
                        if (!_hasQuery)
                        {
                            generated++;
                            pairs.Add((Math.Min(x, y), Math.Max(x, y)));
                        }
                        else if (Database(x) != Database(y))
                        {
                            generated++;
                            pairs.Add((Math.Max(x, y), Math.Min(x, y)));
                        }
                    }
                }

                left = right + 1;
            }

            if (_o.Verbose)
            {
                Say("ESA time", Seconds(start) + " seconds");
                ulong possible = _hasQuery ? unchecked((ulong)((long)(sid - _crossover) * _crossover)) : (ulong)sid * (ulong)(sid - 1) / 2;
                Say("possible pairs", possible.ToString(CultureInfo.InvariantCulture));
                Say("generated pairs", generated.ToString(CultureInfo.InvariantCulture));
            }

            var sorted = pairs.ToList();
            sorted.Sort();
            return sorted;
        }

        // ------------------------------------------------------------------------------------------- alignment

        private string Slice(int begin, int length)
        {
            if (begin + length <= _packed.Length)
                return _packed.Substring(begin, length);
            return _packed[begin..].PadRight(length, '\0'); // past the buffer the program reads what the allocator left there
        }

        // calc_batches
        private List<int> Batches(List<(int First, int Second)> pairs, ulong budget, bool isTrace, bool isStats, bool isTable, out ulong estimate)
        {
            var batches = new List<int> { 0 };
            estimate = 0;
            bool report = _o.Verbose && _o.VerboseMemory;
            if (report)
                Say("memory remaining", Memory(budget));
            void Report(int from, int to, ulong size) => Say("batch", string.Create(CultureInfo.InvariantCulture, $"{from}-{to}\t{Memory(size)}"));

            if (_o.BatchSize != 0)
            {
                for (long at = _o.BatchSize; at < pairs.Count; at += _o.BatchSize)
                    batches.Add((int)at);
                batches.Add(pairs.Count);
                for (int b = 0; report && b < batches.Count - 1; b++)
                    Report(batches[b], batches[b + 1], 0);
                return batches;
            }

            bool isRowCol = _function.RowCol;
            if (isTable || isRowCol || isTrace)
            {
                ulong multiplier = !isTrace && isStats ? 4UL : 1;
                ulong Size((int First, int Second) p)
                {
                    ulong i = (ulong)(_end[p.First] - _begin[p.First]), j = (ulong)(_end[p.Second] - _begin[p.Second]);
                    if (isTable)
                        return 4 * multiplier * i * j;
                    return isRowCol ? 4 * multiplier * (i + j) : i * j;
                }

                ulong current = Size(pairs[0]);
                estimate = current;
                for (int index = 1; index < pairs.Count; index++)
                {
                    ulong local = Size(pairs[index]);
                    if (current + local > budget)
                    {
                        batches.Add(index);
                        estimate = Math.Max(estimate, current);
                        if (report)
                            Report(batches[^2], batches[^1], current);
                        current = local;
                    }
                    else
                    {
                        current += local;
                    }
                }

                estimate = Math.Max(estimate, current);
                batches.Add(pairs.Count);
                if (report)
                    Report(batches[^2], batches[^1], current);
                return batches;
            }

            ulong resultSize = isStats ? 48UL : 24;
            ulong perBatch = budget / resultSize;
            if (perBatch == 0) // an integer division by zero; the handler falls through from SIGFPE to SIGILL
                throw new CrashException("Caught SIGFPE: (integer divide by zero)\nCaught SIGILL: (illegal opcode)\n");
            for (ulong b = 0; b < (ulong)pairs.Count / perBatch; b++)
                batches.Add((int)((b + 1) * perBatch));
            batches.Add(pairs.Count);
            estimate = resultSize * Math.Min(perBatch, (ulong)pairs.Count);
            for (int b = 0; report && b < batches.Count - 1; b++)
                Report(batches[b], batches[b + 1], estimate);
            return batches;
        }

        private Call Align(int i, int j)
        {
            int reference = _end[j] - _begin[j];
            int query = _end[i] - _begin[i];
            if (_matrix.IsPssm)
                query = _matrix.Length;
            var f = _function;
            var set = f.InstructionSet ?? host.InstructionSet;
            bool vector = f.Width != 0 || f.Saturating;
            bool profileStats = f.Profile && f.Statistics && !f.Table && !f.RowCol && f.Mode == ParasailMode.Local && f.Vectorization == ParasailVectorization.Striped;
            if (reference == 0 || query == 0)
            {
                if (f.Vectorization == ParasailVectorization.Blocked)
                {
                    if (!f.Table && !f.RowCol)
                        return new Call(new ParasailResult(0, 0, 0, null, null, null, null, null));
                    Error.Append("parasail_result_new_" + (f.Table ? "table1" : "rowcol1") + ": inputs must be > 0\n");
                    throw new CrashException();
                }

                var called = new StringBuilder("parasail_");
                called.Append(f.Mode == ParasailMode.SemiGlobal ? "sg_flags" : f.Mode == ParasailMode.Local ? "sw" : "nw");
                called.Append(f.Statistics && !profileStats ? "_stats" : "").Append(f.Table ? "_table" : f.RowCol ? "_rowcol" : f.Trace ? "_trace" : "");
                called.Append(f.Vectorization switch { ParasailVectorization.Scan => "_scan", ParasailVectorization.Striped => "_striped", ParasailVectorization.Diagonal => "_diag", _ => "" });
                called.Append(f.Profile ? "_profile" : "");
                if (vector)
                {
                    called.Append(set switch { ParasailInstructionSet.Sse2 => "_sse2_128_", ParasailInstructionSet.Sse41 => "_sse41_128_", _ => "_avx2_256_" });
                    called.Append(f.Saturating ? 8 : f.Width);
                }

                string argument = f.Profile && query == 0 ? "profile->s1Len" : reference == 0 ? "s2Len" : vector && f.Vectorization is ParasailVectorization.Striped or ParasailVectorization.Scan ? "s1Len" : "_s1Len";
                Error.Append(called).Append(": ").Append(argument).Append(" must be > 0\n");
                if (profileStats)
                {
                    Error.Append("parasail_result_is_saturated: missing result\n");
                    throw new CrashException();
                }

                if (f.Saturating)
                    Error.Append("parasail_result_is_saturated: missing result\nparasail_result_is_saturated: missing result\n");
                return new Call(null);
            }

            bool needsQuery = !_matrix.IsPssm || f.Statistics || f.Trace;
            string s1 = needsQuery ? Slice(_begin[i], query) : "";
            string s2 = Slice(_begin[j], reference);
            var result = f.Run(s1, s2, _o.GapOpen, _o.GapExtend, _matrix, instructionSet: host.InstructionSet);
            return new Call(result, f.Trace && (f.Vectorization == ParasailVectorization.Striped || (f.Vectorization == ParasailVectorization.Scan && vector)));
        }

        // the integer width of the striped trace table of the pair (of a _sat function: the width at which it stopped)
        private int StripedWidth(int i, int j)
        {
            if (_function.Width != 0)
                return _function.Width;
            string s1 = Slice(_begin[i], _matrix.IsPssm ? _matrix.Length : _end[i] - _begin[i]);
            string s2 = Slice(_begin[j], _end[j] - _begin[j]);
            foreach (int width in (ReadOnlySpan<int>)[8, 16])
            {
                var sized = ParasailFunction.Parse(_function.Name[..^"sat".Length] + Number(width));
                if (!sized.Run(s1, s2, _o.GapOpen, _o.GapExtend, _matrix, instructionSet: host.InstructionSet).Saturated)
                    return width;
            }

            return 32;
        }

        // ------------------------------------------------------------------------------------------- output

        private bool ValidAliases => _o.Aliases is null || (_o.Aliases.Length % 2 == 0 && _o.Aliases.Length < 256);

        private static string CString(string? s)
        {
            if (s is null)
                return "(null)";
            int nul = s.IndexOf('\0');
            return nul < 0 ? s : s[..nul];
        }

        private bool Saturated(Call a)
        {
            if (a.Result is null)
                Error.Append("parasail_result_is_saturated: missing result\n");
            return a.Result is { Saturated: true };
        }

        private int Get(int? value, Call a, string what)
        {
            if (a.Result is null)
                Error.Append("parasail_result_get_" + what + ": missing result\n");
            return value ?? 0;
        }

        private int QueryNumber(int i) => _hasQuery ? i - _crossover : i;

        private void ReportSaturated(int i, int j) => Error.Append(CultureInfo.InvariantCulture, $"{(_hasQuery ? "query" : "seq")} {i} and {(_hasQuery ? "ref" : "seq")} {j} saturated\n");

        private void ReportSaturated(int i, int j, Sequence query, Sequence reference) =>
            Error.Append(CultureInfo.InvariantCulture, $"{(_hasQuery ? "query" : "seq")} {i} ({CString(query.Name)}) and {(_hasQuery ? "ref" : "seq")} {j} ({CString(reference.Name)}) saturated\n");

        private void Output(List<(int First, int Second)> pairs, int first, Call[] results, string? format, bool isStats, bool isTable)
        {
            ulong edges = 0;
            if (format == "SAMH" && _hasQuery && first == 0)
            {
                _fop!.Append("@HD\tVN:1.4\tSO:queryname\n");
                foreach (var s in _sequences)
                    _fop.Append(CultureInfo.InvariantCulture, $"@SQ\tSN:{CString(s.Name)}\tLN:{s.Residues?.Length ?? 0}\n");
            }

            for (int k = 0; k < results.Length; k++)
            {
                var (i, j) = pairs[first + k];
                Call a = results[k];
                if (isStats)
                {
                    if (_o.Edges)
                        edges += Edge(i, j, a);
                    else
                        Statistics(i, j, a);
                }
                else if (format is not null)
                {
                    Traceback(format, i, j, a);
                }
                else
                {
                    Basic(i, j, a);
                }
            }

            if (isStats && _o.Edges)
                EdgesCount(edges);
            if (isTable)
            {
                for (int k = 0; k < results.Length; k++)
                    Table(pairs[first + k], results[k]);
            }
        }

        private void Statistics(int i, int j, Call a)
        {
            int iLength = _end[i] - _begin[i], jLength = _end[j] - _begin[j];
            int q = QueryNumber(i);
            if (Saturated(a))
            {
                ReportSaturated(q, j);
                return;
            }

            // the arguments of the printf are evaluated from the last to the first
            var r = a.Result;
            int length = Get(r?.Length, a, "length"), similar = Get(r?.Similar, a, "similar"), matches = Get(r?.Matches, a, "matches");
            int endReference = Get(r?.EndReference, a, "end_ref"), endQuery = Get(r?.EndQuery, a, "end_query"), score = Get(r?.Score, a, "score");
            _fop!.Append(CultureInfo.InvariantCulture, $"{q},{j},{iLength},{jLength},{score},{endQuery},{endReference},{matches},{similar},{length}\n");
            Flush();
        }

        private void Basic(int i, int j, Call a)
        {
            int iLength = _end[i] - _begin[i], jLength = _end[j] - _begin[j];
            int q = QueryNumber(i);
            if (Saturated(a))
            {
                ReportSaturated(q, j);
                return;
            }

            var r = a.Result;
            int endReference = Get(r?.EndReference, a, "end_ref"), endQuery = Get(r?.EndQuery, a, "end_query"), score = Get(r?.Score, a, "score");
            _fop!.Append(CultureInfo.InvariantCulture, $"{q},{j},{iLength},{jLength},{score},{endQuery},{endReference}\n");
            Flush();
        }

        private int SelfScore(int begin, int length)
        {
            int score = 0;
            int rows = _matrix.IsPssm ? _matrix.Length : _matrix.Size;
            for (int k = begin; k < begin + length; k++)
            {
                int code = _matrix.Code(_packed[k]);
                // the program reads row 'code' of the matrix: a position-specific matrix with fewer rows than that has none
                if (code >= rows)
                    throw new CrashException(ProgramName + ": with a position-specific matrix the self score of -E / -G indexes the rows by the letter, here outside the table\n");
                score = unchecked(score + _matrix[code, code]);
            }

            return score;
        }

        // the edge condition of -E and -G; false also for a saturated result
        private bool Passes(int i, int j, Call a, int printedI, out int score, out int matches, out int length, out int longest, out int self)
        {
            score = matches = length = longest = self = 0;
            if (Saturated(a))
            {
                if (_o.Graph)
                    Error.Append(CultureInfo.InvariantCulture, $"seq {i} and seq {j} saturated\n");
                else
                    ReportSaturated(printedI, j);
                return false;
            }

            var r = a.Result;
            score = Get(r?.Score, a, "score");
            matches = Get(r?.Matches, a, "matches");
            length = Get(r?.Length, a, "length");
            int iLength = _end[i] - _begin[i], jLength = _end[j] - _begin[j];
            int iSelf = SelfScore(_begin[i], iLength), jSelf = SelfScore(_begin[j], jLength);
            (longest, self) = iLength > jLength ? (iLength, iSelf) : (jLength, jSelf);
            return unchecked(length * 100 >= _o.Aol * longest && matches * 100 >= _o.Sim * length && score * 100 >= _o.Os * self);
        }

        private ulong Edge(int i, int j, Call a)
        {
            int q = QueryNumber(i);
            if (!Passes(i, j, a, q, out int score, out int matches, out int length, out int longest, out int self))
                return 0;
            _fop!.Append(CultureInfo.InvariantCulture, $"{q},{j},{Quotient(length, longest, 1, 6)},{Quotient(matches, length, 1, 6)},{Quotient(score, self, 1, 6)}\n");
            return 1;
        }

        private void AddEdge(List<List<(int To, float Value)>> graph, ref ulong edges, (int First, int Second) pair, Call a)
        {
            var (i, j) = pair;
            if (!Passes(i, j, a, i, out _, out _, out int length, out int longest, out _))
                return;
            float value = (float)(1.0 * length / longest);
            edges++;
            graph[i].Add((j, value));
            graph[j].Add((i, value));
        }

        private void WriteGraph(List<List<(int To, float Value)>> graph, ulong edges)
        {
            _fop!.Append(CultureInfo.InvariantCulture, $"{graph.Count} {edges} 1\n");
            foreach (var node in graph)
            {
                for (int k = 0; k < node.Count; k++)
                    _fop.Append(k == 0 ? "" : "  ").Append(CultureInfo.InvariantCulture, $"{node[k].To + 1} {(float.IsNaN(node[k].Value) ? "-nan" : CFormat.Fixed(node[k].Value, 6))}");
                _fop.Append('\n');
            }

            EdgesCount(edges);
        }

        private void Traceback(string format, int i, int j, Call a)
        {
            bool pssm = _matrix.IsPssm;
            int q = QueryNumber(i);
            Sequence reference = _sequences[j];
            Sequence query = _hasQuery ? _queries[q] : _sequences[i];
            if (Saturated(a))
            {
                ReportSaturated(q, j, query, reference);
                return;
            }

            var r = a.Result;
            bool sam = format is "SAM" or "SAMH";
            if (format == "SSW")
                _fop!.Append("target_name: ").Append(CString(reference.Name)).Append('\n').Append("query_name: ").Append(CString(query.Name)).Append('\n');
            if (sam)
            {
                _fop!.Append(CString(query.Name)).Append('\t');
                if (r is null)
                    throw new CrashException();
                if (r.Score == 0)
                {
                    _fop.Append("4\t*\t0\t255\t*\t*\t0\t0\t*\t*\n");
                    return;
                }
            }

            if (r is null)
            {
                Error.Append("parasail_result_is_trace: missing result\n");
                if (format == "EMBOSS")
                {
                    Error.Append("parasail_traceback_generic_extra2: assert(parasail_result_is_trace(result)) failed\n");
                    return;
                }

                Error.Append("parasail_result_get_cigar_extra: assert(parasail_result_is_trace(result)) failed\nparasail_result_get_end_query: missing result\n");
                throw new CrashException();
            }

            ParasailTrace trace;
            if (format == "EMBOSS" && pssm)
            {
                query = query with { Name = _matrix.Name };
                trace = r.Trace!.WithSequences(_matrix.Query!, reference.Residues ?? "");
            }
            else
            {
                // with a position-specific matrix the SAM and SSW functions are given the record (the target itself) and its length, not the query of the matrix
                string residues = query.Residues ?? "";
                if (pssm && residues.Length != _matrix.Length)
                {
                    if (residues.Length <= r.EndQuery)
                        throw Outside();
                    int lanes = a.Striped ? ((_function.InstructionSet ?? host.InstructionSet) == ParasailInstructionSet.Avx2 ? 256 : 128) / StripedWidth(i, j) : 0;
                    trace = r.Trace!.Misread(residues, reference.Residues ?? "", residues.Length, lanes);
                }
                else
                {
                    trace = r.Trace!.WithSequences(residues, reference.Residues ?? "");
                }
            }

            if (!ValidAliases)
            {
                string suffix = a.Striped ? "striped_" + Number(StripedWidth(i, j)) : "8";
                Error.Append("parasail_" + (format == "EMBOSS" ? "traceback_" : "cigar_") + suffix + ": assert(aliases_size % 2 == 0 && aliases_size < 256) failed\n");
                if (format == "EMBOSS")
                    return;
                throw new CrashException();
            }

            try
            {
                Aligned(format, query, reference, r, trace);
            }
            catch (InvalidOperationException)
            {
                throw Outside();
            }
        }

        // parasail ends such a run with SIGSEGV or with whatever its heap holds; the port ends it like the crash, with a message of its own
        private static CrashException Outside() => new(ProgramName + ": with a position-specific matrix the SAM and SSW formats index the traceback by the target sequence, here outside the table\n");

        // the alignment of one pair in the format
        private void Aligned(string format, Sequence query, Sequence reference, ParasailResult r, ParasailTrace trace)
        {
            if (format == "EMBOSS")
            {
                // a record without a name has a null one: the traceback prints nothing for it (printf elsewhere prints "(null)")
                _fop!.Append(trace.Format(CString(query.Name ?? ""), CString(reference.Name ?? ""), r.Score, '|', ':', '.', 50, 14, true, 7, _o.CaseSensitive, _o.Aliases) ?? "");
                return;
            }

            var cigar = trace.GetCigar(_o.CaseSensitive, _o.Aliases) ?? throw new CrashException();
            if (format == "SSW")
            {
                _fop!.Append(CultureInfo.InvariantCulture,
                    $"optimal_alignment_score: {r.Score}\tstrand: +\ttarget_begin: {cigar.BeginReference + 1}\ttarget_end: {r.EndReference + 1}\tquery_begin: {cigar.BeginQuery + 1}\tquery_end: {r.EndQuery + 1}\n");
                _fop.Append(trace.Format("Query:", "Target:", r.Score, '|', '*', '*', 60, 10, false, 7, _o.CaseSensitive, _o.Aliases) ?? "");
                return;
            }

            bool local = _function.Mode == ParasailMode.Local;
            _fop!.Append(CultureInfo.InvariantCulture, $"0\t{CString(reference.Name)}\t{cigar.BeginReference + 1}\t255\t");
            if (local && cigar.BeginQuery > 0)
                _fop.Append(CultureInfo.InvariantCulture, $"{cigar.BeginQuery}S");
            int mismatches = 0;
            foreach (var (op, length) in cigar.Operations)
            {
                _fop.Append(CultureInfo.InvariantCulture, $"{length}{op}");
                if (op is 'X' or 'I' or 'D')
                    mismatches += length;
            }

            int clipped = (query.Residues?.Length ?? 0) - r.EndQuery - 1;
            if (local && clipped > 0)
                _fop.Append(CultureInfo.InvariantCulture, $"{clipped}S");
            _fop.Append("\t*\t0\t0\t").Append(CString(query.Residues)).Append('\t').Append(query.Quality is null ? "*" : CString(query.Quality));
            _fop.Append(CultureInfo.InvariantCulture, $"\tAS:i:{r.Score}\tNM:i:{mismatches}\t\n");
        }

        // print_array
        private void Table((int First, int Second) pair, Call a)
        {
            var (i, j) = pair;
            int iLength = _end[i] - _begin[i], jLength = _end[j] - _begin[j];
            var table = a.Result?.Tables?.Score;
            if (a.Result is null)
                Error.Append("parasail_result_get_score_table: missing result\n");
            var text = new StringBuilder(" ");
            for (int b = 0; b < jLength; b++)
                text.Append("   ").Append(_packed[_begin[j] + b]);
            text.Append('\n');
            for (int k = 0; k < iLength; k++)
            {
                cancellationToken.ThrowIfCancellationRequested();
                text.Append(_packed[_begin[i] + k]);
                for (int b = 0; b < jLength; b++)
                {
                    int value = table is not null && k < table.GetLength(0) ? table[k, b] : 0;
                    text.Append(Number(value).PadLeft(4));
                }

                text.Append('\n');
            }

            Files["parasail_" + Number(QueryNumber(i)) + "_" + Number(j) + ".txt"] = text;
        }
    }
}
