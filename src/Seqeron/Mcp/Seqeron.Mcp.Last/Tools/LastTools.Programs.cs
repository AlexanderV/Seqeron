// SPDX-License-Identifier: GPL-3.0-or-later
// This file is part of Seqeron.Mcp.Last, licensed under the terms stated in LICENSE (this directory).
using System.Collections;
using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Last;

namespace Seqeron.Mcp.Last.Tools;

/// <summary>The outcome of a run of <c>lastdb</c> or <c>lastal</c>: exit status, standard output, standard error and the files the run wrote.</summary>
public sealed record LastProgramRunResult(int ExitCode, string Stdout, string Stderr, Dictionary<string, string> Files);

// B09 WP104 (F395): the programs lastdb and lastal of LAST 1256 (LastPrograms.Run) as functions of their command line and the text of the files in a virtual working directory.
public partial class LastTools
{
    /// <summary>The path the oracle's programs were started with (the Docker package installed LAST 1256 into /opt/last): the programs write it in front of their messages.</summary>
    private const string LastBin = "/opt/last/bin/";

    [McpServerTool(Name = "lastdb", Title = "LAST 1256 lastdb — prepare DNA sequences for lastal (database files of the virtual working directory)", ReadOnly = true)]
    [Description("The program lastdb of LAST 1256 (Frith et al. 2010, Genome Research 20:1005; GPL, ported) as a function of its command line and the text of the files it names (LastPrograms.Run with the program path /opt/last/bin/lastdb, the path that the messages of the oracle carry): 'lastdb [options] db-name fasta-file(s)' reads the FASTA files, translates the letters with the DNA alphabet (acgt, the ambiguity letters kept) and writes the database as four files db-name.prj (the parameters: version, alphabet, numofsequences, numofletters, maxsequenceletters, letterfreqs, ...), db-name.tis (the letters), db-name.ssp (the sequence ends) and db-name.des (the names). The formats of these files are private to this port (the lastal tool reads them back; they are not the binary files of the C++ program); the files are returned in files and are to be passed to lastal in its files. " +
        "Implemented: DNA databases with the default YASS seed; the options -R (the case and tantan masking setting, two digits), -h, -V and -v. Every other option of the program (-p protein, -c, -m / -d / -S seeds and strands, -s / -w / -W volumes, -P, -u, -a, -i, -b, -B, -C, -Q, -x, -D, -q ...) stops with exit status 1 and the message \"option -X is not ported (protein and other alphabets, seeds, volumes, masking, strands)\". The program writes 'that's some funny-lookin DNA' to the standard error (status 0) when fewer than 90 of the first 100 letters of the first sequence are DNA letters; a missing input file is \"can't open file: NAME\" (status 1), a missing output name is the usage text (status 1), an unknown option is the getopt message and 'bad option' (status 1). " +
        "Program errors are returned as exit status 1 with the message on stderr, as the program ends; they are not tool errors. The file '-' (the standard input of the program) is looked up in files under the name '-': the port has no standard input for lastdb. Output and status equal the real program on the 827 lastdb calls of the 204 oracle runs of B09 F376 (last_calls_oracle; the calls name an output name and FASTA files, no option).")]
    public static LastProgramRunResult Lastdb(
        [Description("The command-line arguments of lastdb without the program name, one per element: the options, the output name of the database, then the FASTA file names (for example [\"-R01\", \"db\", \"ref.fa\"]); with the output name only, the file named - is read.")] string[] arguments,
        [Description("The virtual working directory: file name -> text. It holds the FASTA files the arguments name (and nothing else is read).")] Dictionary<string, string>? files = null,
        CancellationToken cancellationToken = default)
        => RunLast("lastdb", arguments, files, "", cancellationToken);

    [McpServerTool(Name = "lastal", Title = "LAST 1256 lastal — align query sequences to a lastdb database (MAF or TAB)", ReadOnly = true)]
    [Description("The program lastal of LAST 1256 (Frith et al. 2010, Genome Research 20:1005; Kielbasa et al. 2011, Genome Research 21:487; GPL, ported) as a function of its command line and the text of the files it names (LastPrograms.Run with the program path /opt/last/bin/lastal, the path that the messages of the oracle carry): 'lastal [options] db-name query-fasta-file(s)' aligns the query sequences to the database that the lastdb tool wrote (its db-name.prj / .tis / .ssp / .des files must be in files) and returns the text of the program on stdout: the header lines ('# LAST version 1256', the parameters a= b= A= B= e= d= x= y= z= D= R= u= s= S= M= T= m= l= n= k= w= t= j= Q=, the counts of the database, the scoring matrix with the scores of the ambiguity letters, the lambda / K parameters of the ungapped alignments) and the alignments in the MAF format (-f MAF, the default) or in the TAB format (-f TAB). " +
        "Implemented: DNA against DNA with the default YASS seed and adaptive seeds (-m >= 1, -l), gapless and gapped x-drop extension and the options -h -V -v -f -r -q -p (a score matrix file of files) -X -a -b -A -B -c -x -y -z (suffix %) -d -e -D -E -s -S -T 0 -n -N -k -i -P (>= 1) -R -w -g -j 1 to 3. The E-values of gapped alignments (the Sls / ALP library of LAST) are not ported: none is reported, and the score threshold must be set with -e (the oracle runs use -e 5000): without -e the program stops with exit status 1 and the message \"can't calculate E-values. To proceed without E-values, set a score threshold with option -e.\". " +
        "Not ported, stopping with exit status 1 and a message that says so: -j 0 and -j 4 or more (match counts, probabilistic alignments), -J, -T 1, -f BlastTab / BlastTab+, -C and -K, -W, -L and -m 0, -P 0, -u, -t, -F -G -M -Q (DNA-versus-protein and other input formats), codon and letter-frequency score matrices, databases of lastdb -c, and the suffixes other than % of -x and -z. Program errors ('bad option value: -e x', 'gap extension cost must be > 0', \"can't open file: NAME\", the getopt messages) are returned as exit status 1 with the message on stderr, as the program ends; they are not tool errors. A query file '-', or no query file, is read from stdin. Output and status equal the real program byte for byte on the 724 lastal calls of the 204 oracle runs of B09 F376 (last_calls_oracle); those calls use the options -m -e -f -s -p -a -b (the options of mafft --lastpair), the other implemented options follow the source of LAST 1256 and have no recorded run of the real program.")]
    public static LastProgramRunResult Lastal(
        [Description("The command-line arguments of lastal without the program name, one per element: the options, the database name, then the query FASTA file names (for example [\"-m\", \"10\", \"-e\", \"5000\", \"-p\", \"matrix\", \"db\", \"q.fa\"]).")] string[] arguments,
        [Description("The virtual working directory: file name -> text. It holds the database files written by lastdb (db-name.prj, .tis, .ssp, .des), the query FASTA files, and the score matrix file named by -p.")] Dictionary<string, string>? files = null,
        [Description("Text of standard input (read when the query file is '-' or none is given).")] string? stdin = null,
        CancellationToken cancellationToken = default)
        => RunLast("lastal", arguments, files, stdin ?? "", cancellationToken);

    private static LastProgramRunResult RunLast(string program, string[] arguments, Dictionary<string, string>? files, string stdin, CancellationToken cancellationToken)
    {
        ArgumentNullException.ThrowIfNull(arguments);
        if (arguments.Any(a => a is null))
            throw new ArgumentException("an argument of the command line is null.", nameof(arguments));
        using var cancelScope = SequenceAligner.BeginCancellationScope(cancellationToken);
        cancellationToken.ThrowIfCancellationRequested();
        var directory = new WriteTrackingDictionary(files);
        var result = new LastPrograms().Run(LastBin + program, arguments, directory, stdin);
        return new LastProgramRunResult(result.ExitCode, result.StandardOutput, result.StandardError, directory.Written());
    }

    /// <summary>The virtual working directory of a run: a copy of the files given, which records every file the program writes (a file written again with the same text counts as written).</summary>
    private sealed class WriteTrackingDictionary(IDictionary<string, string>? initial) : IDictionary<string, string>
    {
        private readonly Dictionary<string, string> _files = initial is null ? new(StringComparer.Ordinal) : new(initial, StringComparer.Ordinal);
        private readonly List<string> _written = [];

        public Dictionary<string, string> Written() => _written.Distinct(StringComparer.Ordinal).ToDictionary(k => k, k => _files[k], StringComparer.Ordinal);

        public string this[string key]
        {
            get => _files[key];
            set
            {
                _files[key] = value;
                _written.Add(key);
            }
        }

        public ICollection<string> Keys => _files.Keys;
        public ICollection<string> Values => _files.Values;
        public int Count => _files.Count;
        public bool IsReadOnly => false;
        public void Add(string key, string value) => this[key] = value;
        public void Add(KeyValuePair<string, string> item) => this[item.Key] = item.Value;
        public void Clear() => _files.Clear();
        public bool Contains(KeyValuePair<string, string> item) => ((ICollection<KeyValuePair<string, string>>)_files).Contains(item);
        public bool ContainsKey(string key) => _files.ContainsKey(key);
        public void CopyTo(KeyValuePair<string, string>[] array, int arrayIndex) => ((ICollection<KeyValuePair<string, string>>)_files).CopyTo(array, arrayIndex);
        public IEnumerator<KeyValuePair<string, string>> GetEnumerator() => _files.GetEnumerator();
        public bool Remove(string key) => _files.Remove(key);
        public bool Remove(KeyValuePair<string, string> item) => ((ICollection<KeyValuePair<string, string>>)_files).Remove(item);
        public bool TryGetValue(string key, out string value) => _files.TryGetValue(key, out value!);
        IEnumerator IEnumerable.GetEnumerator() => _files.GetEnumerator();
    }
}
