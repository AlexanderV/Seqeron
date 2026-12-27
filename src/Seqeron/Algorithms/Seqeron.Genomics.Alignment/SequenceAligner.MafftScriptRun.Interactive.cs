#pragma warning disable S3776, S1541, S138, S107, CA1870, S1854, IDE0059
using System.Text;

namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAligner
{
    #region MAFFT 7.505: the script mafft without arguments (the questions on the terminal) and --man

    internal sealed partial class MafftScriptRun
    {
        private const string Rule = "---------------------------------------------------------------------\n";

        /// <summary><c>mafft --man</c> (mafft.tmpl: <c>man "$prefix/mafft.1"; exit 0</c>): the manual page of the installation, whatever else is on the command line.</summary>
        private int Manual()
        {
            var man = _installation.Man ?? throw ProgramNotSupplied(nameof(MafftInstallation.Man));
            var shown = man(_installation.LibraryDirectory + "/mafft.1");
            _stdout.Append(MafftProgramIo.ToBytes(shown.Stdout));
            Err(MafftProgramIo.ToBytes(shown.Stderr));
            return 0;
        }

        /// <summary>
        /// <c>mafft</c> without arguments (the awk program at the end of mafft.tmpl): asks on <c>/dev/tty</c> for the input file, the output file, the output format, the strategy and additional arguments, shows the command, runs it when it is
        /// confirmed (an empty line or a word that starts with Y or y), shows the output file with <c>more</c> and waits for a line. The exit status is 0 whatever the command does.
        /// </summary>
        private int Interactive()
        {
            var terminal = _installation.Terminal;
            if (terminal == null)
            {
                Err("awk: cannot open \"/dev/tty\" for output (No such device or address)\n");
                return 0;
            }

            void Tty(string text) => terminal.Write(MafftProgramIo.FromBytes(text));

            // getline < "/dev/tty": null = no record (the end of the input); $0 then keeps the record read before
            string record = "";
            string? Line()
            {
                AlignmentCancellation.Token.ThrowIfCancellationRequested();
                var read = terminal.ReadLine();
                if (read == null)
                    return null;
                record = MafftProgramIo.ToBytes(read);
                return record;
            }

            string Ask(string question)
            {
                while (true)
                {
                    Tty(question);
                    var line = Line();
                    if (line != null && AwkFields(line).Length > 0)
                        return line;
                }
            }

            string infile, outfile, command;
            string addargs = ""; // the program keeps it when the questions start again
            while (true)
            {
                Tty("\n" + Rule + "\n" + "   MAFFT " + Version + "\n" + "\n" + "        MBE 30:772-780 (2013), NAR 30:3059-3066 (2002)\n" + "        https://mafft.cbrc.jp/alignment/software/\n" + Rule + "\n");
                while (true)
                {
                    infile = Ask("\nInput file? (FASTA format; Folder=" + MafftProgramIo.ToBytes(terminal.WorkingDirectory) + ")\n@ ");
                    if (!TryReadInput(infile, out string text))
                        Tty(infile + ": No such file.\n\n" + "Filename extension (eg., .txt) must be typed, if any.\n\n");
                    else if (text.Length == 0)
                        Tty(infile + ": Empty.\n");
                    else
                    {
                        Tty("OK. infile = " + infile + "\n\n");
                        break;
                    }
                }

                outfile = Ask("\nOutput file?\n@ ");
                Tty("OK. outfile = " + outfile + "\n\n");

                string outargs;
                while (true)
                {
                    Tty("\nOutput format?\n  1. Clustal format / Sorted\n  2. Clustal format / Input order\n  3. Fasta format   / Sorted\n  4. Fasta format   / Input order\n  5. Phylip format  / Sorted\n  6. Phylip format  / Input order\n@ ");
                    Line();
                    double number = MenuNumber(record);
                    outargs = number switch
                    {
                        1 => "--clustalout --reorder",
                        2 => "--clustalout --inputorder",
                        3 => "--reorder",
                        4 => "--inputorder",
                        5 => "--phylipout --reorder",
                        6 => "--phylipout --inputorder",
                        _ => "",
                    };
                    if (double.IsNaN(number))
                        outargs = "--clustalout --reorder"; // awk (mawk) finds NaN equal to every number: the first choice
                    if (outargs.Length > 0)
                        break;
                }

                Tty("OK. arguments = " + outargs + "\n\n");

                string arguments;
                while (true)
                {
                    Tty("\nStrategy?\n  1. --auto\n  2. FFT-NS-1 (fast)\n  3. FFT-NS-2 (default)\n  4. G-INS-i  (accurate)\n  5. L-INS-i  (accurate)\n  6. E-INS-i  (accurate)\n@ ");
                    Line();
                    double number = MenuNumber(record);
                    if (number < 1 || 6 < number)
                        continue;
                    arguments = double.IsNaN(number) ? "--auto" : number switch
                    {
                        1 => "--auto",
                        2 => "--retree 1",
                        3 => "--retree 2",
                        4 => "--globalpair --maxiterate 16",
                        5 => "--localpair  --maxiterate 16",
                        6 => "--genafpair  --maxiterate 16",
                        _ => record, // a number between the choices (2.5): the line itself becomes the arguments
                    };
                    break;
                }

                Tty("OK. arguments = " + arguments + " " + outargs + "\n\n");

                Tty("\nAdditional arguments? (--ep # --op # --kappa # etc)\n@ ");
                var more = Line();
                if (more != null && AwkFields(more).Length > 0)
                {
                    addargs = more;
                    Tty("OK. arguments = " + addargs + " " + arguments + " " + outargs + "\n\n");
                }

                arguments = addargs + " " + arguments + " " + outargs;
                _stdout.Append('\n');
                command = ("\"" + MafftProgram.ProgramPath + "\" " + arguments + " \"" + infile + "\" > \"" + outfile + "\"").Replace('\\', '/');
                Tty("command=\n" + command + "\n");

                string? answer;
                do
                {
                    Tty("Type Y or just enter to run this command.\n@ ");
                    answer = Line();
                }
                while (answer == null);

                if (AwkFields(answer).Length == 0 || answer[0] is 'Y' or 'y')
                {
                    infile = infile.Replace('\\', '/');
                    outfile = outfile.Replace('\\', '/');
                    addargs = arguments.Replace('\\', '/');
                    break;
                }

                Tty("\n\n");
            }

            string shown = RunInteractiveCommand(command, addargs, infile, outfile);
            ShowWithMore(shown);
            Tty("Press Enter to exit.");
            Line();
            return 0;
        }

        /// <summary><c>system( command )</c>: a line of plain words is run by this program (the output file is emptied first, as the redirection of the shell does), any other line by <see cref="MafftInstallation.Shell"/>.</summary>
        /// <returns>The name of the output file, to be shown.</returns>
        private string RunInteractiveCommand(string command, string arguments, string infile, string outfile)
        {
            const string Syntax = "|&;<>()$`*?[#~\n";
            var words = new List<string>();
            bool plain = arguments.AsSpan().IndexOfAny(Syntax) < 0 && infile.AsSpan().IndexOfAny("$`\"") < 0 && outfile.AsSpan().IndexOfAny("$`\"") < 0 && !outfile.StartsWith('-') && !outfile.StartsWith('+');
            if (plain)
            {
                try
                {
                    words.AddRange(MafftProgram.SplitCommandLine(arguments));
                }
                catch (ArgumentException)
                {
                    plain = false; // an unterminated quote: the message is the shell's
                }
            }

            var files = _files.ToDictionary(kv => kv.Key, kv => MafftProgramIo.FromBytes(kv.Value), StringComparer.Ordinal);
            MafftProgramResult result;
            if (plain)
            {
                if (files.ContainsKey(outfile))
                    files[outfile] = "";
                words.Add(infile);
                var child = new MafftScriptRun(words.Select(MafftProgramIo.FromBytes).ToList(), files.ToDictionary(kv => MafftProgramIo.FromBytes(kv.Key), kv => kv.Value, StringComparer.Ordinal), _stdin == null ? null : MafftProgramIo.FromBytes(_stdin), _installation);
                result = child.Execute();
            }
            else
            {
                var shell = _installation.Shell ?? throw ProgramNotSupplied(nameof(MafftInstallation.Shell));
                result = shell(MafftProgramIo.FromBytes(command), files);
            }

            foreach (var kv in result.Files)
                _outFiles[MafftProgramIo.ToBytes(kv.Key)] = MafftProgramIo.ToBytes(kv.Value);
            if (plain)
            {
                if (outfile != "/dev/null")
                    _outFiles[outfile] = MafftProgramIo.ToBytes(result.Stdout);
            }
            else
            {
                _stdout.Append(MafftProgramIo.ToBytes(result.Stdout));
            }

            Err(MafftProgramIo.ToBytes(result.Stderr));
            return outfile;
        }

        /// <summary><c>more "outfile"</c> (util-linux) when the standard output is not a terminal: a header with the name of the file and its text.</summary>
        private void ShowWithMore(string outfile)
        {
            const string Colons = "::::::::::::::\n";
            string? text = null;
            if (_outFiles.TryGetValue(outfile, out var written))
                text = written;
            else if (_files.TryGetValue(outfile, out var given))
                text = given;
            else if (outfile == "/dev/null")
                text = "";
            if (text == null)
                Err("more: cannot open " + outfile + ": No such file or directory\n");
            else
                _stdout.Append(Colons + outfile + "\n" + Colons + text);
        }

        private bool TryReadInput(string name, out string text)
        {
            if (name == "-")
            {
                text = _stdin ?? "";
                return true;
            }

            if (_files.TryGetValue(name, out var found))
            {
                text = found;
                return true;
            }

            text = "";
            return name == "/dev/null";
        }

        /// <summary>The fields of a record with the default separator of awk (blanks, tabs and newlines).</summary>
        private static string[] AwkFields(string line) => line.Split(new[] { ' ', '\t', '\n' }, StringSplitOptions.RemoveEmptyEntries);

        /// <summary><c>0 + $1</c>: the number at the start of the first field (<c>strtod</c>), 0 without one.</summary>
        private static double MenuNumber(string line)
        {
            var fields = AwkFields(line);
            return fields.Length == 0 ? 0.0 : MafftGlobals.CAtof(fields[0]);
        }
    }

    #endregion
}
