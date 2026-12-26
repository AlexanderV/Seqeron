#pragma warning disable S3776, S1541, S138, S107, S1854, IDE0059, S3358
using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAligner
{
    internal sealed partial class MafftScriptRun
    {
        /// <summary>What the <c>--dash</c> part of the script (<c>mafft.tmpl</c> 2413 - 2481) leaves for the programs: the file <c>hat3.seed</c> (the blocks of the structural alignments of the templates), the records of the new <c>infile</c> (the templates <c>&gt;DASH|ID||start||end||n</c> in front of the input sequences), the log of <c>replaceu</c> and the shifted table of <c>--merge</c>.</summary>
        private sealed record DashStageResult(bool Failed, string Hat3, List<MafftProgramIo.Record> Records, string? ReplaceuLog, string? MergeTable);

        /// <summary>
        /// The structure step of <c>--dash</c>: the sequences of the input without their gaps (<c>dashin</c>) go to <c>dash_client -url $dashserver -i dashin -sequences dashsequences -hat3 hat3.seed</c> (<see cref="MafftDashClient"/>, the requests are answered by
        /// <see cref="MafftInstallation.Dash"/>); a failing client ends the script ("Error in DASH"). The templates of <c>dashsequences</c> are renamed (<c>sed 's/&gt;DASH_/&gt;DASH|/'</c>), with <c>--excludehomologs</c> the sequences added by <c>mafft-homologs</c> are dropped, with <c>--merge</c>
        /// the table is shifted by the number of templates and the input (with its gaps) follows them. The programs then run on <c>dashsequences</c> as on a <c>--seedtable</c> run (<c>hat3.seed</c>).
        /// </summary>
        private DashStageResult DashStage(string infile, IDashService service)
        {
            var recs = MafftProgramIo.Records(infile);
            var originals = recs.Select(r => MafftEngine.PlainOrAnyResidues(r.Raw, _anysymbol)).ToList();
            var seqtype = _seqtype == "-D" ? MafftSequenceType.Nucleotide : _seqtype == "-P" ? MafftSequenceType.Amino : MafftSequenceType.Auto;
            bool nuc1 = MafftEngine.GuessNucleotide(originals, new MafftOptions { SequenceType = seqtype });
            if (_anysymbol)
                Prog(MafftEngine.ReplaceuLog(originals, nuc1));
            var plain = recs.Select(r => MafftEngine.PlainResidues(r.Raw)).ToList();
            if (MafftEngine.GuessNucleotide(plain, new MafftOptions()) && _seqtype != "-P")
            {
                Prog("\nError: This data seems to be nucleotide sequences.\nAdd the --amino flag if this is surely protein.\n\n");
                return new DashStageResult(true, "", [], null, null);
            }

            // awk '{if(/^>/)print; else {gsub( /-/,"" ); print;}}' infile > dashin
            var dashin = new StringBuilder();
            foreach (string line in AwkRecords(infile))
                dashin.Append(line.StartsWith('>') ? line : line.Replace("-", "", StringComparison.Ordinal)).Append('\n');

            Prog("Calling DASH (https://sysimm.org/dash/)\n");
            var client = MafftDashClient.Run(["-url", _dashserver, "-i", "dashin", "-sequences", "dashsequences", "-hat3", "hat3.seed"], new Dictionary<string, string> { ["dashin"] = dashin.ToString() }, service, AlignmentCancellation.Token);
            foreach (var (isError, text) in client.Events)
            {
                if (isError)
                    Err(text);
                else
                    Prog(text);
            }
            if (client.ExitCode != 0)
            {
                Prog("Error in DASH\nTo enable this feature, compile with DASH_CLIENT=dash_client. Go compiler is necessary.\n");
                return new DashStageResult(true, "", [], null, null);
            }
            string dashsequences = client.Files["dashsequences"];
            string hat3 = client.Files["hat3.seed"];
            string? mergeTable = null;

            if (_exclude_ho)
            {
                // awk 'BEGIN{out=1} !/^>_addedbymaffte_/{if(out) print; out=1} /^>_addedbymaffte_/{out=0}' dashsequences | sed 's/>DASH_/>DASH|/'
                var kept = new StringBuilder();
                bool output = true;
                foreach (string line in AwkRecords(dashsequences))
                {
                    if (!line.StartsWith(">_addedbymaffte_", StringComparison.Ordinal))
                    {
                        if (output)
                            kept.Append(SedDashName(line)).Append('\n');
                        output = true;
                    }
                    else
                    {
                        output = false;
                    }
                }
                dashsequences = kept.ToString();
            }

            if (_mergetable != "/dev/null")
            {
                int ndash = AwkRecords(dashsequences).Count(l => l.Contains(">DASH_", StringComparison.Ordinal)); // grep -c '>DASH_'
                string table = _files.TryGetValue(_mergetable, out var tableText) ? MafftScript.NormalizeScriptFile(tableText) : "";
                var shifted = new StringBuilder();
                foreach (string line in AwkRecords(table))
                {
                    foreach (string field in line.Split([' ', '\t'], StringSplitOptions.RemoveEmptyEntries))
                    {
                        double v = AwkNumber(field);
                        if (v == 0)
                            break;
                        shifted.Append(((long)Math.Truncate(ndash + v)).ToString(CultureInfo.InvariantCulture)).Append(' ');
                    }
                    shifted.Append('\n');
                }
                mergeTable = shifted.ToString();
                // awk "BEGIN{nout=0} {if(\$1~/^>/) nout++; if( nout <= $ndash ) print;}" dashsequences > infile2; cat infile >> infile2
                var withInput = new StringBuilder();
                int nout = 0;
                foreach (string line in AwkRecords(dashsequences))
                {
                    var f = line.Split([' ', '\t'], StringSplitOptions.RemoveEmptyEntries);
                    if (f.Length > 0 && f[0].StartsWith('>'))
                        nout++;
                    if (nout <= ndash)
                        withInput.Append(line).Append('\n');
                }
                withInput.Append(infile);
                dashsequences = withInput.ToString();
            }

            var renamed = new StringBuilder();
            foreach (string line in AwkRecords(dashsequences))
                renamed.Append(SedDashName(line)).Append('\n');
            dashsequences = renamed.ToString();
            int seedoffset = MafftProgramIo.CountRecordLines(dashsequences);
            Prog("Done.\n# of structures = \n" + seedoffset.ToString(CultureInfo.InvariantCulture) + "\n");
            var dashRecords = MafftProgramIo.Records(dashsequences);
            string? replaceuLog = null;
            if (_anysymbol)
            {
                var originalsOfDash = dashRecords.Select(r => MafftEngine.PlainOrAnyResidues(r.Raw, true)).ToList();
                bool nucDash = MafftEngine.GuessNucleotide(originalsOfDash, new MafftOptions { SequenceType = seqtype });
                replaceuLog = "inputfile = dashsequences\nseedoffset = 0\n" + originalsOfDash.Count.ToString(CultureInfo.InvariantCulture) + " x " + originalsOfDash.Max(x => x.Length).ToString(CultureInfo.InvariantCulture)
                    + " - " + originalsOfDash.Min(x => x.Length).ToString(CultureInfo.InvariantCulture) + " " + (nucDash ? 'd' : 'p') + "\n";
            }
            return new DashStageResult(false, hat3, dashRecords, replaceuLog, mergeTable);
        }

        /// <summary><c>sed 's/&gt;DASH_/&gt;DASH|/'</c> of one line: the first occurrence is replaced.</summary>
        private static string SedDashName(string line)
        {
            int i = line.IndexOf(">DASH_", StringComparison.Ordinal);
            return i < 0 ? line : line[..i] + ">DASH|" + line[(i + 6)..];
        }

        /// <summary>The records of a text as <c>awk</c> reads it: the lines without their newline (a last line without newline counts, an empty text has none).</summary>
        private static List<string> AwkRecords(string text)
        {
            var lines = text.Split('\n').ToList();
            if (lines.Count > 0 && lines[^1].Length == 0)
                lines.RemoveAt(lines.Count - 1);
            return lines;
        }

        /// <summary>The number <c>awk</c> reads from the start of a field (<c>0+$i</c>): an optional sign, digits, a fraction and an exponent; 0 where the field does not start with a number.</summary>
        private static double AwkNumber(string field)
        {
            var m = System.Text.RegularExpressions.Regex.Match(field, @"^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?");
            return m.Success && double.TryParse(m.Value, NumberStyles.Float, CultureInfo.InvariantCulture, out double v) ? v : 0;
        }
    }
}
