#pragma warning disable S3626, S3871, S1643, S2325, IDE0052, IDE0051, IDE0059, S127, S3358, S1066, S4487, S1144, CA1823, CS0414, CA1870, S1125, S3776, S107, S138, S1541, S1854
using Seqeron.Genomics.Infrastructure;
using System.Globalization;

namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAligner
{
    internal sealed partial class MafftScriptRun
    {
        /// <summary>The refusal of a run that calls a program which <see cref="MafftInstallation"/> does not hold (the configuration of the library, not a behaviour of mafft).</summary>
        private static NotSupportedException ProgramNotSupplied(string member) => new("The run calls a program of the installation that is not supplied: MafftInstallation." + member + ".");

        private static Func<string, string> MissingPredictor(string member) => _ => throw ProgramNotSupplied(member);

        /// <summary>
        /// The pairwise aligner of an X-INS-i distance (<c>mafft.tmpl</c> 2503 - 2533; the programs of <see cref="MafftInstallation"/>); null for the other distances. LaRA and FOLDALIGN are tested by the script itself; MXSCARNA and DAFS are part of an installation
        /// that has them, and the run asks for them only after it has read the base-pairing probabilities.
        /// </summary>
        private MafftExternalPairs? ExternalAligner()
        {
            if (_fragment != 0)
                return null;
            string directory = _installation.LibraryDirectory;
            static Func<string, string, string> Missing(string member) => (_, _) => throw ProgramNotSupplied(member);
            switch (_distance)
            {
                case "scarna":
                    var mxscarna = _installation.MxscarnaAligner ?? Missing(nameof(MafftInstallation.MxscarnaAligner));
                    return new MafftExternalPairs('s', (bpp, input) => mxscarna(bpp, input), directory);
                case "dafs":
                    // the public releases of DAFS reject --mafft-in: the program fails (MafftInstallation.DafsMafftInterface)
                    Func<string, string, string> dafs = _installation.DafsMafftInterface ? _installation.DafsAligner ?? Missing(nameof(MafftInstallation.DafsAligner)) : static (_, _) => throw new ArgumentException("dafs has no --mafft-in");
                    return new MafftExternalPairs('G', (bpp, input) => dafs(bpp, input), directory);
                case "lara" or "slara":
                    bool simplified = _distance == "slara";
                    return new MafftExternalPairs(simplified ? 'T' : 'B', (parameters, input) => _installation.Lara!(input, parameters, simplified), directory, _laraparams, MafftScript.NormalizeScriptFile(ReadFile(_laraparams)));
                case "foldalignlocal" or "foldalignglobal":
                    return new MafftExternalPairs('H', (options, input) => _installation.Foldalign!(options, input), directory, GlobalFoldalign: _distance == "foldalignglobal");
                default:
                    return null;
            }
        }

        /// <summary>The lines of the epilogue about the program of the pair alignments of an X-INS-i distance.</summary>
        private string ExternalAlignerNote() => _distance switch
        {
            "scarna" => "Pairwise alignments were computed by MXSCARNA\n(Tabei et al., 2008, BMC Bioinformatics 9:33).\n",
            "dafs" => "Pairwise alignments were computed by DAFS\n(Sato et al., 2012,,,,).\n",
            "lara" or "slara" => "Pairwise alignments were computed by LaRA\n(Bauer et al., 2007, BMC Bioinformatics 8:271).\n",
            "foldalignlocal" => "Pairwise alignments were computed by FOLDALIGN (local)\n(Havgaard et al., 2007, PLoS Computational Biology 3:e193).\n",
            "foldalignglobal" => "Pairwise alignments were computed by FOLDALIGN (global)\n(Havgaard et al., 2007, PLoS Computational Biology 3:e193).\n",
            _ => "",
        };

        /// <summary>The conditions under which the port runs the CONTRAfold branch: the installation has <c>contrafoldwrap</c> and <c>contrafold</c>.</summary>
        private bool ContrafoldSupported() => _installation.Contrafold && !_mccaskill && !_dafs;

        /// <summary>
        /// <c>contrafoldwrap -d prefix -i infile &gt; hat4</c> (<c>contrafoldwrap.c</c>): for every sequence (letters other than A, C, G, U / T are N, gaps are removed) it runs <c>contrafold predict _contrafoldin --posteriors 0.01 _contrafoldout</c>
        /// (<see cref="ContrafoldProgram"/>), reads the file as <c>readcontrafold</c> does (the last line is read twice at the end of the file) and writes the pairs <c>i j %f</c> (i &lt; j, zero-based positions) to <c>hat4</c>.
        /// </summary>
        /// <returns><c>hat4</c> and the messages; no <c>hat4</c> when the program stopped.</returns>
        private (string? Hat4, string Messages) ContrafoldWrap(IReadOnlyList<string> originals)
        {
            var sb = new System.Text.StringBuilder("whereiscontrafold = " + _installation.LibraryDirectory + "\ninputfile = infile\n");
            if (!WrapperInputIsNucleotide(originals))
                return (null, sb.Append("nuc only\n").ToString());
            var g0 = MafftGlobals.Parse(Array.Empty<string>());
            g0.Dorp = 'd';
            g0.Constants(Array.Empty<string>());
            sb.Append(g0.Log).Append("running contrafold\n");
            var predictor = _installation.ContrafoldPredictor ?? ContrafoldProgram.PredictPosteriors;
            var hat4 = new System.Text.StringBuilder();
            int njob = originals.Count;
            for (int i = 0; i < njob; i++)
            {
                sb.Append(CultureInfo.InvariantCulture, $"{i + 1} / {njob}\n");
                var nogap = new System.Text.StringBuilder();
                foreach (char c in originals[i])
                {
                    if (c == '-')
                        continue;
                    nogap.Append(SequenceCase.ToLowerAscii(c) switch { 'a' => 'A', 't' or 'u' => 'U', 'g' => 'G', 'c' => 'C', _ => 'N' });
                }
                string posteriors;
                try
                {
                    posteriors = predictor(nogap.ToString(), 0.01);
                }
                catch (ArgumentException)
                {
                    return (null, sb.Append("ERROR: Zero-length sequence read.\nerror in contrafold\n=================================================================\n=================================================================\n==\n== This version of MAFFT supports CONTRAfold v2.02.\n== If you have a lower version of CONTRAfold installed in the\n== " + _installation.LibraryDirectory + " directory,\n== please update it!\n==\n=================================================================\n=================================================================\n").ToString());
                }
                var pairprob = new List<RnaPair>[nogap.Length];
                for (int k = 0; k < pairprob.Length; k++)
                    pairprob[k] = new List<RnaPair>();
                // readcontrafold: the loop tests feof before it reads, so the last line is processed twice
                var lines = posteriors.Split('\n', StringSplitOptions.RemoveEmptyEntries);
                string last = "";
                for (int n = 0; n <= lines.Length; n++)
                {
                    string line = n < lines.Length ? lines[n] : last;
                    last = line;
                    int sp = line.IndexOf(' ');
                    if (sp < 0)
                        continue;
                    int left = MafftGlobals.CAtoi(line[..sp]) - 1;
                    int p2 = line.IndexOf(' ', sp + 1);
                    while (p2 >= 0)
                    {
                        int next = line.IndexOf(' ', p2 + 1);
                        string token = next >= 0 ? line[(p2 + 1)..next] : line[(p2 + 1)..];
                        int colon = token.IndexOf(':');
                        if (colon > 0)
                        {
                            int right = MafftGlobals.CAtoi(token[..colon]) - 1;
                            double prob = MafftGlobals.CAtof(token[(colon + 1)..]);
                            pairprob[left].Add(new RnaPair(right, prob));
                            pairprob[right].Add(new RnaPair(left, prob));
                        }
                        p2 = next;
                    }
                }
                hat4.Append(CultureInfo.InvariantCulture, $">{i}\n");
                for (int k = 0; k < pairprob.Length; k++)
                    foreach (var pt in pairprob[k])
                        if (pt.Pos > k)
                            hat4.Append(CultureInfo.InvariantCulture, $"{k} {pt.Pos} {pt.Score:F6}\n");
            }
            return (hat4.ToString(), sb.ToString());
        }

        /// <summary>
        /// The wrappers get no <c>-D</c> / <c>-P</c>: <c>getnumlen</c> takes the type from the letters, whatever <c>--nuc</c> / <c>--amino</c> say ("nuc only" otherwise; <c>mccaskillwrap.c</c>, <c>contrafoldwrap.c</c>, <c>main</c>).
        /// </summary>
        private static bool WrapperInputIsNucleotide(IReadOnlyList<string> originals) => MafftEngine.GuessNucleotide(originals, new MafftOptions { SequenceType = MafftSequenceType.Auto });

        /// <summary>The conditions under which the port runs the <c>mccaskillwrap</c> branch: the installation has the wrapper (the extensions).</summary>
        private bool McCaskillSupported() => _installation.Mxscarna;

        /// <summary>
        /// <c>mccaskillwrap -s|-G -C n -d prefix -i infile &gt; hat4</c> (<c>mccaskillwrap.c</c>): for every sequence without its gaps the program <c>mxscarnamod -m -writebpp</c> (<see cref="MafftInstallation.MxscarnaPredictor"/>) or <c>dafs --mafft-out</c>
        /// (<see cref="MafftInstallation.DafsPredictor"/>), <c>readrawmccaskill</c> (the threshold 0.01, both directions; a last line without a line end is dropped) and <c>outmccaskill</c> (<c>"%d %d %50.40f"</c>). The threads of <c>-C n</c> number their messages
        /// ("i / n (by thread %4d)") and skip an empty sequence before the message. With several threads the program's messages come in the order in which the threads take the jobs; the run here is the one in which the first thread takes every job (the file <c>hat4</c> is
        /// written after all threads have ended and does not depend on that order). With an empty <c>$numthreads</c> <c>-C</c> takes <c>-d</c> (<c>atoi</c>: 0) and the word of the prefix is left over, so the wrapper stops before it reads anything. With the DAFS of the
        /// public releases <c>--dafs</c> ends at the first sequence that has a residue (<see cref="MafftInstallation.DafsMafftInterface"/>).
        /// </summary>
        private (string? Hat4, string Messages) McCaskillWrap(IReadOnlyList<string> originals)
        {
            if (_numthreads is not { } threads)
                return (null, "nthread = 0\noptions: Check source file !\n");
            var sb = new System.Text.StringBuilder("nthread = " + Atoi(threads).ToString(CultureInfo.InvariantCulture) + "\nwhereismccaskillmea = " + _installation.LibraryDirectory + "\ninputfile = infile\n");
            if (!WrapperInputIsNucleotide(originals))
                return (null, sb.Append("nuc only\n").ToString());
            var g0 = MafftGlobals.Parse(Array.Empty<string>());
            g0.Dorp = 'd';
            g0.Constants(Array.Empty<string>());
            sb.Append(g0.Log).Append(_dafs ? "Running DAFS (Sato et al. 2012; http://www.ncrna.org/).\n" : "Running mxscarna with the mccaskill_mea mode.\n");
            Func<string, string> predictor = !_dafs ? _installation.MxscarnaPredictor ?? MissingPredictor(nameof(MafftInstallation.MxscarnaPredictor))
                : _installation.DafsMafftInterface ? _installation.DafsPredictor ?? MissingPredictor(nameof(MafftInstallation.DafsPredictor))
                : static _ => throw new ArgumentException("dafs has no --mafft-out");
            var hat4 = new System.Text.StringBuilder();
            int njob = originals.Count;
            int nlenmax = originals.Max(o => o.Length);
            for (int i = 0; i < njob; i++)
            {
                string nogap = SequenceCase.ToLowerAscii(originals[i].Replace("-", "", StringComparison.Ordinal)); // readData_pointer: nucleotides in lower case
                if (_numthreads > 0)
                {
                    if (nogap.Length == 0)
                    {
                        hat4.Append(CultureInfo.InvariantCulture, $">{i}\n");
                        continue;
                    }
                    sb.Append(CultureInfo.InvariantCulture, $"{i + 1} / {njob} (by thread {0,4})\n");
                }
                else
                {
                    sb.Append(CultureInfo.InvariantCulture, $"{i + 1} / {njob}\n");
                    if (nogap.Length == 0)
                    {
                        hat4.Append(CultureInfo.InvariantCulture, $">{i}\n");
                        continue;
                    }
                }
                string output;
                try
                {
                    output = predictor(nogap);
                }
                catch (ArgumentException)
                {
                    return (null, sb.Append("ERROR IN mccaskill_mea\n").ToString());
                }
                var pairprob = new List<RnaPair>[nlenmax];
                for (int k = 0; k < nlenmax; k++)
                    pairprob[k] = new List<RnaPair>();
                var lines = output.Split('\n');
                for (int n = 0; n < lines.Length - 1; n++) // a last line without a line end is read together with the end of the file and dropped
                {
                    string line = lines[n];
                    if (line.StartsWith('>'))
                        continue;
                    var f = line.Split(' ', StringSplitOptions.RemoveEmptyEntries);
                    if (f.Length < 3)
                        continue;
                    int left = MafftGlobals.CAtoi(f[0]);
                    int right = MafftGlobals.CAtoi(f[1]);
                    double prob = MafftGlobals.CAtof(f[2]);
                    if (prob < 0.01)
                        continue;
                    if (left != right && prob > 0.0)
                    {
                        if (left < 0 || right < 0 || left >= nlenmax || right >= nlenmax)
                            throw MafftRun.UndefinedBehaviour("a position outside the sequences in the base-pairing probabilities: mccaskillwrap writes outside its table (readrawmccaskill)");
                        pairprob[left].Add(new RnaPair(right, prob));
                        pairprob[right].Add(new RnaPair(left, prob));
                    }
                }
                hat4.Append(CultureInfo.InvariantCulture, $">{i}\n");
                for (int k = 0; k < nlenmax; k++)
                    foreach (var pt in pairprob[k])
                        if (pt.Pos > k)
                            hat4.Append(CultureInfo.InvariantCulture, $"{k} {pt.Pos} {pt.Score.ToString("F40", CultureInfo.InvariantCulture),50}\n");
            }
            sb.Append(CultureInfo.InvariantCulture, $"{_numthreads} thread(s)\n");
            return (hat4.ToString(), sb.ToString());
        }
    }
}
