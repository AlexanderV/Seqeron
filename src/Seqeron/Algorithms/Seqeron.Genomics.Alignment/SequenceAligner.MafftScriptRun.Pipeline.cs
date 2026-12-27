#pragma warning disable S3626, S3871, S1643, S2325, IDE0052, IDE0051, IDE0059, S127, S3358, S1066, S4487, S1144, CA1823, CS0414, CA1870, S1125, S3776, S107, S138, S1541, S1854
using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAligner
{
    internal sealed partial class MafftScriptRun
    {
        /// <summary>The library options that the variables of the script stand for (the arguments the script passes to the binaries are built from them by <see cref="MafftScript"/>).</summary>
        private MafftOptions BuildOptions(IReadOnlyList<string> names, bool nuc)
        {
            _ = nuc;
            var o = new MafftOptions
            {
                SequenceType = _seqtype == "-D" ? MafftSequenceType.Nucleotide : _seqtype == "-P" ? MafftSequenceType.Amino : MafftSequenceType.Auto,
                GapOpen = Num(_gop),
                GapOpenDistance = _opdistspecified ? Num(_gopdist) : null,
                Offset = -Num(_aof),
                GapExtension = -Num(_gexp),
                AnySymbol = _anysymbol,
                Retree = _retreeUser is { } trees ? Clamp(trees) : 1,
                Fft = _fft,
                ForceFft = _forcefft,
                TerminalGapPenalty = _termgapopt.Trim().Length == 0,
                Unweight = _weightopt.Trim() == "-u",
                TupleSize = _tuplesize,
                TreeMixing = TreeMixing(),
                LegacyGapPenalty = _legacygapopt == "-L",
                Threads = Atoi(_numthreads ?? 1),
                ThreadsIterate = Atoi(_numthreadsit ?? 0),
                MaxIterate = Clamp(_iterate ?? 0),
                GuideTree = GuideTreeMethod(),
                GuideTreeText = (GuideTreeMethod() == MafftGuideTree.UserTree || (GuideTreeMethod() is MafftGuideTree.MemSaveTree or MafftGuideTree.StepAdd && _treein)) && _files.TryGetValue(_treeinfile, out var treeText) ? treeText : null,
                LhLimit = _lhlimit.Trim().Length == 0 ? int.MaxValue : MafftGlobals.CAtoi(_lhlimit.Trim().Split(' ')[1]),
                Reorder = _distance == "parttree" ? _partorderopt.Trim().Length == 0 : _outorder == "aligned",
                PartSize = Atoi(_partsize ?? 50),
                GroupSize = Atoi(_groupsize ?? -1),
                TreeOut = _treeout && !_nodeout,
                NodeOut = _nodeout,
                DistOut = _distout,
                Names = names,
                OldGenafParameters = _oldgenafparam,
                AddCount = _nadd,
                Fragment = _fragment,
                ExternalAnchors = _anchoropt.Trim() == "-l" && _files.TryGetValue(_anchorfile, out var anchorText) ? anchorText : null,
                MaxAnchorSeparation = Clamp(_maxanchorseparation ?? 1000),
                AdjustDirection = _adjustdirection,
                NaivePairScore = _usenaivepairscore.Trim() == "-Z",
                FragmentPairs = _distance switch { "ktuplesmulti" => MafftFragmentPairs.KmerMultiPair, "multi" => MafftFragmentPairs.MultiPair, "hybrid" => MafftFragmentPairs.HybridPair, "local" => MafftFragmentPairs.LocalPair, "last" => MafftFragmentPairs.LastPair, "lastmulti" => MafftFragmentPairs.LastMultiPair, _ => MafftFragmentPairs.KmerPair },
                LastPrograms = _installation.Last,
                BlastPrograms = _installation.Blast,
                LastDirectory = _installation.LastDirectory,
                LibraryDirectory = _installation.LibraryDirectory,
                LastE = Atoi(_lastE ?? 5000),
                LastM = Atoi(_lastM ?? 3),
                LastSubOptimal = _lastSubopt.Trim() == "-S",
                LastOnce = _lastOnce.Trim() == "-U",
                CodonPositions = _codonposfile != "/dev/null" && _files.TryGetValue(_codonposfile, out var codonPosText) ? codonPosText : null,
                CodonScores = _codonscorefile != "/dev/null" && _files.TryGetValue(_codonscorefile, out var codonScoreText) ? codonScoreText : null,
                MergeTable = _mergetable != "/dev/null" && _files.TryGetValue(_mergetable, out var mergeText) ? MafftScript.NormalizeScriptFile(mergeText) : null,
                AddProfile = _addarg0.Trim() == "-I",
                KeepLength = _add2ndhalfarg.Contains("-Y", StringComparison.Ordinal),
                MapOut = MapOutMode(),
                Smoothing = _add2ndhalfarg.Contains("-p", StringComparison.Ordinal),
                NamesAreProgramTitles = true,
                MinimumWeight = Num(_minimumweight),
                FixThreshold = Num(_fixthreshold),
                ShiftPenalty = Num(_spfactor),
                UnalignLevel = Num(_unalignlevel),
                AaMatrix = _sbstmodel.Contains("-b -1", StringComparison.Ordinal) ? (_files.TryGetValue(_scorematrix, out var aaText) ? MafftProgramIo.DropEmptyLines(MafftProgramIo.CarriageReturnsToNewlines(aaText)) : "")
                    : _sbstmodel.Contains("-b -2", StringComparison.Ordinal) ? (_files.TryGetValue(_scorematrix, out var textMatrix) ? MafftProgramIo.DropEmptyLines(MafftProgramIo.CarriageReturnsToNewlines(textMatrix)) : "") : null,
                TextMode = _f2clext == "-E",
                CoreOut = _coreout,
                CoreExtend = _coreext.Trim() == "-c",
                CoreThreshold = _corethr,
                CoreWindow = _corewin,
                RandomSeed = Atoi(_randomseed ?? 0),
                NoSegmentation = _bunkatsuopt.Trim() == "-B",
                OneIteration = _oneiterationopt.Trim() == "-r",
                SumOfPairs = _sprigorous,
                SumOfPairsRefinement = _algoptit.Contains("-@", StringComparison.Ordinal),
                NoScore = _scorecalcopt.Trim() == "-Z",
                ParallelizationStrategy = _parallelizationstrategy,
                ScoreOut = _scoreoutarg.Trim().Length > 0,
                OutNumber = _outnum.Trim() == "-n",
                SparsePickup = ShellWords(_npickup) is [var pickupWord] ? MafftGlobals.CAtoi(pickupWord) : 0,
                SparsePickupWords = ShellWords(_npickup),
                ThreadsProgressive = _numthreadstb is { } progressive ? Atoi(progressive) : null,
                Unset = UnsetVariables(),
                MemoryMode = _memopt.Trim() == "-M -B" ? MafftMemoryMode.MemSave : _memopt.Trim() == "-N" ? MafftMemoryMode.NoMemSave : MafftMemoryMode.Default,
                PartTree = _distance != "parttree" ? MafftPartTree.None : _partdist == "fasta" ? MafftPartTree.Fasta : _partdist == "localalign" ? MafftPartTree.DynamicProgramming : MafftPartTree.KmerDistance,
                PairLibrary = _fragment != 0 ? MafftPairLibrary.None : _distance switch { "global" => MafftPairLibrary.Global, "local" => MafftPairLibrary.Local, "blast" => MafftPairLibrary.Blast, "localgenaf" => MafftPairLibrary.Genaf, "fasta" => _sw ? MafftPairLibrary.FastaSmithWaterman : MafftPairLibrary.Fasta, "hybrid" => MafftPairLibrary.Hybrid, "last" => MafftPairLibrary.Last, "scarna" or "dafs" or "lara" or "slara" or "foldalignlocal" or "foldalignglobal" => MafftPairLibrary.Global, _ => MafftPairLibrary.None },
                ExternalPairs = ExternalAligner(),
                WeightI = Num(_weighti),
                GlobalPairOpen = Num(_pggop),
                GlobalPairOffset = Num(_pgaof),
                GlobalPairExtension = Num(_pgexp),
                LocalPairOpen = Num(_lgop),
                LocalPairOffset = Num(_laof),
                LocalPairExtension = Num(_lexp),
                GenafOpen = Num(_LGOP),
                GenafExtension = Num(_LEXP),
            };
            return ApplyModel(o);
        }

        /// <summary>The messages of <c>--adjustdirection</c> in the runs that end before the alignment programs: the block of the script stands behind <c>replaceu</c> and before the checks of <c>--seed</c> with <c>--dash</c> and the pair programs.</summary>
        private void DirectionMessages(List<MafftProgramIo.Record> recs)
        {
            if (_adjustdirection == 0)
                return;
            var originals = recs.Select(r => MafftEngine.PlainOrAnyResidues(r.Raw, _anysymbol)).ToArray();
            var log = new StringBuilder();
            MafftEngine.RunDirectionBlock(BuildOptions(recs.Select((r, i) => Title(i, r.Name)).ToList(), false), originals, log);
            Prog(log.ToString());
        }

        /// <summary><c>cp "$TMPFILE/name" target</c>. The temporary directory of the script is <c>mktemp -dt mafft.XXXXXXXXXX</c>: its random name is written as <c>/tmp/mafft.XXXXXXXXXX</c>.</summary>
        private void CopyOfTemporaryFile(string? content, string name, string target)
        {
            if (content != null)
                _outFiles[target] = content;
            else
                Err("cp: cannot stat '/tmp/mafft.XXXXXXXXXX/" + name + "': No such file or directory\n");
        }

        /// <summary><c>[ $npickup -ne 0 ]</c> (line 2803): <c>$npickup</c> is not quoted, so the words of the value of <c>--sparsepickup</c> are the words of the test of bash.</summary>
        private bool PickupTest(string[] words)
        {
            try
            {
                return new BashTestExpression([.. words, "-ne", "0"]).Value();
            }
            catch (BashTestException error)
            {
                BashTestMessage(2803, error.Message);
                return false;
            }
        }

        private sealed class BashTestException(string message) : Exception(message);

        /// <summary>
        /// The builtin <c>test</c> of bash 5.2 (test.c: the rules by the number of words, then <c>expr</c> / <c>or</c> / <c>and</c> / <c>term</c>) with its messages. File operators are false: no word of a value of an option names a file of the test.
        /// </summary>
        private sealed class BashTestExpression(string[] a)
        {
            private const string UnaryOperators = "abcdefghknoprstuwxzGLOSNvR";
            private static readonly string[] BinaryOperators = ["=", "==", "!=", "<", ">", "-nt", "-ot", "-ef", "-eq", "-ne", "-lt", "-le", "-gt", "-ge"];
            private int _pos;

            internal bool Value() => a.Length switch
            {
                2 => Two(0),
                3 => Three(0),
                4 when a[0] == "!" => !Three(1),
                4 when a[0] == "(" && a[3] == ")" => Two(1),
                _ => Whole(),
            };

            private static bool IsUnary(string w) => w.Length == 2 && w[0] == '-' && UnaryOperators.Contains(w[1], StringComparison.Ordinal);

            private static bool IsBinary(string w) => Array.IndexOf(BinaryOperators, w) >= 0;

            private static bool Unary(string op, string value) => op switch { "-n" => value.Length > 0, "-z" => value.Length == 0, _ => false };

            private static long Number(string w)
            {
                if (long.TryParse(w, NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out long v))
                    return v;
                throw new BashTestException(w + ": integer expression expected");
            }

            private static bool Binary(string left, string op, string right)
            {
                switch (op)
                {
                    case "=" or "==": return left == right;
                    case "!=": return left != right;
                    case "<": return string.CompareOrdinal(left, right) < 0;
                    case ">": return string.CompareOrdinal(left, right) > 0;
                    case "-nt" or "-ot" or "-ef": return false;
                }

                long x = Number(left), y = Number(right);
                return op switch { "-eq" => x == y, "-ne" => x != y, "-lt" => x < y, "-le" => x <= y, "-gt" => x > y, _ => x >= y };
            }

            private bool Two(int i)
            {
                if (a[i] == "!")
                    return a[i + 1].Length == 0;
                if (IsUnary(a[i]))
                    return Unary(a[i], a[i + 1]);
                throw new BashTestException(a[i] + ": unary operator expected");
            }

            private bool Three(int i)
            {
                if (IsBinary(a[i + 1]))
                    return Binary(a[i], a[i + 1], a[i + 2]);
                if (a[i + 1] == "-a")
                    return a[i].Length > 0 && a[i + 2].Length > 0;
                if (a[i + 1] == "-o")
                    return a[i].Length > 0 || a[i + 2].Length > 0;
                if (a[i] == "!")
                    return !Two(i + 1);
                if (a[i] == "(" && a[i + 2] == ")")
                    return a[i + 1].Length > 0;
                throw new BashTestException(a[i + 1] + ": binary operator expected");
            }

            private bool Whole()
            {
                bool value = Or();
                if (_pos != a.Length)
                    throw new BashTestException(a[_pos].StartsWith('-') ? "syntax error: `" + a[_pos] + "' unexpected" : "too many arguments");
                return value;
            }

            private bool Or()
            {
                bool value = And();
                if (_pos >= a.Length || a[_pos] != "-o")
                    return value;
                _pos++;
                bool other = Or();
                return value || other;
            }

            private bool And()
            {
                bool value = Term();
                if (_pos >= a.Length || a[_pos] != "-a")
                    return value;
                _pos++;
                bool other = And();
                return value && other;
            }

            private bool Term()
            {
                if (_pos >= a.Length)
                    throw new BashTestException("argument expected");
                bool value;
                if (a[_pos] == "!")
                {
                    _pos++;
                    return !Term();
                }

                if (a[_pos] == "(")
                {
                    _pos++;
                    value = Or();
                    if (_pos >= a.Length || a[_pos] != ")")
                        throw new BashTestException("`)' expected, found " + (_pos >= a.Length ? "]" : a[_pos]));
                    _pos++;
                }
                else if (_pos + 3 <= a.Length && IsBinary(a[_pos + 1]))
                {
                    value = Binary(a[_pos], a[_pos + 1], a[_pos + 2]);
                    _pos += 3;
                }
                else if (_pos + 2 <= a.Length && IsUnary(a[_pos]))
                {
                    value = Unary(a[_pos], a[_pos + 1]);
                    _pos += 2;
                }
                else
                {
                    value = a[_pos].Length > 0;
                    _pos++;
                }

                return value;
            }
        }

        /// <summary>A number of the script as a program reads it (<c>atoi</c>: the low 32 bits).</summary>
        private static int Atoi(long v) => unchecked((int)v);

        /// <summary>A number that the script and the programs only compare.</summary>
        private static int Clamp(long v) => (int)Math.Clamp(v, int.MinValue, int.MaxValue);

        /// <summary>An unquoted <c>$variable</c> of the script: split at blanks, tabs and newlines; an empty value is no word.</summary>
        private static string[] ShellWords(string value) => value.Split(new[] { ' ', '\t', '\n' }, StringSplitOptions.RemoveEmptyEntries);

        private MafftUnsetVariables UnsetVariables()
        {
            var unset = MafftUnsetVariables.None;
            void Add(long? v, MafftUnsetVariables name)
            {
                if (v == null)
                    unset |= name;
            }

            Add(_iterate, MafftUnsetVariables.MaxIterate);
            Add(_cycle, MafftUnsetVariables.Retree);
            Add(_numthreads, MafftUnsetVariables.Threads);
            Add(_numthreadstb, MafftUnsetVariables.ThreadsProgressive);
            Add(_numthreadsit, MafftUnsetVariables.ThreadsIterate);
            Add(_groupsize, MafftUnsetVariables.GroupSize);
            Add(_partsize, MafftUnsetVariables.PartSize);
            Add(_maxanchorseparation, MafftUnsetVariables.MaxAnchorSeparation);
            Add(_randomseed, MafftUnsetVariables.RandomSeed);
            Add(_lastE, MafftUnsetVariables.LastE);
            Add(_lastM, MafftUnsetVariables.LastM);
            if (_laof.Length == 0)
                unset |= MafftUnsetVariables.LocalPairOffset;
            if (_pgaof.Length == 0)
                unset |= MafftUnsetVariables.GlobalPairOffset;
            return unset;
        }

        private const string PassMarker = "\u0001later passes\u0001";

        /// <summary>
        /// <c>--mpi</c> with <c>--large</c> / <c>--memsavetree</c> and <c>--localpair</c> / <c>--globalpair</c>: the script runs <c>$prefix/mpiscript</c>, which the installation does not have; <c>sh</c> says so into the progress file and the
        /// script stops.
        /// </summary>
        private int MpiScriptMissing(List<string> seqs, string? seedReplaceuLog)
        {
            if (_anysymbol)
            {
                var originals = seqs.Select(s => MafftEngine.PlainOrAnyResidues(s, true)).ToList();
                var type = _seqtype == "-D" ? MafftSequenceType.Nucleotide : _seqtype == "-P" ? MafftSequenceType.Amino : MafftSequenceType.Auto;
                Prog(seedReplaceuLog ?? MafftEngine.ReplaceuLog(originals, MafftEngine.GuessNucleotide(originals, new MafftOptions { SequenceType = type })));
            }

            Prog("sh: 0: cannot open " + _installation.LibraryDirectory + "/mpiscript: No such file\n");
            return 1;
        }

        /// <summary>A program that a signal kills: what it had written goes where its standard error went, the message of the shell to the standard error of the script.</summary>
        private int Killed(MafftCrashException crash, int? cycletbfast, bool memsavetree)
        {
            ProgPrograms(crash.ProgramLog, cycletbfast);
            Err(ShellSignalMessage(crash.Signal, CrashCommandText(crash.Program, memsavetree)));
            return crash.ExitCode;
        }

        /// <summary>
        /// The progress text of the programs, with the messages of the script where its loop over the later tree passes and its test for the iterative refinement stand: <c>while [ $cycletbfast -gt 1 ]</c> (line 2651) and
        /// <c>if [ $iterate -gt 0 ]</c> (line 2663) with an empty variable.
        /// </summary>
        private void ProgPrograms(string text, int? cycletbfast)
        {
            int at = text.IndexOf(PassMarker, StringComparison.Ordinal);
            if (at < 0)
            {
                Prog(text);
                return;
            }

            Prog(text[..at]);
            if (cycletbfast == null)
                BashTestMessage(2651, "-gt: unary operator expected");
            _ = Gt(_iterate, 0, 2663);
            Prog(text[(at + PassMarker.Length)..]);
        }

        /// <summary>The method that the script lets <c>-U</c> read: <c>--pileup</c> / <c>--randomchain</c> / <c>--large</c> ... write their name to <c>_guidetree</c> (only with the 6-mer distances), <c>--treein</c> gives the tree of the user.</summary>
        private MafftGuideTree GuideTreeMethod()
        {
            if (_treeext is "memsavetree" or "stepadd" && _distance is "global" or "local" or "localgenaf")
                return _treeext == "stepadd" ? MafftGuideTree.StepAdd : MafftGuideTree.MemSaveTree;
            if (_treeext != "none" && _distance == "ktuples")
            {
                return _treeext switch
                {
                    "randomchain" => MafftGuideTree.RandomChain,
                    "pileup" => MafftGuideTree.Pileup,
                    "memsavetree" => MafftGuideTree.MemSaveTree,
                    "memsavetreex" => MafftGuideTree.MemSaveTreeX,
                    "stepadd" => MafftGuideTree.StepAdd,
                    "youngestlinkage" => MafftGuideTree.YoungestLinkage,
                    _ => MafftGuideTree.Default,
                };
            }
            return _treein ? MafftGuideTree.UserTree : MafftGuideTree.Default;
        }

        /// <summary>The last of <c>-Z</c> (1) / <c>-z</c> (2) in the options that the script passes on for the added sequences.</summary>
        private int MapOutMode()
        {
            int mode = 0;
            foreach (var t in _add2ndhalfarg.Split(' ', StringSplitOptions.RemoveEmptyEntries))
            {
                if (t == "-Z")
                    mode = 1;
                else if (t == "-z")
                    mode = 2;
            }
            return mode;
        }

        private double? TreeMixing()
        {
            int i = _treealg.IndexOf("-X", StringComparison.Ordinal);
            string v = _treealg[(i + 2)..].Trim();
            return v == "0.1" ? null : Num(v);
        }

        /// <summary><c>$model</c>: <c>-b</c> / <c>-j</c> / <c>-m</c>, <c>-k</c>, <c>-a</c>, <c>-:</c>.</summary>
        private MafftOptions ApplyModel(MafftOptions o)
        {
            var w = _sbstmodel.Split(' ', StringSplitOptions.RemoveEmptyEntries);
            if (w.Length >= 2)
            {
                int v = MafftGlobals.CAtoi(w[1]);
                o = w[0] switch
                {
                    "-b" => o with { ScoringModel = MafftScoringModel.Blosum, Blosum = v },
                    "-j" => o with { ScoringModel = MafftScoringModel.Jtt, Pam = v },
                    "-m" => o with { ScoringModel = MafftScoringModel.Tm, Pam = v },
                    _ => o,
                };
            }
            var k = _kappa.Split(' ', StringSplitOptions.RemoveEmptyEntries);
            if (k.Length >= 2)
                o = o with { Kappa = MafftGlobals.CAtoi(k[1]) };
            return o with { FrequencyModel = _fmodel.Contains("-a", StringComparison.Ordinal) || w.Contains("-a"), WildcardN = _nmodel.Contains("-:", StringComparison.Ordinal) };
        }

        /// <summary>The title of sequence <paramref name="i"/> in the files of the programs.</summary>
        private string Title(int i, string name)
        {
            string t = _anysymbol ? Truncate(Prefix(i) + name, MafftProgramIo.NameLimit) : name;
            if (_outnum.Trim() == "-n")
            {
                int c = t.IndexOf("_numo_e_", StringComparison.Ordinal);
                string tail = c >= 0 ? t[(c + 8)..] : t;
                t = Truncate("_numo_s_" + (i + 1).ToString("D8", CultureInfo.InvariantCulture) + "_numo_e_" + tail, MafftProgramIo.NameLimit);
            }
            return t;
        }

        /// <summary>
        /// <c>--blastpair</c> and <c>--dash</c> in an installation without their programs (<c>blastall</c> for <c>dndblast</c>: no <see cref="MafftInstallation.Blast"/>; <c>dash_client</c>: no <see cref="MafftInstallation.Dash"/>), as the reference
        /// installation is: the messages of the script and of <c>dndblast</c> after the run of <c>replaceu</c>.
        /// </summary>
        private int PairProgramMissing(List<MafftProgramIo.Record> recs)
        {
            var originals = recs.Select(r => MafftEngine.PlainOrAnyResidues(r.Raw, _anysymbol)).ToList();
            bool nuc1 = MafftEngine.GuessNucleotide(originals, new MafftOptions { SequenceType = _seqtype == "-D" ? MafftSequenceType.Nucleotide : _seqtype == "-P" ? MafftSequenceType.Amino : MafftSequenceType.Auto });
            if (_anysymbol)
                Prog(MafftEngine.ReplaceuLog(originals, nuc1));
            DirectionMessages(recs);
            if (_newdash)
            {
                var plain = recs.Select(r => MafftEngine.PlainResidues(r.Raw)).ToList();
                if (MafftEngine.GuessNucleotide(plain, new MafftOptions()) && _seqtype != "-P")
                {
                    Prog("\nError: This data seems to be nucleotide sequences.\nAdd the --amino flag if this is surely protein.\n\n");
                    return 1;
                }
                Err("\n== Install DASH client =====================================================\nTo use this feature, uncomment the following line in Makefile\nDASH_CLIENT = dash_client\nand re-compile the source.\nNote that it requires the 'Go' compiler.\n============================================================================\n\n");
                return 1;
            }
            // dndblast: constants(), then "formatting .. " and the missing data file of blast
            // the script calls dndblast without any argument: the model of the command line (--bl, --jtt, --tm, --aamatrix, --text) does not reach it
            var g = MafftGlobals.Parse(Array.Empty<string>());
            // and it guesses the kind of the data itself from its input file (--nuc, --amino, --text do not reach it; with --anysymbol that file is the one replaceu wrote)
            var input = _anysymbol ? originals.Select(s => MafftEngine.ReplaceUnusual(s, nuc1)).ToList() : originals;
            g.Dorp = MafftEngine.GuessNucleotide(input, new MafftOptions()) ? 'd' : 'p';
            g.Constants(Array.Empty<string>());
            Prog(g.Log.ToString());
            Prog("formatting .. Cannot open datafile.\n");
            return 1;
        }

        /// <summary>
        /// The seed part of the script (<c>mafft.tmpl</c> 2374 - 2415): for every seed file (<c>seedN</c>, the numbers count down) <c>multi2hat3s -t nseq -o seedoffset -i seedN</c> writes the seed sequences (<c>&gt;_seed_name</c>, with gaps) in front of the
        /// input and its blocks to <c>hat3.seed</c>; the offset grows by the number of lines of the file that start with '&gt;', '|' or '='. With <c>--seedtable</c> the file of the user is <c>hat3.seed</c>. A failing program stops the script with status 1.
        /// With <c>--anysymbol</c> every seed file goes through <c>replaceu -o seedoffset</c> first (the records of the engine keep the original rows, <c>restoreu</c> reads the seeds and the input from <c>orig</c>) and the input is read again with its own offset.
        /// </summary>
        private (bool Failed, string Hat3, List<MafftProgramIo.Record> SeedRecords, string? ReplaceuLog, List<string>? AnySymbolTitles) SeedStage(int nseq, List<MafftProgramIo.Record> inputRecords)
        {
            var records = new List<MafftProgramIo.Record>();
            if (_seed == "x")
                return (false, MafftScript.NormalizeScriptFile(ReadFile(_seedtablefile)), records, null, null);
            var files = _seedfiles.Split(' ', StringSplitOptions.RemoveEmptyEntries).Skip(1).ToList();
            var hat3 = new StringBuilder();
            var log = new StringBuilder();
            var titles = _anysymbol ? new List<string>() : null;
            var seqtype = _seqtype == "-D" ? MafftSequenceType.Nucleotide : _seqtype == "-P" ? MafftSequenceType.Amino : MafftSequenceType.Auto;
            if (_anysymbol)
            {
                var originalsOfInput = inputRecords.Select(r => MafftEngine.PlainOrAnyResidues(r.Raw, true)).ToList();
                log.Append(MafftEngine.ReplaceuLog(originalsOfInput, MafftEngine.GuessNucleotide(originalsOfInput, new MafftOptions { SequenceType = seqtype })));
            }
            int seedoffset = 0;
            for (int k = 0; k < files.Count; k++)
            {
                string text = MafftProgramIo.CarriageReturnsToNewlines(ReadFile(files[k]));
                int count = MafftProgramIo.SplitLines(text).Count(l => l.Length > 0 && l[0] is '>' or '|' or '=');
                string fileName = "seed" + (files.Count - k).ToString(CultureInfo.InvariantCulture);
                List<string>? originals = null;
                var seedRecs = MafftProgramIo.Records(text);
                if (_anysymbol)
                {
                    if (seedRecs.Any(r => r.Raw.IndexOfAny(SymbolsOfTitles) >= 0))
                    {
                        // getnumlen_casepreserve of replaceu stops at such a character of a sequence; the script stops with it ("|| exit 1")
                        log.Append("inputfile = ").Append(fileName).Append("\nseedoffset = ").Append(seedoffset.ToString(CultureInfo.InvariantCulture)).Append('\n')
                            .Append(SymbolOfTitleInSequence);
                        Prog(log.ToString());
                        return (true, "", records, null, null);
                    }
                    originals = seedRecs.Select(r => MafftEngine.PlainOrAnyResidues(r.Raw, true)).ToList();
                    bool nucSeed = MafftEngine.GuessNucleotide(originals, new MafftOptions { SequenceType = seqtype });
                    log.Append("inputfile = ").Append(fileName).Append("\nseedoffset = ").Append(seedoffset.ToString(CultureInfo.InvariantCulture)).Append('\n')
                        .Append(originals.Count.ToString(CultureInfo.InvariantCulture)).Append(" x ").Append(originals.Count == 0 ? 0 : originals.Max(x => x.Length).ToString(CultureInfo.InvariantCulture)).Append(" - ")
                        .Append(originals.Count == 0 ? 0 : originals.Min(x => x.Length).ToString(CultureInfo.InvariantCulture)).Append(' ').Append(nucSeed ? 'd' : 'p').Append('\n');
                    var clean = new StringBuilder();
                    for (int i = 0; i < seedRecs.Count; i++)
                        clean.Append(">_os_").Append((i + seedoffset).ToString(CultureInfo.InvariantCulture)).Append("_oe_").Append(seedRecs[i].Name).Append('\n').Append(MafftEngine.ReplaceUnusual(originals[i], nucSeed)).Append('\n');
                    text = clean.ToString();
                }
                var m = MafftRun.Multi2Hat3s(text, nseq, seedoffset, fileName);
                log.Append(m.Log);
                if (m.Failure != null)
                {
                    log.Append(m.Failure.Text);
                    Prog(log.ToString());
                    return (true, "", records, null, null);
                }
                var produced = MafftProgramIo.Records(m.Rows);
                for (int i = 0; i < produced.Count; i++)
                {
                    records.Add(_anysymbol ? new MafftProgramIo.Record(produced[i].Name, originals![i]) : produced[i]);
                    titles?.Add(produced[i].Name.Length > MafftProgramIo.NameLimit ? produced[i].Name[..MafftProgramIo.NameLimit] : produced[i].Name);
                }
                hat3.Append(m.Hat3);
                seedoffset += count;
            }
            if (_anysymbol)
            {
                var originalsOfInput = inputRecords.Select(r => MafftEngine.PlainOrAnyResidues(r.Raw, true)).ToList();
                bool nucInput = MafftEngine.GuessNucleotide(originalsOfInput, new MafftOptions { SequenceType = seqtype });
                log.Append("inputfile = orig2\nseedoffset = ").Append(seedoffset.ToString(CultureInfo.InvariantCulture)).Append('\n')
                    .Append(originalsOfInput.Count.ToString(CultureInfo.InvariantCulture)).Append(" x ").Append(originalsOfInput.Count == 0 ? 0 : originalsOfInput.Max(x => x.Length).ToString(CultureInfo.InvariantCulture)).Append(" - ")
                    .Append(originalsOfInput.Count == 0 ? 0 : originalsOfInput.Min(x => x.Length).ToString(CultureInfo.InvariantCulture)).Append(' ').Append(nucInput ? 'd' : 'p').Append('\n');
            }
            else
            {
                Prog(log.ToString());
            }
            return (false, hat3.ToString(), records, _anysymbol ? log.ToString() : null, titles);
        }

        private static string Prefix(int i) => "_os_" + i.ToString(CultureInfo.InvariantCulture) + "_oe_";

        private static string Truncate(string s, int n) => s.Length > n ? s[..n] : s;

        /// <summary><c>restoreu</c>: the text from "_os_" to the first "_oe_" is removed from the title.</summary>
        private static string RemovePrefix(string name)
        {
            int os = name.IndexOf("_os_", StringComparison.Ordinal);
            int oe = name.IndexOf("_oe_", StringComparison.Ordinal);
            return os < 0 || oe < 0 ? name : name[..os] + name[(oe + 4)..];
        }

        private static readonly char[] SymbolsOfTitles = { '=', '<', '>' };

        /// <summary>The message of <c>getnumlen_casepreserve</c> (<c>io.c</c>).</summary>
        private const string SymbolOfTitleInSequence = "\nCharacters '= < >' can be used only in the title lines in the --anysymbol or --text mode.\n\n";

        private int Pipeline(string infile, int nseq, int nadd, string strategy, string explanation, string performance, bool memsavetree, int? cycletbfast, string localparam)
        {
            _ = nseq;
            _ = nadd;
            _ = localparam;

            // mafft.tmpl: the first run of replaceu (--anysymbol, on the input with the added sequences); it stops at '=', '<' or '>' of a sequence and the script with it
            if (_anysymbol && MafftProgramIo.Records(infile).Any(r => r.Raw.IndexOfAny(SymbolsOfTitles) >= 0))
            {
                Prog("inputfile = orig\n" + SymbolOfTitleInSequence);
                return 1;
            }

            if (_mergetable != "/dev/null" && _nadd > 0)
            {
                // mafft.tmpl: --merge with --add / --addprofile, after the run of replaceu
                var orig = MafftProgramIo.Records(infile).Select(r => MafftEngine.PlainOrAnyResidues(r.Raw, _anysymbol)).ToList();
                if (_anysymbol)
                    Prog(MafftEngine.ReplaceuLog(orig, MafftEngine.GuessNucleotide(orig, new MafftOptions { SequenceType = _seqtype == "-D" ? MafftSequenceType.Nucleotide : _seqtype == "-P" ? MafftSequenceType.Amino : MafftSequenceType.Auto })));
                Err("Impossible\n");
                return 1;
            }
            if (_newdash && (_seed != "x" || _seedtable != "x"))
            {
                // mafft.tmpl 2316 - 2330: after the run of replaceu, before any program (the client included)
                var orig = MafftProgramIo.Records(infile).Select(r => MafftEngine.PlainOrAnyResidues(r.Raw, _anysymbol)).ToList();
                if (_anysymbol)
                    Prog(MafftEngine.ReplaceuLog(orig, MafftEngine.GuessNucleotide(orig, new MafftOptions { SequenceType = _seqtype == "-D" ? MafftSequenceType.Nucleotide : _seqtype == "-P" ? MafftSequenceType.Amino : MafftSequenceType.Auto })));
                DirectionMessages(MafftProgramIo.Records(infile));
                Prog("The combination of --seed and --dash is impossible at present.\n");
                return 1;
            }
            // dndblast fails in the installation without BLAST only when there is a sequence: with none it starts no program
            if (_distance == "blast" && _installation.Blast == null && nseq > 0 || _newdash && _installation.Dash == null)
                return PairProgramMissing(MafftProgramIo.Records(infile));
            if (_distance == "ktuplesmulti" && _fragment == 0)
            {
                // the chain of the script has no branch for it: "Impossible" after replaceu
                var orig = MafftProgramIo.Records(infile).Select(r => MafftEngine.PlainOrAnyResidues(r.Raw, _anysymbol)).ToList();
                if (_anysymbol)
                    Prog(MafftEngine.ReplaceuLog(orig, MafftEngine.GuessNucleotide(orig, new MafftOptions { SequenceType = _seqtype == "-D" ? MafftSequenceType.Nucleotide : _seqtype == "-P" ? MafftSequenceType.Amino : MafftSequenceType.Auto })));
                DirectionMessages(MafftProgramIo.Records(infile));
                Err("Impossible\n");
                return 1;
            }
            bool seedRun = _seed != "x" || _seedtable != "x" || _newdash;
            bool engine = (_fragment == 0 ? _distance is "ktuples" or "global" or "local" or "localgenaf" or "parttree" or "fasta" or "blast" or "hybrid" or "last" or "scarna" or "dafs" or "lara" or "slara" or "foldalignlocal" or "foldalignglobal"
                : _distance is "ktuples" or "ktuplesmulti" or "multi" or "hybrid" or "local" or "last" or "lastmulti");
            if (_nadd > 0 && _distance == "parttree")
                throw new NotSupportedException("--add with --parttree: the script refuses it (Impossible).");
            if (!engine || cycletbfast > 1 && _distance != "parttree" && !seedRun)
                throw new NotSupportedException("The script has no branch for the strategy '" + strategy + "' (distance " + _distance + "): not reachable.");
            var recs = MafftProgramIo.Records(infile);
            string? seedHat3 = null;
            string? seedReplaceuLog = null;
            List<string>? seedTitles = null;
            string? dashMergeTable = null;
            if (_newdash)
            {
                var dash = DashStage(infile, _installation.Dash!);
                if (dash.Failed)
                    return 1;
                seedHat3 = dash.Hat3;
                seedReplaceuLog = dash.ReplaceuLog;
                dashMergeTable = dash.MergeTable;
                recs = dash.Records;
            }
            else if (seedRun)
            {
                var seedStage = SeedStage(nseq, recs);
                if (seedStage.Failed)
                    return 1;
                seedHat3 = seedStage.Hat3;
                seedReplaceuLog = seedStage.ReplaceuLog;
                seedTitles = seedStage.AnySymbolTitles;
                recs = seedStage.SeedRecords.Concat(recs).ToList();
            }
            // mafft.tmpl 2488 - 2494: the wrapper of the base-pairing probabilities reads infile with the seed sequences, whatever the strategy is (only tbfast and dvtditr read its file hat4)
            MafftRnaPairing? rnaPairing = null;
            if ((_mccaskill || _dafs) && McCaskillSupported())
                rnaPairing = new MafftRnaPairing("") { Wrapper = McCaskillWrap };
            else if (_contrafold && ContrafoldSupported())
                rnaPairing = new MafftRnaPairing("") { Wrapper = ContrafoldWrap };
            else if (_mccaskill || _dafs || _contrafold)
                throw ProgramNotSupplied(_contrafold ? nameof(MafftInstallation.Contrafold) : nameof(MafftInstallation.Mxscarna));
            if (_rnaalifold)
                rnaPairing = (rnaPairing ?? new MafftRnaPairing("")) with { Alifold = true, AlifoldProgram = _installation.RnaAlifold, GapExtension = _rgep, Ribosum = _rnascoremtx.Trim() == "-s" };
            string pre;
            var names = new List<string>();
            foreach (var r in recs)
                names.Add(r.Name);
            // the title as the programs hold it (replaceu: prefix "_os_<i>_oe_"; --outnum: prefix "_numo_s_<i>_numo_e_"; both inside the 254 characters)
            var shown = new List<string>();
            for (int i = 0; i < recs.Count; i++)
                shown.Add(Title(i, names[i]));
            if (seedTitles != null)
                for (int i = 0; i < seedTitles.Count; i++)
                    shown[i] = seedTitles[i];
            var o = BuildOptions(shown, false);
            if (rnaPairing != null)
                o = o with { RnaPairing = rnaPairing with { GapOpen = _rgop, ConsistencyWeight = _weightm, StructureWeight = _weightr } };
            if (dashMergeTable != null)
                o = o with { MergeTable = dashMergeTable };
            if (seedHat3 != null)
                o = o with { SeedTable = seedHat3, SeedCycle = cycletbfast ?? 1, ReplaceuLogOverride = seedReplaceuLog };
            if (cycletbfast == null || _iterate == null)
                o = o with { ScriptPassMarker = PassMarker };
            MafftRunResult res;
            var seqs = recs.Select(r => r.Raw).ToList();
            if (_anysymbol && seqs.Any(s => s.IndexOfAny(new[] { '=', '<', '>' }) >= 0))
            {
                Prog("inputfile = orig\n\nCharacters '= < >' can be used only in the title lines in the --anysymbol or --text mode.\n\n");
                return 1;
            }
            if (_mpi && memsavetree && _distance is "global" or "local")
                return MpiScriptMissing(seqs, seedReplaceuLog); // lines 2537 / 2545: "sh $mpiscript ... nodepair_mpi" in place of nodepair
            string progress;
            bool shortInput = false;
            if (recs.Count <= 1)
            {
                // the programs of the chain stop one after the other (MafftEngine.ShortInputChain)
                if (rnaPairing?.Wrapper is { } wrapper)
                {
                    // no program of the engine runs: the wrapper runs here, behind the messages of replaceu
                    var originals = seqs.Select(s => MafftEngine.PlainOrAnyResidues(s, _anysymbol)).ToList();
                    if (_anysymbol)
                    {
                        Prog(seedReplaceuLog ?? MafftEngine.ReplaceuLog(originals, MafftEngine.GuessNucleotide(originals, new MafftOptions { SequenceType = _seqtype == "-D" ? MafftSequenceType.Nucleotide : _seqtype == "-P" ? MafftSequenceType.Amino : MafftSequenceType.Auto })));
                        seedReplaceuLog = "";
                    }
                    var (hat4, messages) = wrapper(originals);
                    Prog(messages);
                    if (hat4 == null)
                        return 1;
                }
                res = recs.Count == 0 ? new MafftRunResult(MultipleAlignmentResult.Empty, "") : new MafftRunResult(MafftEngine.SingleSequence(seqs[0], o), "") { InputIndex = new[] { 0 } };
                int chainExit;
                try
                {
                    (progress, chainExit) = MafftEngine.ShortInputChain(o, seqs, seedReplaceuLog, cycletbfast ?? 1);
                }
                catch (MafftCrashException crash)
                {
                    return Killed(crash, cycletbfast, memsavetree);
                }

                if (chainExit != 0)
                {
                    ProgPrograms(progress, cycletbfast);
                    return chainExit;
                }
                shortInput = true;
                if (o.CoreOut)
                {
                    // setcore refuses fewer than two sequences on the terminal and writes nothing; its exit status is not looked at, so the output is empty
                    var core = new MafftRun(MafftGlobals.ParseSetcore(MafftScript.SetcoreArguments(o)));
                    core.SetCore(seqs.ToArray(), Array.Empty<string>(), null);
                    res = new MafftRunResult(MultipleAlignmentResult.Empty, "") { InputIndex = Array.Empty<int>(), CoreNames = Array.Empty<string>(), TerminalText = core.Log.ToString() };
                }
            }
            else
            {
                try
                {
                    res = MafftEngine.AlignMany(seqs, o, epilogue: false);
                }
                catch (MafftProgramFailureException f)
                {
                    if (f is MafftCrashException crash)
                        return Killed(crash, cycletbfast, memsavetree);
                    ProgPrograms(f.Text[..^f.ShellText.Length], cycletbfast);
                    Err(f.ShellText);
                    return f.ExitCode;
                }
                catch (ArgumentException e)
                {
                    throw new NotSupportedException("The input cannot be passed to the ported programs: " + e.Message, e);
                }
                progress = res.StandardError;
            }
            ProgPrograms(progress, cycletbfast);
            if (res.TerminalText.Length > 0)
                Err(res.TerminalText); // the standard error of setcore is not redirected to the progress file
            if (_anysymbol && !_coreout && (res.NotUsedFile != null || res.InputIndex.Length == 0) && res.InputIndex.Length != recs.Count)
            {
                // restoreu: the alignment file holds the picked sequences only
                Err("ERROR!!\nIn input file,\nnjob = " + recs.Count.ToString(CultureInfo.InvariantCulture) + "\nbut in alignment file,\nnjob = " + res.InputIndex.Length.ToString(CultureInfo.InvariantCulture) + "\n");
                return 1;
            }
            string before = _partdist == "fasta" && _distance == "parttree" || _distance == "fasta" ? "Pairwise alignments were computed by FASTA\n(Pearson & Lipman, 1988, PNAS 85:2444-2448)\n" : "";
            if (_distance == "blast")
                before = MafftScript.BlastNote;
            if (_distance is "last" or "lastmulti")
                before = MafftScript.LastNote;
            before += ExternalAlignerNote();
            if (_mccaskill)
                before = MafftScript.McCaskillNote + before;
            else if (_contrafold)
                before = MafftScript.ContrafoldNote + before;
            Prog(MafftScript.EpilogueText(strategy, explanation, performance, before, MafftScript.GenafNoteText(_distance is "localgenaf" or "globalgenaf", _oldgenafparam)));
            if ((shortInput || res.NoOrderFile) && _outorder == "aligned")
            {
                // f2cl -r $TMPFILE/order: the programs of no or one sequence, and a run that only writes the distance matrix, leave no file "order"; f2cl stops with status 1 (its message goes to /dev/null) and the script exits.
                // After --sparsepickup it is killed instead, and the shell says so.
                if (_outputfile != "")
                    _outFiles[_outputfile] = "";
                if (res.ReorderCrash)
                    Err(F2clSegmentationFault(_outputfile != ""));
                return 1;
            }

            // the output (the file pre, then f2cl for the other formats)
            var rows = res.Alignment.AlignedSequences.ToList();
            var index = res.InputIndex.Length == rows.Count ? res.InputIndex : Enumerable.Range(0, rows.Count).ToArray();
            string TitleOf(int k) => res.ChangedNames?[k] is { } changed ? changed[1..] : shown[k];
            var outNames = index.Select(k => _anysymbol ? RemovePrefix(TitleOf(k)) : TitleOf(k)).ToList();
            bool coreRaw = res.CoreNames != null && _outorder != "aligned" && _outputformat != "clustal" && _outputformat != "phylip";
            if (res.CoreNames != null)
                outNames = res.CoreNames.Select(nm => coreRaw ? nm : Truncate(nm, MafftProgramIo.NameLimit)).ToList(); // setcore writes the names as it read them: with the '=' of the programs and the prefix of replaceu; f2cl cuts them at 254 characters with the '='.
            if (res.GroupLabels is { } labels)
            {
                // splittbfast: sprintf( tmpname, "Group-%d %s", ... ), tmpname[B-1] = 0, then restoreu removes the prefix of replaceu
                for (int k = 0; k < outNames.Count; k++)
                {
                    outNames[k] = RemovePrefix(Truncate(labels[k] + " " + TitleOf(index[k]), MafftProgramIo.NameLimit + 1));
                }
            }

            bool nuc = MafftEngine.GuessNucleotide(rows.Select(r => r.Replace("-", "", StringComparison.Ordinal)).ToList(), new MafftOptions());
            if (_originalseqonly)
            {
                // f2cl -d: the templates (">DASH|...") are dropped and the columns that only gaps remain in are removed from the other rows (constants() of f2cl looked at all rows)
                (outNames, rows) = MafftProgramIo.DropTemplates(outNames, rows, _outputformat is "clustal" or "phylip");
            }
            if (_namelength == null && _outputformat == "clustal")
            {
                // f2cl -n -c strategy: -n takes "-c", the words that are left stop f2cl (its message goes to /dev/null) and the script exits; the redirection has made the output file
                if (_outputfile != "")
                    _outFiles[_outputfile] = "";
                return 1;
            }

            if (_outputformat == "clustal")
                pre = MafftProgramIo.Clustal(strategy, outNames, rows, Atoi(_namelength ?? -1), nuc, _f2clext == "-E", res.MarkRows);
            else if (_namelength == null && (_outputformat == "phylip" || _outorder == "aligned"))
                pre = MafftProgramIo.Clustal(null, outNames, rows, 0, nuc); // f2cl -n -y / -n -f -r order: -n takes the next option (atoi: 0) and the format stays the default one
            else if (_outputformat == "phylip")
                pre = MafftProgramIo.Phylip(outNames, rows, Atoi(_namelength ?? -1));
            else if (coreRaw)
                pre = string.Concat(outNames.Select((nm, k) => ">" + nm + "\n" + rows[k] + "\n")); // cat of the file written by setcore: one line per sequence
            else
                pre = (_outorder == "aligned" ? "" : res.OutputPrefix) + MafftProgramIo.Fasta(outNames, rows);
            if (_outputfile == "")
                _stdout.Append(pre);
            else
                _outFiles[_outputfile] = pre;
            // the files the script copies after the output (lines 2792 - 2815), in its order: the messages of cp and of the test of $npickup come in this order
            if (_treeout)
                CopyOfTemporaryFile(res.TreeFile, "infile.tree", _infilename + ".tree");
            if (!string.IsNullOrEmpty(res.GuideTreeCopy))
                _outFiles["GuideTree"] = res.GuideTreeCopy;
            if (_distout)
                CopyOfTemporaryFile(res.DistanceFile, "hat2", _infilename + ".hat2");
            if (PickupTest(ShellWords(_npickup)))
                CopyOfTemporaryFile(res.NotUsedFile, "notused", _infilename + ".notused");
            if (!string.IsNullOrEmpty(res.MapFile))
                _outFiles[_mapoutfile == "/dev/null" ? _addfile + ".map" : _mapoutfile] = res.MapFile;
            return 0;
        }
    }
}
