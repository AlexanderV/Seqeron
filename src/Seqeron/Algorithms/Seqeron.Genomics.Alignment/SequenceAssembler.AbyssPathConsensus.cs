using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// Port of ABySS <c>PathConsensus</c> (<c>MergePaths/PathConsensus.cpp</c>, <c>Graph/ConstrainedSearch.h</c>, <c>Align/alignGlobal.cc</c>, <c>Common/ContigProperties.h</c>, 2.3.7; R23a, F2143): every gap
/// <c>A+ nN B+</c> of a path is filled by the paths of the contig graph that connect A to B within about <c>n</c> bases; when several paths exist the sequences between the common prefix and suffix are
/// aligned (Needleman-Wunsch with an affine gap penalty) and, if similar enough, replaced by a consensus contig.
/// </summary>
public static partial class SequenceAssembler
{
    #region ABySS PathConsensus (R23a, F2143)

    /// <summary>Options of <see cref="AbyssPathConsensus"/> (<c>PathConsensus</c> command line).</summary>
    /// <param name="K"><c>-k</c> (required).</param>
    /// <param name="DistanceError"><c>-d</c>: acceptable error of a distance estimate (default 6 bp): the constrained search continues this far beyond the gap size.</param>
    /// <param name="Branches"><c>-a</c>: maximum number of sequences to align (default 4); a gap with more paths is not resolved.</param>
    /// <param name="Identity"><c>-p</c>: minimum identity (default 0.9).</param>
    /// <param name="WriteGraph"><c>-g FILE</c>: also return the contig adjacency graph with the new consensus contigs (ADJ format).</param>
    public sealed record AbyssPathConsensusOptions(int K, int DistanceError = 6, int Branches = 4, float Identity = 0.9f, bool WriteGraph = false);

    /// <summary>Output of <see cref="AbyssPathConsensus"/>.</summary>
    /// <param name="OutPath">The <c>-o</c> file: the names of the contigs seen in a consensus and not used otherwise, then the paths with the resolved gaps.</param>
    /// <param name="ConsensusFasta">The <c>-s</c> file: the consensus contigs (<c>&gt;name length coverage path;path...</c>).</param>
    /// <param name="Stderr">Standard error: warnings, then the six counters (<c>Ambiguous paths</c>, <c>Merged</c>, <c>No paths</c>, <c>Too many paths</c>, <c>Too complex</c>, <c>Dissimilar</c>).</param>
    /// <param name="GraphAdj">The <c>-g</c> graph (empty unless requested).</param>
    public sealed record AbyssPathConsensusResult(string OutPath, string ConsensusFasta, string Stderr, string GraphAdj);

    /// <summary>
    /// Runs <c>PathConsensus -k K [-d D] [-a A] [-p P] -s CONSENSUS.fa -o OUT.path [-g GRAPH.adj] FASTA ADJ PATH</c>. The contigs of <paramref name="fastaText"/> must be in the order of the vertex lines of
    /// <paramref name="adjText"/>. The real binary aborts on invalid input (an unknown contig name, a path that is not a walk of the graph, ...); those cases throw.
    /// </summary>
    public static AbyssPathConsensusResult AbyssPathConsensus(string fastaText, string adjText, string pathText, AbyssPathConsensusOptions options)
    {
        ArgumentNullException.ThrowIfNull(fastaText);
        ArgumentNullException.ThrowIfNull(adjText);
        ArgumentNullException.ThrowIfNull(pathText);
        ArgumentNullException.ThrowIfNull(options);
        if (options.K < 1) throw new ArgumentException("options: K (-k) must be at least 1.", nameof(options));
        if (options.DistanceError < 0) throw new ArgumentException("options: DistanceError (-d) must not be negative.", nameof(options));
        if (options.Branches < 0) throw new ArgumentException("options: Branches (-a) must not be negative.", nameof(options));
        return new PcRun(options).Run(fastaText, adjText, pathText);
    }

    private sealed class PcRun
    {
        private readonly AbyssPathConsensusOptions _opt;
        private readonly int _k;
        private PoGraph _g = null!;
        private readonly List<string> _names = [];
        private readonly List<string> _contigs = [];
        private readonly StringBuilder _stderr = new(), _fasta = new();
        private uint _nextName;
        private int _numMerged, _numNoSolutions, _numTooMany, _tooComplex, _notMerged;
        private readonly List<NewVertex> _newVertices = [];

        private sealed record NewVertex(int T, int U, int V, uint Length, uint Coverage, int Dtu, int Duv);

        public PcRun(AbyssPathConsensusOptions opt)
        {
            _opt = opt;
            _k = opt.K;
        }

        private static InvalidOperationException Assertion(string what) => new($"PathConsensus assertion failed: {what}");

        private string NodeName(int node)
        {
            if (node < 0) return $"{-node}N";
            return _names[node / 2] + (((node & 1) == 1) ? "-" : "+");
        }

        private string PathName(IEnumerable<int> path) => string.Join(' ', path.Select(NodeName));

        private int ParseNode(string t)
        {
            char c = t[^1];
            string name = t[..^1];
            if (name.Length == 0) throw new ArgumentException($"invalid path node '{t}'.");
            if (c == 'N')
            {
                if (!uint.TryParse(name, NumberStyles.None, CultureInfo.InvariantCulture, out uint n) || n == 0) throw Assertion("n > 0");
                return -(int)n;
            }

            if (c is not ('+' or '-')) throw Assertion("c == '+' || c == '-' || c == 'N'");
            int id = _names.IndexOf(name);
            if (id < 0) throw new ArgumentException($"error: unexpected ID: `{name}'");
            return 2 * id + (c == '-' ? 1 : 0);
        }

        public AbyssPathConsensusResult Run(string fastaText, string adjText, string pathText)
        {
            _g = PoGraph.ReadAdj(adjText, _k);
            _names.AddRange(_g.ContigNames);
            ReadContigs(fastaText);

            // readPaths
            var ids = new List<string>();
            var paths = new List<List<int>>();
            var isAmb = new List<bool>();
            var ambPaths = new SortedDictionary<(int Source, int Dest, int Dist), List<int>>(Comparer<(int Source, int Dest, int Dist)>.Create(CompareConstraint));
            foreach (string raw in pathText.Split('\n'))
            {
                var tok = raw.Split([' ', '\t', '\r'], StringSplitOptions.RemoveEmptyEntries);
                if (tok.Length == 0) continue;
                var path = tok.Skip(1).Select(ParseNode).ToList();
                paths.Add(path);
                ids.Add(tok[0]);
                isAmb.Add(false);
                if (path.Count <= 2) continue;
                for (int i = 2; i < path.Count; i++)
                {
                    int t = path[i - 2], u = path[i - 1], v = path[i];
                    if (u >= 0) continue;
                    if (t < 0 || v < 0) throw Assertion("!t.ambiguous() && !v.ambiguous()");
                    ambPaths.TryAdd((t, v, -u), []);
                    isAmb[^1] = true;
                }
            }

            int numAmbPaths = ambPaths.Count;
            if (ids.Count > 0) SetNextContigName(ids[^1]);
            var seen = new bool[_contigs.Count];

            foreach (var key in ambPaths.Keys.ToList()) ambPaths[key] = FillGap(key, seen);

            // Unmark contigs that are used in a path.
            foreach (var p in ambPaths.Values) MarkSeen(seen, p, false);
            foreach (var p in paths) MarkSeen(seen, p, false);

            var outText = new StringBuilder();
            for (int id = 0; id < _contigs.Count; id++)
                if (seen[id]) outText.Append(_names[id]).Append('\n');
            for (int i = 0; i < paths.Count; i++)
            {
                var path = paths[i];
                if (!isAmb[i])
                {
                    outText.Append(ids[i]).Append('\t').Append(PathName(path)).Append('\n');
                    continue;
                }

                if (path.Count <= 2) throw Assertion("path->size() > 2");
                var cur = new List<int> { path[0] };
                for (int prev = 0, it = 1, next = 2; it < path.Count; prev++, it++, next++)
                {
                    if (path[it] >= 0)
                    {
                        cur.Add(path[it]);
                        continue;
                    }

                    if (next == path.Count) throw Assertion("next != path->end()");
                    var solution = ambPaths[(path[prev], path[next], -path[it])];
                    if (solution.Count > 0)
                    {
                        if (solution.Count <= 1) throw Assertion("solution.size() > 1");
                        cur.AddRange(solution.Skip(1).Take(solution.Count - 2));
                    }
                    else cur.Add(path[it]);
                }

                outText.Append(ids[i]).Append('\t').Append(PathName(cur)).Append('\n');
            }

            _stderr.Append("Ambiguous paths: ").Append(numAmbPaths).Append('\n')
                .Append("Merged:          ").Append(_numMerged).Append('\n')
                .Append("No paths:        ").Append(_numNoSolutions).Append('\n')
                .Append("Too many paths:  ").Append(_numTooMany).Append('\n')
                .Append("Too complex:     ").Append(_tooComplex).Append('\n')
                .Append("Dissimilar:      ").Append(_notMerged).Append('\n');

            string graph = "";
            if (_opt.WriteGraph)
            {
                foreach (var nv in _newVertices)
                {
                    int u = _g.AddVertex(_names[nv.U / 2], nv.Length, nv.Coverage);
                    if (u != nv.U) throw Assertion("u == it->u");
                    _g.AddEdge(nv.T, nv.U, nv.Dtu);
                    _g.AddEdge(nv.U, nv.V, nv.Duv);
                }

                graph = _g.WriteAdj();
            }

            return new AbyssPathConsensusResult(outText.ToString(), _fasta.ToString(), _stderr.ToString(), graph);
        }

        private static int CompareConstraint((int Source, int Dest, int Dist) a, (int Source, int Dest, int Dist) b)
        {
            if (a.Source != b.Source) return a.Source < b.Source ? -1 : 1;
            if (a.Dest != b.Dest) return a.Dest < b.Dest ? -1 : 1;
            return a.Dist.CompareTo(b.Dist);
        }

        private void ReadContigs(string fastaText)
        {
            string? name = null;
            var seq = new StringBuilder();
            void Flush()
            {
                if (name == null) return;
                int id = _names.IndexOf(name);
                if (id < 0) throw new ArgumentException($"error: unexpected ID: `{name}'");
                if (_contigs.Count != id) throw Assertion("contigs.size() == get(g_contigNames, rec.id)");
                _contigs.Add(seq.ToString());
                seq.Clear();
            }

            foreach (string raw in fastaText.Split('\n'))
            {
                string line = raw.TrimEnd('\r');
                if (line.StartsWith('>'))
                {
                    Flush();
                    name = line[1..].Split([' ', '\t'], 2)[0];
                }
                else if (name != null) seq.Append(line.Trim());
            }

            Flush();
            if (_contigs.Count == 0) throw Assertion("!contigs.empty()");
        }

        private void SetNextContigName(string s)
        {
            _nextName = uint.TryParse(s, NumberStyles.None, CultureInfo.InvariantCulture, out uint v) ? v + 1 : 0;
        }

        private string CreateContigName()
        {
            if (_nextName == 0)
            {
                uint max = 0;
                foreach (string n in _names)
                    if (uint.TryParse(n, NumberStyles.None, CultureInfo.InvariantCulture, out uint v) && v > max) max = v;
                _nextName = _names.Count == 0 ? 0 : 1 + max;
            }

            return (_nextName++).ToString(CultureInfo.InvariantCulture);
        }

        private string GetSequence(int node)
        {
            if (node < 0)
            {
                string s = new('N', -node);
                if (s.Length < _k) s = s.ToLowerInvariant();
                return new string('N', _k - 1) + s;
            }

            string seq = _contigs[node / 2];
            return (node & 1) == 1 ? ReverseComplementKeepCase(seq) : seq;
        }

        private static void MarkSeen(bool[] seen, List<int> path, bool flag)
        {
            foreach (int n in path)
                if (n >= 0 && n / 2 < seen.Length) seen[n / 2] = flag;
        }


        #region gap filling

        private List<int> FillGap((int Source, int Dest, int Dist) ap, bool[] seen)
        {
            var solutions = ConstrainedSearch(_g, ap.Source, [(ap.Dest, ap.Dist + _opt.DistanceError)], out uint cost);
            bool tooComplex = cost >= AbyssMaxCost;
            foreach (var s in solutions) s.Insert(0, ap.Source);

            var consensus = new List<int>();
            bool tooMany = solutions.Count > _opt.Branches;
            if (tooComplex) _tooComplex++;
            else if (tooMany) _numTooMany++;
            else if (solutions.Count == 0) _numNoSolutions++;
            else if (solutions.Count == 1)
            {
                consensus = solutions[0];
                _numMerged++;
            }
            else
            {
                consensus = AlignSolutions(solutions);
                if (consensus.Count > 0)
                {
                    _numMerged++;
                    foreach (var s in solutions) MarkSeen(seen, s, true);
                }
                else _notMerged++;
            }

            return consensus;
        }

        private List<int> AlignSolutions(List<List<int>> solutions) => solutions.Count == 2 ? AlignPair(solutions) : AlignMulti(solutions);

        private int GetDistance(int u, int v) => _g.EdgeDistance(u, v);

        private (uint Length, uint Coverage) PathProperties(IReadOnlyList<int> path) => _g.AddProp(path, 0, path.Count);

        private int OutputNewContig(List<List<int>> solutions, int longestPrefix, int longestSuffix, string seq, uint coverage)
        {
            if (solutions.Count == 0 || longestPrefix <= 0 || longestSuffix <= 0) throw Assertion("outputNewContig preconditions");
            int numContigs = _g.NumVertices / 2;
            int u = 2 * (numContigs + _newVertices.Count);
            string name = CreateContigName();
            while (_names.Count <= u / 2) _names.Add("");
            _names[u / 2] = name;
            _fasta.Append('>').Append(name).Append(' ').Append(seq.Length).Append(' ').Append(coverage).Append(' ');
            int dtu = int.MaxValue, duv = int.MaxValue;
            for (int si = 0; si < solutions.Count; si++)
            {
                if (si > 0) _fasta.Append(';');
                var path = solutions[si];
                int first = longestPrefix, last = path.Count - longestSuffix;
                if (first > last) throw Assertion("first <= last");
                if (first < last)
                {
                    _fasta.Append(NodeName(path[first]));
                    for (int i = first + 1; i < last; i++) _fasta.Append(',').Append(NodeName(path[i]));
                    dtu = Math.Min(dtu, GetDistance(path[first - 1], path[first]));
                    duv = Math.Min(duv, GetDistance(path[last - 1], path[last]));
                }
                else _fasta.Append('*');
            }

            _fasta.Append('\n').Append(seq).Append('\n');
            if (dtu == int.MaxValue || duv == int.MaxValue) throw Assertion("dtu < INT_MAX && duv < INT_MAX");
            _newVertices.Add(new NewVertex(solutions[0][longestPrefix - 1], u, solutions[0][solutions[0].Count - longestSuffix], (uint)seq.Length, coverage, dtu, duv));
            return u;
        }

        /// <summary><c>createConsensus</c> of PathConsensus.cpp: an empty string when a column conflicts (no ambiguity codes are merged).</summary>
        private static string PcCreateConsensus(string a, string b)
        {
            if (a.Length != b.Length) throw Assertion("a.length() == b.length()");
            if (a == b) return a;
            var s = new StringBuilder(a.Length);
            for (int i = 0; i < a.Length; i++)
            {
                bool mask = char.IsAsciiLetterLower(a[i]) || char.IsAsciiLetterLower(b[i]);
                char ca = char.ToUpperInvariant(a[i]), cb = char.ToUpperInvariant(b[i]);
                char c;
                if (ca == cb) c = ca;
                else if (ca == 'N') c = cb;
                else if (cb == 'N') c = ca;
                else return "";
                s.Append(mask ? char.ToLowerInvariant(c) : c);
            }

            return s.ToString();
        }

        private void MergeContigs(int overlap, StringBuilder seq, string s, int node, List<int> path)
        {
            if (s.Length < overlap) throw Assertion("s.length() >= overlap");
            string bo = s[..overlap];
            string ao, o;
            do
            {
                if (seq.Length < overlap) throw Assertion("seq.length() >= overlap");
                ao = seq.ToString(seq.Length - overlap, overlap);
                o = PcCreateConsensus(ao, bo);
            }
            while (o.Length == 0 && Chomp(seq, 'n'));
            if (o.Length == 0)
            {
                _stderr.Append("warning: the head of ").Append(NodeName(node)).Append(" does not match the tail of the previous contig\n")
                    .Append(ao).Append('\n').Append(bo).Append('\n').Append(PathName(path)).Append('\n');
                seq.Append('n').Append(s);
            }
            else
            {
                seq.Length -= overlap;
                seq.Append(o).Append(s, overlap, s.Length - overlap);
            }
        }

        private static bool Chomp(StringBuilder s, char c)
        {
            if (s.Length > 0 && s[^1] == c)
            {
                s.Length--;
                return true;
            }

            return false;
        }

        private string MergePath(List<int> path)
        {
            var seq = new StringBuilder();
            for (int i = 0; i < path.Count; i++)
            {
                if (seq.Length == 0) seq.Append(GetSequence(path[i]));
                else
                {
                    int d = GetDistance(path[i - 1], path[i]);
                    if (d >= 0) throw Assertion("d < 0");
                    MergeContigs(-d, seq, GetSequence(path[i]), path[i], path);
                }
            }

            return seq.ToString();
        }

        private List<int> AlignPair(List<List<int>> solutions)
        {
            var s0 = solutions[0];
            var s1 = solutions[1];
            if (s0.Count <= 1 || s1.Count <= 1 || s0[0] != s1[0] || s0[^1] != s1[^1]) throw Assertion("alignPair preconditions");
            var fstSol = s0.Skip(1).Take(s0.Count - 2).ToList();
            var sndSol = s1.Skip(1).Take(s1.Count - 2).ToList();
            if (fstSol.Count == 0 || sndSol.Count == 0)
            {
                // This entire sequence may be deleted.
                var sol = fstSol.Count == 0 ? sndSol : fstSol;
                if (sol.Count == 0) throw Assertion("!sol.empty()");
                string consensus = MergePath(sol);
                if (consensus.Length <= _k - 1) throw Assertion("consensus.size() > opt::k - 1");
                consensus = consensus[..(_k - 1)] + consensus[(_k - 1)..].ToLowerInvariant();
                float identity0 = (float)(_k - 1) / consensus.Length;
                if (identity0 < _opt.Identity) return [];
                uint cov = PathProperties(sol).Coverage;
                int u0 = OutputNewContig(solutions, 1, 1, consensus, cov);
                return [s0[0], u0, s0[^1]];
            }

            string fstPathContig = MergePath(fstSol);
            string sndPathContig = MergePath(sndSol);
            if (fstPathContig == sndPathContig)
            {
                // These two paths have identical sequence.
                if (fstSol.Count == sndSol.Count)
                {
                    // A perfect match must be caused by palindrome.
                    int m = 0;
                    while (m < fstSol.Count && fstSol[m] == sndSol[m]) m++;
                    if (m == fstSol.Count) throw Assertion("it.first != fstSol.end()");
                    if (fstSol[m] != (sndSol[m] ^ 1)) throw Assertion("*it.first == complement(*it.second)");
                    for (int i = m + 1; i < fstSol.Count; i++)
                        if (fstSol[i] != sndSol[i]) throw Assertion("equal(it.first + 1, ...)");
                    return solutions[0];
                }

                _stderr.Append("PathConsensus: warning: Two paths have identical sequence, which may be caused by a transitive edge in the overlap graph.\n")
                    .Append('\t').Append(PathName(fstSol)).Append('\n').Append('\t').Append(PathName(sndSol)).Append('\n');
                return solutions[fstSol.Count > sndSol.Count ? 0 : 1];
            }

            int minLength = Math.Min(fstPathContig.Length, sndPathContig.Length);
            int maxLength = Math.Max(fstPathContig.Length, sndPathContig.Length);
            float lengthRatio = (float)minLength / maxLength;
            if (lengthRatio < _opt.Identity) return [];

            uint match = AbyssAlignGlobal(fstPathContig, sndPathContig, out string alignConsensus);
            float identity = (float)match / alignConsensus.Length;
            if (identity < _opt.Identity) return [];

            uint coverage = PathProperties(fstSol).Coverage + PathProperties(sndSol).Coverage;
            int u = OutputNewContig(solutions, 1, 1, alignConsensus, coverage);
            return [s0[0], u, s0[^1]];
        }

        private List<int> AlignMulti(List<List<int>> solutions)
        {
            var firstSol = solutions[0];
            int minLen = firstSol.Count;
            foreach (var s in solutions.Skip(1)) minLen = Math.Min(minLen, s.Count);

            // Find the longest prefix.
            var vppath = new List<int>();
            int longestPrefix;
            bool commonPrefix = true;
            for (longestPrefix = 0; longestPrefix < minLen; longestPrefix++)
            {
                int common = firstSol[longestPrefix];
                foreach (var s in solutions)
                {
                    if (s[longestPrefix] != common)
                    {
                        commonPrefix = false;
                        break;
                    }
                }

                if (!commonPrefix) break;
                vppath.Add(common);
            }

            // Find the longest suffix.
            var vspath = new List<int>();
            int longestSuffix;
            bool commonSuffix = true;
            for (longestSuffix = 0; longestSuffix < minLen - longestPrefix; longestSuffix++)
            {
                int common = firstSol[firstSol.Count - longestSuffix - 1];
                foreach (var s in solutions)
                {
                    if (s[s.Count - longestSuffix - 1] != common)
                    {
                        commonSuffix = false;
                        break;
                    }
                }

                if (!commonSuffix) break;
                vspath.Add(common);
            }

            vspath.Reverse();
            if (longestPrefix <= 0 || longestSuffix <= 0) throw Assertion("longestPrefix > 0 && longestSuffix > 0");

            var ambSeqs = new List<string>();
            uint coverage = 0;
            foreach (var s in solutions)
            {
                if (longestPrefix + longestSuffix > s.Count) throw Assertion("longestPrefix + longestSuffix <= solIter->size()");
                var path = s.Skip(longestPrefix).Take(s.Count - longestSuffix - longestPrefix).ToList();
                if (path.Count > 0)
                {
                    ambSeqs.Add(MergePath(path));
                    coverage += PathProperties(path).Coverage;
                }
                else
                {
                    // The prefix and suffix paths overlap by k-1 bp.
                    string sq = GetSequence(solutions[0][longestPrefix - 1]);
                    ambSeqs.Add(sq[(sq.Length - _k + 1)..]);
                }
            }

            int minLength = ambSeqs.Min(x => x.Length), maxLength = ambSeqs.Max(x => x.Length);
            float lengthRatio = (float)minLength / maxLength;
            if (lengthRatio < _opt.Identity) return [];

            // align(amb_seqs, alignment) of alignGlobal.h (more than two sequences here): progressive pairwise alignment, the match count is always 0
            var (matches, _, consensus) = AbyssAlignSeqs(ambSeqs);
            float identity = (float)matches / consensus.Length;
            if (identity < _opt.Identity) return [];

            if (identity == 1)
            {
                // A perfect match must be caused by two palindromes.
                return solutions[0];
            }

            int u = OutputNewContig(solutions, longestPrefix, longestSuffix, consensus, coverage);
            var result = new List<int>(vppath) { u };
            result.AddRange(vspath);
            return result;
        }

        #endregion

    }

    #region alignGlobal

    /// <summary><c>align(seqs, alignment)</c> of <c>Align/alignGlobal.h</c>: the matches and the consensus size of two sequences (pairwise) or of more (progressive alignment; the match count is <c>min(0, ...)</c>, i.e. always 0).</summary>
    private static (uint Matches, int ConsensusSize, string Consensus) AbyssAlignSeqs(IReadOnlyList<string> seqs)
    {
        if (seqs.Count < 2) throw new InvalidOperationException("align assertion failed: seqs.size() > 1");
        if (seqs.Count == 2)
        {
            uint m = AbyssAlignGlobal(seqs[0], seqs[1], out string c2);
            return (m, c2.Length, c2);
        }

        uint matches = 0;
        string alignment = seqs[0];
        for (int j = 0; j < seqs.Count - 1; j++)
        {
            matches = Math.Min(matches, AbyssAlignGlobal(alignment, seqs[j + 1], out string cons));
            alignment = cons;
        }

        return (matches, alignment.Length, alignment);
    }

    private const int NwMatch = 5, NwMismatch = -4, NwGapOpen = -12, NwGapExtend = -4;

    private static int AbyssNwScore(char a, char b, out char c)
    {
        if (a == b)
        {
            c = a;
            return NwMatch;
        }

        c = AbyssAmbiguityOr(a, b);
        return c == a || c == b ? NwMatch : NwMismatch;
    }

    /// <summary><c>alignGlobal</c>: Needleman-Wunsch with Gotoh's affine gap penalty; returns the number of matches and the consensus (lower case where one sequence has a gap).</summary>
    private static uint AbyssAlignGlobal(string seqA, string seqB, out string consensus)
    {
        int lenA = seqA.Length, lenB = seqB.Length;
        var f = new int[lenA + 1, lenB + 1];
        var g = new int[lenA + 1, lenB + 1];
        var h = new int[lenA + 1, lenB + 1];
        for (int i = 0; i <= lenA; i++)
        {
            f[i, 0] = g[i, 0] = i == 0 ? 0 : NwGapOpen + NwGapExtend * (i - 1);
            h[i, 0] = int.MinValue / 2;
        }

        for (int j = 0; j <= lenB; j++)
        {
            f[0, j] = h[0, j] = j == 0 ? 0 : NwGapOpen + NwGapExtend * (j - 1);
            g[0, j] = int.MinValue / 2;
        }

        for (int i = 1; i <= lenA; i++)
            for (int j = 1; j <= lenB; j++)
            {
                g[i, j] = Math.Max(f[i - 1, j] + NwGapOpen, g[i - 1, j] + NwGapExtend);
                h[i, j] = Math.Max(f[i, j - 1] + NwGapOpen, h[i, j - 1] + NwGapExtend);
                f[i, j] = Math.Max(f[i - 1, j - 1] + AbyssNwScore(seqA[i - 1], seqB[j - 1], out _), Math.Max(g[i, j], h[i, j]));
            }

        var cons = new StringBuilder();
        uint matches = 0;
        int x = lenA, y = lenB;
        while (x > 0 && y > 0)
        {
            int fij = f[x, y];
            char a = seqA[x - 1], b = seqB[y - 1];
            int s = AbyssNwScore(a, b, out char c);
            if (fij == f[x - 1, y - 1] + s)
            {
                cons.Append(c);
                if (s == NwMatch) matches++;
                x--;
                y--;
            }
            else if (fij == f[x - 1, y] + NwGapOpen || fij == g[x - 1, y] + NwGapExtend)
            {
                while (g[x, y] == g[x - 1, y] + NwGapExtend)
                {
                    cons.Append(char.ToLowerInvariant(seqA[x - 1]));
                    x--;
                    if (x <= 0) throw new InvalidOperationException("alignGlobal assertion failed: " + "i > 0");
                }

                if (g[x, y] != f[x - 1, y] + NwGapOpen) throw new InvalidOperationException("alignGlobal assertion failed: " + "g[i][j] == f[i-1][j] + GAP_OPEN");
                cons.Append(char.ToLowerInvariant(seqA[x - 1]));
                x--;
            }
            else if (fij == f[x, y - 1] + NwGapOpen || fij == h[x, y - 1] + NwGapExtend)
            {
                while (h[x, y] == h[x, y - 1] + NwGapExtend)
                {
                    cons.Append(char.ToLowerInvariant(seqB[y - 1]));
                    y--;
                    if (y <= 0) throw new InvalidOperationException("alignGlobal assertion failed: " + "j > 0");
                }

                if (h[x, y] != f[x, y - 1] + NwGapOpen) throw new InvalidOperationException("alignGlobal assertion failed: " + "h[i][j] == f[i][j-1] + GAP_OPEN");
                cons.Append(char.ToLowerInvariant(seqB[y - 1]));
                y--;
            }
            else throw new InvalidOperationException("alignGlobal assertion failed: " + "backtrack");
        }

        while (x > 0) cons.Append(char.ToLowerInvariant(seqA[--x]));
        while (y > 0) cons.Append(char.ToLowerInvariant(seqB[--y]));
        var arr = cons.ToString().ToCharArray();
        Array.Reverse(arr);
        consensus = new string(arr);
        return matches;
    }

    #endregion

    #endregion
}
