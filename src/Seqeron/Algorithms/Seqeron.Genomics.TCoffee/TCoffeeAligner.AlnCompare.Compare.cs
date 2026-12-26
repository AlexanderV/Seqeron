// SPDX-License-Identifier: GPL-2.0-or-later
// Derived from T-Coffee 13.41 (https://github.com/cbcrg/tcoffee), Copyright (C) Centre National de la Recherche Scientifique (CNRS), Cedric Notredame; GPL-2.0-or-later. ProbCons 1.12 (public domain) is hosted here too.
// Part of Seqeron.Genomics.TCoffee, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Globalization;
using System.Text;

using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.TCoffee;

// =====================================================================================================================
// The alignment comparison of `aln_compare` (util_lib/aln_compare.c): trim_aln_seq, the constraint lists of the two
// alignments, the sp / column / tc modes, structure categories, the similarity table, the result tables and the writers of
// -output_aln.
// =====================================================================================================================
public static partial class TCoffeeAligner
{
    private const string TcCmpSpace = "   ";

    private readonly record struct TcCmpPair(int S1, int R1, int S2, int R2);

    private sealed class TcCmpCategory
    {
        public required string Name { get; init; }
        public required string[] Patterns { get; init; }
    }

    // `parse_category_list`
    private static List<TcCmpCategory> TcCmpCategories(string list)
    {
        var categories = new List<TcCmpCategory>();
        foreach (var item in list.Split(';', StringSplitOptions.RemoveEmptyEntries))
        {
            var halves = item.Split('=', StringSplitOptions.RemoveEmptyEntries);
            if (halves.Length == 0) throw new TCoffeeProgramStopException("ERROR: empty category in " + list);
            var patterns = new List<string>();
            foreach (var p in halves[0].Split(new[] { '[', ']', '+' }, StringSplitOptions.RemoveEmptyEntries))
                patterns.Add(p == "#" && patterns.Count > 0 ? patterns[^1] : p);
            if (patterns.Count == 0) throw new TCoffeeProgramStopException("ERROR: category without a pattern in " + list);
            categories.Add(new TcCmpCategory { Name = halves.Length > 1 ? halves[1] : "(null)", Patterns = patterns.ToArray() });
        }

        return categories;
    }

    /// <summary>The structure strings of the residues: per sequence and residue number one character per <c>-st</c>.</summary>
    private sealed class TcCmpStructures
    {
        private readonly char[][][] _fields;

        public TcCmpStructures(IReadOnlyList<int> rowLengths, int count)
        {
            _fields = rowLengths.Select(l => Enumerable.Range(0, l + 2).Select(_ => new char[count]).ToArray()).ToArray();
        }

        public bool Set(int sequence, int residue, int field, char value)
        {
            if (residue >= _fields[sequence].Length) return false;
            _fields[sequence][residue][field] = value;
            return true;
        }

        public bool Complete(IReadOnlyList<int> residues, int field) =>
            Enumerable.Range(0, _fields.Length).All(s => Enumerable.Range(1, residues[s]).All(r => _fields[s][r][field] != '\0'));

        public string Residue(int sequence, int residue)
        {
            if (residue >= _fields[sequence].Length) return string.Empty;
            var f = _fields[sequence][residue];
            int n = Array.IndexOf(f, '\0');
            return new string(f, 0, n < 0 ? f.Length : n);
        }
    }

    // `struc_matches_pattern`
    private static bool TcCmpMatches(string structure, string pattern)
    {
        if (pattern == "*") return true;
        var tokens = pattern.Split('.', StringSplitOptions.RemoveEmptyEntries);
        for (int b = 0; b < structure.Length; b++)
        {
            if (b >= tokens.Length) throw new TCoffeeProgramStopException("A Structure is Missing[FATAL]");
            if (tokens[b] != "*" && !tokens[b].Contains(structure[b])) return false;
            if (b + 1 >= tokens.Length && b < structure.Length - 1) throw new TCoffeeProgramStopException("A Structure is Missing[FATAL]");
        }

        return true;
    }

    // `is_in_struct_category`
    private static bool TcCmpInCategory(TcCmpStructures? structures, TcCmpCategory category, int s1, int s2, int r1, int r2)
    {
        if (structures == null) return true;
        string a = structures.Residue(s1, r1), b = structures.Residue(s2, r2);
        var p = category.Patterns;
        for (int i = 0; i < p.Length; i += 2)
        {
            string first = p[i], second = i + 1 < p.Length ? p[i + 1] : string.Empty;
            bool af = TcCmpMatches(a, first), bf = TcCmpMatches(b, first), asec = TcCmpMatches(a, second), bsec = TcCmpMatches(b, second);
            if ((af && bsec) || (asec && bf)) return true;
        }

        return false;
    }

    // `convert` / `convert2`
    private static string TcCmpConvert(string sequence, List<string> symbols)
    {
        var chars = sequence.ToCharArray();
        for (int i = 0; i < chars.Length; i++)
        {
            char c = chars[i];
            foreach (var list in symbols)
            {
                if (list.Length == 0) continue;
                char result = list[^1] == '#' ? c : list[^1];
                int hit = list.AsSpan().IndexOfAny(c, '#');
                if (hit >= 0)
                {
                    chars[i] = result;
                    break;
                }
            }
        }

        return new string(chars);
    }

    private static TcCmpAln TcCmpReorder(TcCmpAln aln, IReadOnlyList<string> names)
    {
        var index = new Dictionary<string, int>(StringComparer.Ordinal);
        for (int i = 0; i < aln.Names.Count; i++) index.TryAdd(aln.Names[i], i);
        var result = new TcCmpAln();
        foreach (var name in names)
            if (index.TryGetValue(name, out int i))
            {
                result.Names.Add(name);
                result.Rows.Add((char[])aln.Rows[i].Clone());
            }

        return result;
    }

    // `read_structure`: the structure file (sequences, "pep", or an alignment, "aln") is reordered like the first alignment, converted and laid on the residues
    private static TcCmpStructures? TcCmpReadStructures(TcCmpOptions o, TcCmpAln a, TcCmpRun run)
    {
        if (o.Structures.Count == 0) return null;
        var structures = new TcCmpStructures(a.Rows.Select(r => r.Length).ToList(), o.Structures.Count);
        for (int k = 0; k < o.Structures.Count; k++)
        {
            var (file, format, symbols) = o.Structures[k];
            if (!run.Exists(file)) throw new TCoffeeProgramStopException("ERROR: " + file + " DOES NOT EXIST[FATAL:" + TcCmpProgram + "]");
            List<(string Name, string Seq)> records;
            if (format == "aln")
            {
                var aln = TcCmpReadAlignment(run.Read(file), file);
                records = aln.Names.Select((n, i) => (n, new string(aln.Rows[i]))).ToList();
            }
            else
            {
                records = TcCmpQuickRead(run.Read(file), file);
            }

            // only the names found, in the order of the first alignment (a missing name shifts the following strings, as in the program)
            int slot = 0;
            foreach (var name in a.Names)
            {
                int i = records.FindIndex(r => r.Name == name);
                if (i < 0) continue;
                string converted = TcCmpConvert(TcCmpUngap(records[i].Seq), symbols);
                for (int r = 0; r < converted.Length; r++)
                    if (!structures.Set(slot, r + 1, k, converted[r]))
                        throw new TCoffeeProgramStopException("ERROR: the structure of " + name + " is longer than the alignment (the program writes past its array)");
                slot++;
            }

            // the fields of a second or later structure are not initialized: a residue without a character holds whatever the memory held
            if (k > 0 && !structures.Complete(a.Rows.Select(row => TcCmpUngap(row).Length).ToList(), k))
                throw new TCoffeeProgramStopException("ERROR: " + file + " does not give a character to every residue; with more than one -st the program reads uninitialized memory there");
        }

        return structures;
    }

    // the residues beyond the length of the sequence in the other alignment become '>' (get_defined_residues + thread_defined_residues_on_aln)
    private static void TcCmpMarkUndefined(TcCmpAln aln, int[] otherLengths)
    {
        for (int s = 0; s < aln.Rows.Count; s++)
        {
            int r = 0;
            var row = aln.Rows[s];
            for (int c = 0; c < row.Length; c++)
                if (!TcCmpIsGap(row[c]) && ++r > otherLengths[s])
                    row[c] = TcCmpUndefinedResidue;
        }
    }

    // `aln2constraint_list_full`: every aligned pair of residues in both directions, in the coordinates of the merged sequences
    private static TcCmpPair[] TcCmpPairs(TcCmpAln aln, List<(string Name, string Seq)> sequences, out bool reconciled)
    {
        int n = aln.Rows.Count;
        var fixedIndex = new int[n][];
        reconciled = false;
        for (int s = 0; s < n; s++)
        {
            string segment = TcCmpUngap(aln.Rows[s]), full = sequences[s].Seq;
            if (string.Equals(segment, full, StringComparison.OrdinalIgnoreCase))
            {
                fixedIndex[s] = Enumerable.Range(0, segment.Length + 1).ToArray();
                continue;
            }

            if (segment.Length == 0)
            {
                // a row without residues gives no pair; the program's alignment of the two has no column with two residues, so no residue comparison is made
                fixedIndex[s] = new int[1];
                continue;
            }

            // (the '>' written by TcCmpMarkUndefined are the program's own and do not stop it)
            TcCmpCheckScorable(new string(segment.Where(c => c != TcCmpUndefinedResidue).ToArray()), full);
            fixedIndex[s] = TcFixIndex(TcCmpForDp(segment), TcCmpForDp(full), out bool aligned);
            reconciled |= aligned;
        }

        var pairs = new HashSet<TcCmpPair>();
        for (int x = 0; x < n - 1; x++)
            for (int y = x + 1; y < n; y++)
            {
                AlignmentCancellation.ThrowIfRequested();
                char[] rowX = aln.Rows[x], rowY = aln.Rows[y];
                int rx = 0, ry = 0;
                for (int c = 0; c < rowX.Length; c++)
                {
                    bool gx = TcCmpIsGap(rowX[c]), gy = TcCmpIsGap(rowY[c]);
                    if (!gx) rx++;
                    if (!gy) ry++;
                    if (gx || gy || rowX[c] == TcCmpUndefinedResidue || rowY[c] == TcCmpUndefinedResidue) continue;
                    pairs.Add(new TcCmpPair(x, fixedIndex[x][rx], y, fixedIndex[y][ry]));
                    pairs.Add(new TcCmpPair(y, fixedIndex[y][ry], x, fixedIndex[x][rx]));
                }
            }

        var ordered = pairs.ToArray();
        Array.Sort(ordered, static (p, q) => (p.S1, p.R1, p.S2, p.R2).CompareTo((q.S1, q.R1, q.S2, q.R2)));
        return ordered;
    }

    // `aln2pos_simple`: residue numbers per column, 0 for '>', -1 for a gap
    private static int[][] TcCmpPositions(TcCmpAln aln) => aln.Rows.Select(row =>
    {
        var pos = new int[row.Length];
        int p = 0;
        for (int c = 0; c < row.Length; c++)
        {
            if (TcCmpIsGap(row[c])) pos[c] = -1;
            else
            {
                p++;
                pos[c] = row[c] == TcCmpUndefinedResidue ? 0 : p;
            }
        }

        return pos;
    }).ToArray();

    // the columns of the first alignment that the second one holds too (`compare_pos_column`)
    private static bool[] TcCmpIdenticalColumns(int[][] posA, int lengthA, int[][] posB, int lengthB)
    {
        static string? Key(int[][] pos, int column)
        {
            bool any = false;
            var key = new StringBuilder();
            foreach (var row in pos)
            {
                any |= row[column] > 0;
                key.Append(Math.Max(row[column], 0)).Append(',');
            }

            return any ? key.ToString() : null;
        }

        var columns = new HashSet<string>(StringComparer.Ordinal);
        for (int b = 0; b < lengthB; b++)
            if (Key(posB, b) is { } key)
                columns.Add(key);
        var identical = new bool[lengthA];
        for (int a = 0; a < lengthA; a++)
        {
            AlignmentCancellation.ThrowIfRequested();
            identical[a] = Key(posA, a) is { } key && columns.Contains(key);
        }

        return identical;
    }

    private static TCoffeeAlnCompareScores TcCmpAlignments(TcCmpOptions o, string al1Text, string al2Text, TcCmpRun run)
    {
        var categories = TcCmpCategories(o.CategoryList);
        var simCategories = TcCmpCategories(o.SimCategoryList);
        if (o.Al1.Length == 0 || o.Al2.Length == 0) throw new TCoffeeProgramStopException("ERROR: two alignments are needed (-al1 and -al2)");

        var readA = TcCmpReadAlignment(al1Text, o.Al1);
        var readB = TcCmpReadAlignment(al2Text, o.Al2);
        var common = readA.Names.Where(n => readB.Names.Contains(n)).ToList();
        if (common.Count == 0) throw new TCoffeeProgramStopException("ERROR: the two alignments have no sequence in common");
        var a = TcCmpReorder(readA, common);
        var b = TcCmpReorder(readB, common);
        int n = common.Count;

        var sequences = TcCmpToSequences(b);
        TcCmpMerge(TcCmpToSequences(a), o.Al1, sequences, o.Al2, run);
        var lengthA = a.Rows.Select(r => TcCmpUngap(r).Length).ToArray();
        var lengthB = b.Rows.Select(r => TcCmpUngap(r).Length).ToArray();
        TcCmpMarkUndefined(a, lengthB);
        TcCmpMarkUndefined(b, lengthA);

        var pairsA = TcCmpPairs(a, sequences, out bool singleLetters);
        var pairsB = TcCmpPairs(b, sequences, out _).ToHashSet();

        var glob = new int[n + 1];
        var pwGlob = new int[n, n];
        var correct = new bool[pairsA.Length];
        bool[] identical = Array.Empty<bool>();
        int[][] posA = Array.Empty<int[]>();
        if (o.Mode is "sp" or "column")
        {
            foreach (var p in pairsA)
            {
                glob[0]++;
                glob[p.S1 + 1]++;
                glob[p.S2 + 1]++;
                pwGlob[p.S1, p.S2]++;
                pwGlob[p.S2, p.S1]++;
            }
        }

        if (o.Mode == "sp")
        {
            for (int i = 0; i < pairsA.Length; i++) correct[i] = pairsB.Contains(pairsA[i]);
        }
        else if (o.Mode is "column" or "tc")
        {
            posA = TcCmpPositions(a);
            identical = TcCmpIdenticalColumns(posA, a.Length, TcCmpPositions(b), b.Length);
            if (o.Mode == "column")
            {
                var cache = new HashSet<(int, int)>();
                for (int c = 0; c < a.Length; c++)
                    if (identical[c])
                        for (int s = 0; s < n; s++)
                            if (posA[s][c] > 0)
                                cache.Add((s, posA[s][c]));
                // the program's table has one place per column of the first alignment; a residue numbered beyond it (a reconciled sequence longer than the alignment) is read outside the table
                if (pairsA.Any(p => p.R1 > a.Length))
                    throw new TCoffeeProgramStopException("ERROR: -compare_mode column: a reconciled sequence is longer than the first alignment; the program reads outside its table there");
                for (int i = 0; i < pairsA.Length; i++) correct[i] = cache.Contains((pairsA[i].S1, pairsA[i].R1));
            }
        }

        var structures = TcCmpReadStructures(o, a, run);
        int nc = categories.Count;
        var tot = new int[nc, n + 1];
        var pos = new int[nc, n + 1];
        var pwTot = new int[n, n, nc];
        var pwPos = new int[n, n, nc];

        void Count(int k, int s1, int s2, bool isCorrect)
        {
            tot[k, s1 + 1]++;
            tot[k, s2 + 1]++;
            pwTot[s1, s2, k]++;
            pwTot[s2, s1, k]++;
            if (!isCorrect) return;
            pwPos[s1, s2, k]++;
            pwPos[s2, s1, k]++;
            pos[k, s1 + 1]++;
            pos[k, s2 + 1]++;
        }

        if (o.Mode == "tc")
        {
            for (int k = 0; k < nc; k++)
                for (int c = 0; c < a.Length; c++)
                {
                    AlignmentCancellation.ThrowIfRequested();
                    bool columnIsStructure = true, pairIsStructure = false;
                    for (int s1 = 0; s1 < n - 1; s1++)
                        for (int s2 = s1 + 1; s2 < n; s2++)
                        {
                            if (posA[s1][c] <= 0 || posA[s2][c] <= 0) continue;
                            pairIsStructure = TcCmpInCategory(structures, categories[k], s1, s2, posA[s1][c], posA[s2][c]);
                            columnIsStructure = columnIsStructure && pairIsStructure;
                            if (pairIsStructure) Count(k, s1, s2, identical[c]);
                        }

                    if (!columnIsStructure || !pairIsStructure) continue;
                    tot[k, 0]++;
                    if (identical[c]) pos[k, 0]++;
                }
        }
        else
        {
            for (int k = 0; k < nc; k++)
                for (int i = 0; i < pairsA.Length; i++)
                {
                    if ((i & 0xFFFF) == 0) AlignmentCancellation.ThrowIfRequested();
                    var p = pairsA[i];
                    if (!TcCmpInCategory(structures, categories[k], p.S1, p.S2, p.R1, p.R2)) continue;
                    tot[k, 0]++;
                    if (o.PrintPair)
                    {
                        if (structures == null) throw new TCoffeeProgramStopException("ERROR: -print_pair without -st stops the program with a segmentation fault");
                        run.Stderr.Append("HERE: ").Append(structures.Residue(p.S1, p.R1)).Append(',').Append(structures.Residue(p.S2, p.R2))
                            .Append(',').Append(correct[i] ? 'Y' : 'N').Append('\n');
                    }

                    if (correct[i]) pos[k, 0]++;
                    Count(k, p.S1, p.S2, correct[i]);
                }
        }

        // ---------- similarity of the aligned residues ----------
        var simAlignment = o.SimAln == "al1" ? a : b;
        var sim = new float[n, n];
        bool Same(char x, char y)
        {
            if (o.SimMatrix == "clean") return false;
            if (o.SimMatrix.Contains("cov", StringComparison.Ordinal)) return true;
            if (!singleLetters) return TcSameGroup(x, y);
            char ux = char.ToUpperInvariant(x);
            return char.IsAsciiLetterUpper(ux) && ux == char.ToUpperInvariant(y);
        }

        for (int x = 0; x < n - 1; x++)
            for (int y = x + 1; y < n; y++)
            {
                AlignmentCancellation.ThrowIfRequested();
                char[] rowX = simAlignment.Rows[x], rowY = simAlignment.Rows[y];
                int rx = 0, ry = 0;
                float total = 0, same = 0;
                for (int c = 0; c < rowX.Length; c++)
                {
                    bool gx = TcCmpIsGap(rowX[c]), gy = TcCmpIsGap(rowY[c]);
                    if (!gx) rx++;
                    if (!gy) ry++;
                    if (gx || gy || !TcCmpInCategory(structures, simCategories[0], x, y, rx, ry)) continue;
                    total++;
                    same += Same(rowX[c], rowY[c]) ? 1 : 0;
                }

                sim[x, y] = sim[y, x] = total == 0 ? 0 : same * 100 / total;
            }

        var average = new float[n + 1];
        float count = 0;
        for (int x = 0; x < n; x++)
        {
            for (int y = 0; y < n; y++)
            {
                if (x == y) continue;
                average[x] += sim[x, y];
                average[n] += sim[x, y];
                count++;
            }

            average[x] /= n - 1;
        }

        average[n] /= count;

        // ---------- the tables ----------
        static float Percent(int part, int whole) => whole == 0 ? 0 : (float)(part * 100) / whole;
        static string F1(float v) => (float.IsNaN(v) ? "-nan" : CFormat.Fixed(v, 1)).PadLeft(5);
        var text = new StringBuilder();
        void Cell(float percent, float share) => text.Append(F1(percent)).Append(' ').Append(o.SepLeft).Append(F1(share)).Append(o.SepRight).Append(TcCmpSpace);
        void Tail(int pairs) => text.Append(o.SepLeft).Append(pairs.ToString(CultureInfo.InvariantCulture).PadLeft(5)).Append(o.SepRight).Append('\n');

        foreach (char format in o.IoFormat)
            switch (format)
            {
                case 'H':
                    text.Append("AL1: ").Append(o.Al1Original).Append("\nAL2: ").Append(o.Al2Original).Append('\n');
                    for (int s = 0; s < o.Structures.Count; s++)
                    {
                        var (file, structureFormat, symbols) = o.Structures[s];
                        text.Append("ST ").Append(s).Append(": ").Append(file).Append(" [").Append(structureFormat).Append("]/[");
                        foreach (var symbol in symbols) text.Append(symbol).Append(' ');
                        text.Append("]\n");
                    }

                    break;
                case 'h':
                    text.Append('*', (nc * 16) + 37).Append('\n');
                    text.Append("seq1".PadRight(10)).Append(' ').Append("seq2".PadRight(10)).Append(' ').Append(TcCmpSpace).Append("Sim").Append(TcCmpSpace);
                    foreach (var category in categories) text.Append(category.Name.PadRight(12)).Append(TcCmpSpace).Append(' ');
                    text.Append("Tot  \n");
                    break;
                case 't':
                    text.Append(TcCmpSuffix(o.Al1Original).PadRight(13)).Append(' ').Append(n.ToString(CultureInfo.InvariantCulture).PadRight(7)).Append(TcCmpSpace);
                    text.Append(F1(average[n])).Append(TcCmpSpace);
                    for (int k = 0; k < nc; k++) Cell(Percent(pos[k, 0], tot[k, 0]), Percent(tot[k, 0], glob[0]));
                    Tail(glob[0]);
                    break;
                case 's':
                    for (int s = 1; s <= n; s++)
                    {
                        text.Append(a.Names[s - 1].PadRight(10)).Append(' ').Append("..".PadRight(10)).Append(TcCmpSpace).Append(F1(average[s - 1])).Append(TcCmpSpace);
                        for (int k = 0; k < nc; k++) Cell(Percent(pos[k, s], tot[k, s]), Percent(tot[k, s], glob[s]));
                        Tail(glob[s]);
                    }

                    break;
                case 'p':
                    for (int x = 0; x < n - 1; x++)
                        for (int y = x + 1; y < n; y++)
                        {
                            text.Append(a.Names[x].PadRight(10)).Append(' ').Append(a.Names[y].PadRight(10)).Append(TcCmpSpace).Append(F1(sim[x, y])).Append(TcCmpSpace);
                            for (int k = 0; k < nc; k++) Cell(Percent(pwPos[x, y, k], pwTot[x, y, k]), Percent(pwTot[x, y, k], pwGlob[x, y]));
                            Tail(pwGlob[x, y]);
                        }

                    break;
            }

        run.Write(o.IoFile, text.ToString());

        var totalLine = new TCoffeeAlnCompareLine(average[n],
            Enumerable.Range(0, nc).Select(k => (double)Percent(pos[k, 0], tot[k, 0])).ToArray(),
            Enumerable.Range(0, nc).Select(k => (double)Percent(tot[k, 0], glob[0])).ToArray(), glob[0]);
        var perSequence = Enumerable.Range(1, n).Select(s => new TCoffeeAlnCompareLine(average[s - 1],
            Enumerable.Range(0, nc).Select(k => (double)Percent(pos[k, s], tot[k, s])).ToArray(),
            Enumerable.Range(0, nc).Select(k => (double)Percent(tot[k, s], glob[s])).ToArray(), glob[s])).ToList();
        var perPair = new List<TCoffeeAlnCompareLine>();
        for (int x = 0; x < n - 1; x++)
            for (int y = x + 1; y < n; y++)
                perPair.Add(new TCoffeeAlnCompareLine(sim[x, y],
                    Enumerable.Range(0, nc).Select(k => (double)Percent(pwPos[x, y, k], pwTot[x, y, k])).ToArray(),
                    Enumerable.Range(0, nc).Select(k => (double)Percent(pwTot[x, y, k], pwGlob[x, y])).ToArray(), pwGlob[x, y]));
        var scores = new TCoffeeAlnCompareScores(a.Names, categories.Select(c => c.Name).ToList(), totalLine, perSequence, perPair);

        if (o.OutputAln)
        {
            TcCmpMarkAlignment(o, a, pairsA, correct);
            int score = tot[0, 0] == 0 ? 0 : (int)(pos[0, 0] * 100 / (float)tot[0, 0]);
            TcCmpWriteAlignment(o, a, sequences, score, run);
        }

        return scores;
    }

    // `extract_suffixe`: the file name without directory and extension
    private static string TcCmpSuffix(string path)
    {
        if (path.Length == 0) return path;
        int x = path.Length;
        while (x != 0 && (x == path.Length || (path[x] != '.' && path[x] != '/'))) x--;
        if (x < path.Length && path[x] == '.') path = path[..x];
        else if (x < path.Length && path[x] == '/') return path[(x + 1)..];
        while (x != 0 && (x >= path.Length || path[x] != '/')) x--;
        return x < path.Length && path[x] == '/' ? path[(x + 1)..] : path[x..];
    }

    // -output_aln_modif: "lower" or the character written instead of the residue
    private static char TcCmpMarkedResidue(string modification, char residue)
    {
        if (modification == "lower") return char.ToLowerInvariant(residue);
        return modification.Length > 0 ? modification[0] : residue;
    }

    // -output_aln: the residues of the first alignment whose pairs were reproduced often enough in upper case
    private static void TcCmpMarkAlignment(TcCmpOptions o, TcCmpAln a, TcCmpPair[] pairs, bool[] correct)
    {
        var total = new Dictionary<(int, int), int>();
        var good = new Dictionary<(int, int), int>();
        void Add((int, int) key, int value)
        {
            total[key] = total.GetValueOrDefault(key) + 1;
            good[key] = good.GetValueOrDefault(key) + value;
        }

        for (int i = 0; i < pairs.Length; i++)
        {
            Add((pairs[i].S1, pairs[i].R1), correct[i] ? 1 : 0);
            Add((pairs[i].S2, pairs[i].R2), correct[i] ? 1 : 0);
        }

        for (int s = 0; s < a.Rows.Count; s++)
        {
            var row = a.Rows[s];
            int r = 0;
            for (int c = 0; c < row.Length; c++)
            {
                if (TcCmpIsGap(row[c])) continue;
                r++;
                if (total.TryGetValue((s, r), out int t) && good[(s, r)] * 100 / t < o.Threshold)
                    row[c] = TcCmpMarkedResidue(o.OutputAlnModif, row[c]);
                else
                    row[c] = char.ToUpperInvariant(row[c]);
            }
        }
    }
}
