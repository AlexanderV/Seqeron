"""The mutants of S3.1 (row R7): (id, what, file, old text, new text); the old text occurs exactly once in the file. EQUIVALENT: the survivors that are argued."""
R = 'tests/SuffixTree/SuffixTree.Esa.Tests/S3/'
MS = R + 'Definitions/MatchingStatisticsByDefinition.cs'
SM = R + 'Definitions/SmemByDefinition.cs'
ST = R + 'Definitions/StrandsByDefinition.cs'
CO = R + 'Definitions/CollectionsByDefinition.cs'
SA = R + 'Twins/SuffixAutomatonMs.cs'
STW = R + 'Twins/StrandTwins.cs'
COW = R + 'Twins/CollectionTwins.cs'
LD = R + 'Corpus/MummerCorpus.cs'
TW = R + 'Corpus/MummerTextTwin.cs'
GEN = R + 'Generators/S3Generators.cs'
GF = R + 'Generators/GeneratorFamilies.cs'
VEC = R + 'Generators/S3Vectors.cs'

MUTANTS = [
    # ---- D1 matching statistics (a mutant of a definition must be killed by its twin)
    ('D01', 'ms: the common prefix stops one letter early at the end of the query', MS, 'ib + k < b.Length && a[ia + k] == b[ib + k]', 'ib + k < b.Length - 1 && a[ia + k] == b[ib + k]'),
    ('D02', 'ms: the count keeps only the occurrences that exceed the best (<= for <)', MS, 'if (CommonPrefix(text, r, query, i) < best) continue;', 'if (CommonPrefix(text, r, query, i) <= best) continue;'),
    ('D03', 'ms: the last text position is not tried for the length', MS, 'for (int r = 0; r < n; r++)\n                best = Math.Max(', 'for (int r = 0; r < n - 1; r++)\n                best = Math.Max('),
    ('D04', 'ms: a length of 0 gets a count (the empty string occurs n + 1 times)', MS, 'if (best == 0)\n            {\n                all[i] = [];', 'if (best == 0)\n            {\n                counts[i] = n + 1;\n                all[i] = [];'),
    ('D05', 'ms: the positions are shifted by one', MS, 'if (positions) found.Add(r);', 'if (positions) found.Add(r + 1);'),
    # ---- D2 SMEM
    ('D06', 'smem (Li): the minimum length is strict (<= for <)', SM, 'if (!member[i, j] || j - i < minLength) continue;', 'if (!member[i, j] || j - i <= minLength) continue;'),
    ('D07', 'smem (Li): containment on the right is forgotten in the closure', SM, 'above[i, j] = member[i, j] || (i > 0 && above[i - 1, j]) || above[i, j + 1];', 'above[i, j] = member[i, j] || (i > 0 && above[i - 1, j]);'),
    ('D08', 'smem (Li): containment on the left is forgotten in the test', SM, 'bool contained = (i > 0 && above[i - 1, j]) || above[i, j + 1];', 'bool contained = above[i, j + 1];'),
    ('D09', 'smem (rule on ms): a right end that equals the previous one is a new SMEM (>= for >)', SM, 'if (lengths[i] >= minLength && end > previousEnd)', 'if (lengths[i] >= minLength && end >= previousEnd)'),
    ('D10', 'smem (MEM containment): an interval that an earlier one reaches exactly is kept (<= for <)', SM, 'if (reach < end && end - start >= minLength)', 'if (reach <= end && end - start >= minLength)'),
    ('D11', 'smem (rule on ms): the right end before the first start is -1 instead of 0', SM, 'int previousEnd = 0;', 'int previousEnd = -1;'),
    ('D12', 'smem hits: the last occurrence is not listed', SM, 'for (int r = 0; r + iv.Length <= text.Length; r++)', 'for (int r = 0; r + iv.Length < text.Length; r++)'),
    ('D13', 'smem (MEM containment): the distinct intervals are not made distinct', SM, '(m.PositionInQuery, m.PositionInQuery + m.Length)).Distinct()', '(m.PositionInQuery, m.PositionInQuery + m.Length))'),
    # ---- D3 strands
    ('D14', 'Dna table: Y has no complement (R-Y pair written R-R)', ST, '"AT CG RY KM BV DH SS WW NN"', '"AT CG RR KM BV DH SS WW NN"'),
    ('D15', 'Rna table: R has no complement (R-Y pair written Y-Y)', ST, '"AU CG RY KM BV DH SS WW NN"', '"AU CG YY KM BV DH SS WW NN"'),
    ('D16', 'Locate: a palindrome is counted once (its reverse hits are dropped)', ST, 'if (rc is not null)\n        {\n            foreach (int p in Occurrences(text, rc))', 'if (rc is not null && rc != pattern)\n        {\n            foreach (int p in Occurrences(text, rc))'),
    ('D17', 'Locate: the reverse coordinate n - (p + m) is dropped (the text start is reported)', ST, 'ReverseStrandPosition(text.Length, p, pattern.Length)', 'p'),
    ('D18', 'ReverseStrandPosition: the length is dropped', ST, '=> textLength - (textStart + length);', '=> textLength - textStart;'),
    ('D19', 'ForwardQueryStart: the length is dropped', ST, '=> queryLength - (strandQueryStart + length);', '=> queryLength - strandQueryStart;'),
    ('D20', 'reverse complement: complemented but not reversed', ST, 'alphabet.TryComplement(s[s.Length - 1 - i], out letters[i])', 'alphabet.TryComplement(s[i], out letters[i])'),
    ('D21', 'Locate: the Forward mode demands the complement too', ST, 'string? rc = mode == OracleStrandMode.Forward ? null : ReverseComplement(pattern, alphabet);', 'string? rc = ReverseComplement(pattern, alphabet);'),
    ('D22', 'matches: the forward query coordinate of a reverse match is the strand coordinate', ST, '(int)ForwardQueryStart(query.Length, q, len)', 'q'),
    ('D23', 'MUM: the uniqueness mode is ignored (always in both)', ST, 'strandQuery, minLength, uniqueness))', 'strandQuery, minLength, MumUniqueness.Both))'),
    ('D24', 'Locate: Both loses the forward hits', ST, 'if (mode != OracleStrandMode.Reverse)\n        {\n            foreach (int p in Occurrences(text, pattern))', 'if (mode == OracleStrandMode.Forward)\n        {\n            foreach (int p in Occurrences(text, pattern))'),
    ('D25', 'occurrences: the empty pattern occurs at n positions too many (<= for <)', ST, 'for (int i = 0; i < text.Length; i++) result.Add(i);', 'for (int i = 0; i <= text.Length; i++) result.Add(i);'),
    # ---- D4 collections
    ('D26', 'layout: a separator after the last document too', CO, 'if (separator is { } sep && k < documents.Count - 1)', 'if (separator is { } sep)'),
    ('D27', 'DocumentOf: the separator position is given to the document it follows (<= for <)', CO, 'position < layout.Starts[k] + layout.Lengths[k])', 'position <= layout.Starts[k] + layout.Lengths[k])'),
    ('D28', 'PositionOf: the offset equal to the length is accepted', CO, 'if (offset < 0 || offset >= layout.Lengths[document])', 'if (offset < 0 || offset > layout.Lengths[document])'),
    ('D29', 'hits: the reverse offset forgets the pattern length', CO, 'layout.Lengths[k] - (o + pattern.Length)));', 'layout.Lengths[k] - o));'),
    ('D30', 'hits: the separator in a pattern is no longer refused (for the patterns that matter)', CO, 'pattern.Contains(s))', 'pattern.Contains(s) && pattern.Length > 99)'),
    ('D31', 'border filter: the crossing occurrence is kept', CO, 'if (TryDocumentOf(legacy, p, out int d, out long o) && o + pattern.Length <= legacy.Lengths[d])', 'if (TryDocumentOf(legacy, p, out int d, out long o))'),
    ('D32', 'border filter: an occurrence that ends at the border is dropped (< for <=)', CO, 'o + pattern.Length <= legacy.Lengths[d])', 'o + pattern.Length < legacy.Lengths[d])'),
    ('D33', 'listing: the documents are not sorted', CO, 'return [.. set.Order()];', 'return [.. set];'),
    ('D34', 'counting: the hits are counted, not the documents', CO, '=> ListDocuments(layout, pattern, mode, alphabet).Count;', '=> Hits(layout, pattern, mode, alphabet).Count;'),
    ('D35', 'k-common: the support must exceed q (> for >=)', CO, 'if (e.Value >= q && e.Key.Length > best) best = e.Key.Length;', 'if (e.Value > q && e.Key.Length > best) best = e.Key.Length;'),
    ('D36', 'k-common: the substrings are sorted by culture, not ordinal', CO, '.Order(StringComparer.Ordinal)]', '.Order()]'),
    ('D37', 'layout: the separator does not advance the position', CO, 'text.Append(sep);\n                position++;', 'text.Append(sep);'),
    # ---- the twins
    ('T01', 'automaton: the end-position count of a parent adds one per child', SA, 'Count[Link[s]] += Count[s];', 'Count[Link[s]] += 1;'),
    ('T02', 'automaton: the start position is n - e, not n - 1 - e', SA, 'Select(e => n - 1 - e)', 'Select(e => n - e)'),
    ('T03', 'automaton: a clone keeps no transitions of the state it copies', SA, 'Array.Copy(_next, q * _width, _next, clone * _width, _width);', ';'),
    ('T04', 'automaton: a clone has the length of the state it copies', SA, 'Len[clone] = Len[p] + 1;', 'Len[clone] = Len[q];'),
    ('T05', 'automaton: after a suffix link the match is one letter short', SA, 'matched = automaton.Len[state];', 'matched = automaton.Len[state] - 1;'),
    ('T06', 'strand twin: the reverse hits are not put back in ascending order', STW, 'reverse.Reverse();', ';'),
    ('T07', 'strand twin: the text start of a reverse hit is n - s', STW, 'n - (s + m), m, s));', 'n - s, m, s));'),
    ('T08', 'strand twin: a run at the end of a diagonal needs more than the minimum (> for >=)', STW, '\n            if (start >= 0 && r - start >= minLength) runs.Add((start, start - d, r - start));\n        }', '\n            if (start >= 0 && r - start > minLength) runs.Add((start, start - d, r - start));\n        }'),
    ('T09', 'strand twin: a word that occurs twice is unique (<= 1 for == 1)', STW, '=> CountOf(text, word) == 1 && (', '=> CountOf(text, word) <= 1 && ('),
    ('T10', 'strand twin: the query start of a reverse match forgets the length', STW, 'length - (q2 + len), len, q2));', 'length - q2, len, q2));'),
    ('T11', 'collection twin: the binary search keeps a start equal to the position out (< for <=)', COW, 'if (starts[mid] <= position)', 'if (starts[mid] < position)'),
    ('T12', 'collection twin: the separator position is given to the document it follows', COW, 'if (last >= 0 && position < starts[last] + lengths[last])', 'if (last >= 0 && position <= starts[last] + lengths[last])'),
    ('T13', 'collection twin: the border hit has the start of its document as its position', COW, 'kept.Add(new BorderHit(starts[k] + o, k, o));', 'kept.Add(new BorderHit(starts[k], k, o));'),
    ('T14', 'collection twin: the largest support is not resolved (< for <=)', COW, 'q <= Math.Min(top, k); q++)', 'q < Math.Min(top, k); q++)'),
    ('T15', 'collection twin: the stamp counts a document every time', COW, 'stamp[h.Document] = version;\n            count++;', 'stamp[h.Document] = 0;\n            count++;'),
    ('T16', 'collection twin: the starts forget the separators', COW, 'offset += documents[k].Length + (separator is null ? 0 : 1);', 'offset += documents[k].Length;'),
    # ---- the loaders
    ('L01', 'loader: the last row is dropped', LD, 'if (line.Length > 0) yield return JsonDocument.Parse(line);', 'if (line.Length > 0 && !reader.EndOfStream) yield return JsonDocument.Parse(line);'),
    ('L02', 'loader: every match is a forward match', LD, 'matches.Add(new RecordedMatch(reverse, ', 'matches.Add(new RecordedMatch(false, '),
    ('L03', 'loader: the reference extent of a cluster is 1-based', LD, 'int s1 = lines.Min(l => l.Match.Reference) - 1,', 'int s1 = lines.Min(l => l.Match.Reference),'),
    ('L04', 'loader: the query extent of a reverse cluster is mapped with L, not L - 1', LD, '(s2, e2) = (queryLength - 1 - e2, queryLength - 1 - s2);', '(s2, e2) = (queryLength - e2, queryLength - s2);'),
    ('L05', 'loader: a # line no longer ends a cluster', LD, "if (line.StartsWith('#'))\n            {\n                Flush();", "if (line.StartsWith('@'))\n            {\n                Flush();"),
    ('L06', 'loader: an alignment line has six numbers, not seven', LD, 'if (p.Length != 7) continue;', 'if (p.Length != 6) continue;'),
    ('L07', 'loader: the delta header has one line, not two', LD, '.Skip(2))', '.Skip(1))'),
    ('L08', 'loader: a gap that is - is read as a number', LD, 'p[4] == "-" ? null', 'p[4] == "x" ? null'),
    ('L09', 'second parser: every cluster is a forward cluster', TW, 'if (h.Success) reverse = h.Groups[1].Success;', 'if (h.Success) reverse = false;'),
    ('L10', 'second parser: a negative overlap is not a number', TW, '(none|-\\d+)', '(none|\\d+)'),
    # ---- the generators and the vectors
    ('G01', 'generator: the case seed uses the first tag twice', GEN, '(b * 0xBF58476D1CE4E5B9UL)', '(a * 0xBF58476D1CE4E5B9UL)'),
    ('G02', 'generator: the repeat-rich text changes a block letter one time in nine', GEN, 'if (rng.NextInt(10) == 0) sb.Append(S3Random.Letter(rng, "ACGT"));', 'if (rng.NextInt(9) == 0) sb.Append(S3Random.Letter(rng, "ACGT"));'),
    ('G03', 'generator: an empty text one time in fifty', GEN, 'if (allowEmpty && rng.NextInt(100) == 0) return 0;', 'if (allowEmpty && rng.NextInt(50) == 0) return 0;'),
    ('G04', 'generator: a window letter is replaced one time in oneIn + 1', GEN, 'if (rng.NextInt(oneIn) == 0) c[i] = S3Random.Letter(rng, alphabet);', 'if (rng.NextInt(oneIn + 1) == 0) c[i] = S3Random.Letter(rng, alphabet);'),
    ('G05', 'generator: the RNA palindrome pattern is the DNA one', GEN, 'return family == 3 ? "GAAUUC" : "GAATTC";', 'return "GAATTC";'),
    ('G06', 'generator: a cut point cannot be at the end of the text', GEN, ': rng.NextInt(total + 1));', ': rng.NextInt(total));'),
    ('G07', 'registry: the cases of a hash are not separated', GF, '.Append("\\n--\\n")', '.Append("\\n")'),
    ('V01', 'vectors: the format version is 2', VEC, '("version", "1")', '("version", "2")'),
    ('V02', 'vectors: a palindrome is never marked', VEC, '("palindrome", Bool(rc == pattern))', '("palindrome", Bool(false))'),
    ('V03', 'vectors: a backslash is not escaped', VEC, 'case \'\\\\\': sb.Append("\\\\\\\\"); break;', 'case \'\\\\\': sb.Append("\\\\"); break;'),
]

EQUIVALENT = {
    'T09': 'the word that is tested is read from a diagonal run, that is, it is itself an occurrence in the text, so its count in the text is at least 1 and (count <= 1) is (count == 1) for every word that reaches the test; no input can tell the two apart. Found as a survivor of the first pass of the audit and argued after it.',
    'D07': 'the family of occurring query intervals is closed under taking sub-intervals (a substring of an occurring string occurs). A strict container (i2, j2) of (i, j) with j2 > j has the member (i2, j + 1) (its prefix), which the closure still finds through member[i, j + 1] (i2 = i) or through the chain above[i - 1, j + 1] (i2 < i); a container with j2 = j has i2 < i and is found by above[i - 1, j]. So the right propagation of the closure is redundant and the mutant gives the same set on every input (it survives the Exhaustive fixture too).',
    'D11': 'the first SMEM needs ms[0] >= minLength >= 1, so its right end is at least 1; an initial right end of 0 and of -1 both give "right end > initial" for every ms[0] >= 1, and for i >= 1 the variable has been overwritten by (i - 1) + ms[i - 1]. No input can tell them apart.',
    'D13': 'the intervals are sorted by start ascending and end descending; two equal intervals are adjacent, the first sets reach to its end, the second finds reach == end and is dropped by the strict test (reach < end), so the Distinct() changes nothing.',
    'L07': 'the second header line of a delta is the word NUCMER; split at blanks it has one token, not seven, so it is skipped by the alignment rule whether or not Skip(2) removes it.',
    'V03': 'no value of any vector holds a backslash (the letters are A, C, G, T, N, the separators # and |, a, b and the letters of the generators), so the escape of a backslash is never exercised; the writer is private to the vector files and a backslash cannot occur in a generated case.',
}
