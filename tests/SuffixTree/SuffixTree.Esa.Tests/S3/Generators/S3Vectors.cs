using System.Text;
using SuffixTree;

namespace SuffixTree.Esa.Tests.S3;

/// <summary>
/// The golden vectors for a cross-language check (E of the brief, DEFINITIONS.md section 9): small JSONL files with fixed cases per definition and the expected output as the C# definitions compute it.
/// Plain JSON (ASCII, <c>\n</c>, no BOM, keys in a fixed order, no spaces); <see cref="Generate"/> is a pure function, and <c>S3VectorTests</c> compares its bytes with the committed files.
/// </summary>
public static class S3Vectors
{
    /// <summary>The number of generated cases per file (the registered row asks for at least 100).</summary>
    public const int CasesPerFile = 110;

    // ------------------------------------------------------------------------------------------------------------------------ JSON

    private static string Str(string s)
    {
        var sb = new StringBuilder("\"");
        foreach (char c in s)
        {
            switch (c)
            {
                case '"': sb.Append("\\\""); break;
                case '\\': sb.Append("\\\\"); break;
                case < ' ' or > '~': sb.Append("\\u").Append(((int)c).ToString("x4", System.Globalization.CultureInfo.InvariantCulture)); break;
                default: sb.Append(c); break;
            }
        }

        return sb.Append('"').ToString();
    }

    private static string Num(long v) => v.ToString(System.Globalization.CultureInfo.InvariantCulture);

    private static string Arr(IEnumerable<string> items) => "[" + string.Join(',', items) + "]";

    private static string Ints<T>(IEnumerable<T> v) where T : struct, IConvertible => Arr(v.Select(x => Num(Convert.ToInt64(x, System.Globalization.CultureInfo.InvariantCulture))));

    private static string Row(params long[] v) => Arr(v.Select(Num));

    private static string Strs(IEnumerable<string> v) => Arr(v.Select(Str));

    private static string Obj(params (string Key, string Value)[] members) => "{" + string.Join(',', members.Select(m => Str(m.Key) + ":" + m.Value)) + "}";

    private static string Bool(bool b) => b ? "true" : "false";

    private static string Alpha(OracleAlphabet a) => Str(a.Name.ToLowerInvariant());

    private static string Format(string file, string definition) => Obj(("id", Str("format")), ("file", Str(file)), ("version", "1"), ("definition", Str(definition)));

    private static (char Letter, int Index) FirstBad(string s, OracleAlphabet a)
    {
        for (int i = 0; i < s.Length; i++)
        {
            if (!a.TryComplement(s[i], out _)) return (s[i], i);
        }

        throw new InvalidOperationException("every letter has a complement");
    }

    // ------------------------------------------------------------------------------------------------------------------------ the files

    /// <summary>Every file of the vectors by name, as the text that is committed.</summary>
    public static IReadOnlyDictionary<string, string> Generate()
    {
        var files = new SortedDictionary<string, string>(StringComparer.Ordinal)
        {
            ["ms.jsonl"] = Lines(Ms()),
            ["smem.jsonl"] = Lines(Smem()),
            ["complement.jsonl"] = Lines(Complement()),
            ["strand.jsonl"] = Lines(Strand()),
            ["strand_matches.jsonl"] = Lines(StrandMatches()),
            ["collection_map.jsonl"] = Lines(CollectionMap()),
            ["collection_hits.jsonl"] = Lines(CollectionHits()),
            ["collection_border.jsonl"] = Lines(CollectionBorder()),
            ["collection_kcommon.jsonl"] = Lines(CollectionKCommon()),
        };
        return files;
    }

    private static string Lines(IEnumerable<string> records) => string.Concat(records.Select(r => r + "\n"));

    private static IEnumerable<string> Ms()
    {
        yield return Format("ms.jsonl", "D1");
        var cases = new List<(string Id, string Text, string Query)> { ("ms-banana", "banana", "bandana"), ("ms-longer-query", "ab", "ababab"), ("ms-empty-query", "banana", ""), ("ms-empty-text", "", "abc") };
        int k = 0;
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Default, CasesPerFile, 26, 20)) cases.Add(($"ms-{++k:D4}", c.Text, c.Query));
        foreach ((string id, string text, string query) in cases)
        {
            MsResult r = MatchingStatisticsByDefinition.Compute(text, query);
            yield return Obj(("id", Str(id)), ("text", Str(text)), ("query", Str(query)), ("ms", Ints(r.Lengths)), ("count", Ints(r.Counts)), ("positions", Arr(r.Positions.Select(p => Ints(p)))));
        }
    }

    private static IEnumerable<string> Smem()
    {
        yield return Format("smem.jsonl", "D2");
        var cases = new List<(string Id, string Text, string Query, int Min)> { ("smem-banana", "banana", "bandana", 1), ("smem-mem-not-smem", "abcdxbcx", "abcd", 1) };
        int k = 0;
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Default, CasesPerFile, 26, 22)) cases.Add(($"smem-{++k:D4}", c.Text, c.Query, c.MinLength));
        foreach ((string id, string text, string query, int min) in cases)
        {
            IReadOnlyList<SmemHit> hits = SmemByDefinition.Hits(text, query, min);
            yield return Obj(("id", Str(id)), ("text", Str(text)), ("query", Str(query)), ("min", Num(min)),
                ("smem", Arr(hits.Select(h => Arr([Num(h.QueryStart), Num(h.Length), Num(h.Count), Ints(h.Positions)])))));
        }
    }

    private static IEnumerable<string> Complement()
    {
        yield return Format("complement.jsonl", "D3a");
        foreach (OracleAlphabet a in new[] { OracleAlphabet.Dna, OracleAlphabet.Rna })
        {
            yield return Obj(("id", Str("table-" + a.Name.ToLowerInvariant())), ("alphabet", Alpha(a)),
                ("complement", Obj([.. a.Letters.Select(l => (l.ToString(), Str(a.Complement(l).ToString())))])));
        }

        var strings = new List<(string Id, OracleAlphabet A, string S)> { ("rc-all", OracleAlphabet.Dna, "ACGTRYKMBVDHSWN"), ("rc-rna", OracleAlphabet.Rna, "AUGC"), ("rc-empty", OracleAlphabet.Dna, ""), ("rc-bad", OracleAlphabet.Dna, "ACXGZ") };
        int k = 0;
        foreach (StrandCase c in S3Cases.StrandCases(S3Seeds.Default, CasesPerFile, 30, 24))
            strings.Add(($"rc-{++k:D4}", c.Alphabet, k % 2 == 0 ? c.Query : c.Pattern));
        foreach ((string id, OracleAlphabet a, string s) in strings)
        {
            if (StrandsByDefinition.TryReverseComplement(s, a, out string? rc))
            {
                yield return Obj(("id", Str(id)), ("alphabet", Alpha(a)), ("string", Str(s)), ("rc", Str(rc!)));
            }
            else
            {
                (char letter, int index) = FirstBad(s, a);
                yield return Obj(("id", Str(id)), ("alphabet", Alpha(a)), ("string", Str(s)), ("error", Str("no_complement")), ("letter", Str(letter.ToString())), ("index", Num(index)));
            }
        }
    }

    private static IEnumerable<string> Strand()
    {
        yield return Format("strand.jsonl", "D3b");
        var cases = new List<(string Id, OracleAlphabet A, string Text, string Pattern)>
        {
            ("strand-palindrome", OracleAlphabet.Dna, "GAATTCAGAATTC", "GAATTC"), ("strand-reverse", OracleAlphabet.Dna, "AACGTT", "ACG"),
            ("strand-n", OracleAlphabet.Dna, "ACNGT", "N"), ("strand-iupac", OracleAlphabet.Dna, "ARY", "R"), ("strand-empty-pattern", OracleAlphabet.Dna, "ACGT", ""),
        };
        int k = 0;
        foreach (StrandCase c in S3Cases.StrandCases(S3Seeds.Default, CasesPerFile, 30, 24)) cases.Add(($"strand-{++k:D4}", c.Alphabet, c.Text, c.Pattern));
        foreach ((string id, OracleAlphabet a, string text, string pattern) in cases)
        {
            IReadOnlyList<OracleHit> forward = StrandsByDefinition.Locate(text, pattern, OracleStrandMode.Forward, a);
            if (!StrandsByDefinition.TryReverseComplement(pattern, a, out string? rc))
            {
                (char letter, int index) = FirstBad(pattern, a);
                yield return Obj(("id", Str(id)), ("alphabet", Alpha(a)), ("text", Str(text)), ("pattern", Str(pattern)), ("forward", Ints(forward.Select(h => h.TextStart))),
                    ("error", Str("no_complement")), ("letter", Str(letter.ToString())), ("index", Num(index)));
                continue;
            }

            IReadOnlyList<OracleHit> reverse = StrandsByDefinition.Locate(text, pattern, OracleStrandMode.Reverse, a);
            long both = StrandsByDefinition.Count(text, pattern, OracleStrandMode.Both, a);
            yield return Obj(("id", Str(id)), ("alphabet", Alpha(a)), ("text", Str(text)), ("pattern", Str(pattern)), ("forward", Ints(forward.Select(h => h.TextStart))),
                ("reverse", Ints(reverse.Select(h => h.TextStart))), ("reverse_strand", Ints(reverse.Select(h => h.StrandStart))),
                ("count", Obj(("forward", Num(forward.Count)), ("reverse", Num(reverse.Count)), ("both", Num(both)))), ("palindrome", Bool(rc == pattern)));
        }
    }

    private static string MatchList(IReadOnlyList<StrandMatch> matches)
        => Obj(("forward", Arr(matches.Where(m => m.Strand == OracleStrand.Forward).Select(m => Row(m.TextStart, m.QueryStart, m.Length)))),
            ("reverse", Arr(matches.Where(m => m.Strand == OracleStrand.Reverse).Select(m => Row(m.TextStart, m.QueryStart, m.Length, m.ForwardQueryStart)))));

    private static IEnumerable<string> StrandMatches()
    {
        yield return Format("strand_matches.jsonl", "D3c");
        var cases = new List<(string Id, OracleAlphabet A, string Text, string Query, int Min)> { ("matches-known", OracleAlphabet.Dna, "TTTACGT", "ACGAAA", 3) };
        int k = 0;
        foreach (StrandCase c in S3Cases.StrandCases(S3Seeds.Default, CasesPerFile, 30, 24)) cases.Add(($"matches-{++k:D4}", c.Alphabet, c.Text, c.Query, c.MinLength));
        foreach ((string id, OracleAlphabet a, string text, string query, int min) in cases)
        {
            if (!StrandsByDefinition.TryReverseComplement(query, a, out _))
            {
                (char letter, int index) = FirstBad(query, a);
                yield return Obj(("id", Str(id)), ("alphabet", Alpha(a)), ("text", Str(text)), ("query", Str(query)), ("min", Num(min)),
                    ("error", Str("no_complement")), ("letter", Str(letter.ToString())), ("index", Num(index)));
                continue;
            }

            yield return Obj(("id", Str(id)), ("alphabet", Alpha(a)), ("text", Str(text)), ("query", Str(query)), ("min", Num(min)),
                ("mem", MatchList(StrandsByDefinition.Mems(text, query, min, OracleStrandMode.Both, a))),
                ("mum_both", MatchList(StrandsByDefinition.Mums(text, query, min, MumUniqueness.Both, OracleStrandMode.Both, a))),
                ("mum_reference", MatchList(StrandsByDefinition.Mums(text, query, min, MumUniqueness.Reference, OracleStrandMode.Both, a))));
        }
    }

    private static IEnumerable<CollectionCase> SmallCollections(int count)
    {
        string[] families = [S3Cases.CollectionFamilies[0], S3Cases.CollectionFamilies[1], S3Cases.CollectionFamilies[3], S3Cases.CollectionFamilies[4]];
        for (int i = 0; i < count; i++) yield return S3Cases.CollectionCaseOf(families[i % families.Length], S3Seeds.Default, i, 24);
    }

    private static string Position(CollectionLayout c, int p)
        => CollectionsByDefinition.TryDocumentOf(c, p, out int d, out long o) ? Row(d, o) : "null";

    private static IEnumerable<string> CollectionMap()
    {
        yield return Format("collection_map.jsonl", "D4a");
        var cases = new List<(string Id, string[] Docs, char? Sep)>
        {
            ("map-known", ["ab", "", "c", "bab"], '#'), ("map-known-legacy", ["ab", "", "c", "bab"], null), ("map-empty-collection", [], '#'), ("map-one", ["abc"], '#'), ("map-two-empty", ["", ""], '#'),
        };
        int k = 0;
        foreach (CollectionCase c in SmallCollections(CasesPerFile)) cases.Add(($"map-{++k:D4}", c.Documents, k % 3 == 0 ? null : k % 7 == 0 ? '|' : '#'));
        foreach ((string id, string[] docs, char? sep) in cases)
        {
            CollectionLayout layout = CollectionsByDefinition.Build(docs, sep);
            yield return Obj(("id", Str(id)), ("separator", sep is { } s ? Str(s.ToString()) : "null"), ("documents", Strs(docs)), ("text", Str(layout.Text)), ("starts", Ints(layout.Starts)),
                ("lengths", Ints(layout.Lengths)), ("document_of", Arr(Enumerable.Range(0, layout.Text.Length).Select(p => Position(layout, p)))));
        }

        yield return Obj(("id", Str("map-error")), ("separator", Str("#")), ("documents", Strs(["ab", "c#d"])), ("error", Str("separator_in_document")), ("document", "1"), ("offset", "1"));
    }

    private static IEnumerable<string> CollectionHits()
    {
        yield return Format("collection_hits.jsonl", "D4b");
        var cases = new List<(string Id, string[] Docs, string Pattern)> { ("hits-known-b", ["ab", "", "c", "bab"], "b"), ("hits-known-ab", ["ab", "", "c", "bab"], "ab"), ("hits-reverse", ["AACGTT", "GG", "CGTA"], "ACG") };
        int k = 0;
        foreach (CollectionCase c in SmallCollections(CasesPerFile)) cases.Add(($"hits-{++k:D4}", c.Documents, c.Patterns[k % c.Patterns.Length]));
        foreach ((string id, string[] docs, string pattern) in cases)
        {
            CollectionLayout layout = CollectionsByDefinition.Build(docs, '#');
            OracleAlphabet? a = pattern.All(ch => OracleAlphabet.Dna.TryComplement(ch, out _)) ? OracleAlphabet.Dna : null;
            IReadOnlyList<DocHit> forward = CollectionsByDefinition.Hits(layout, pattern, OracleStrandMode.Forward, null);
            if (a is null)
            {
                yield return Obj(("id", Str(id)), ("documents", Strs(docs)), ("pattern", Str(pattern)), ("forward", Arr(forward.Select(h => Row(h.Document, h.Offset)))),
                    ("error", Str("no_complement")), ("letter", Str(FirstBad(pattern, OracleAlphabet.Dna).Letter.ToString())), ("index", Num(FirstBad(pattern, OracleAlphabet.Dna).Index)));
                continue;
            }

            IReadOnlyList<DocHit> reverse = CollectionsByDefinition.Hits(layout, pattern, OracleStrandMode.Reverse, a);
            Func<OracleStrandMode, string> listing = m => Ints(CollectionsByDefinition.ListDocuments(layout, pattern, m, a));
            Func<OracleStrandMode, string> count = m => Num(CollectionsByDefinition.CountDocuments(layout, pattern, m, a));
            yield return Obj(("id", Str(id)), ("documents", Strs(docs)), ("pattern", Str(pattern)),
                ("forward", Arr(forward.Select(h => Row(h.Document, h.Offset)))), ("reverse", Arr(reverse.Select(h => Row(h.Document, h.Offset, h.StrandOffset)))),
                ("listing", Obj(("forward", listing(OracleStrandMode.Forward)), ("reverse", listing(OracleStrandMode.Reverse)), ("both", listing(OracleStrandMode.Both)))),
                ("count_documents", Obj(("forward", count(OracleStrandMode.Forward)), ("reverse", count(OracleStrandMode.Reverse)), ("both", count(OracleStrandMode.Both)))));
        }

        yield return Obj(("id", Str("hits-error-separator")), ("documents", Strs(["ab", "cd"])), ("pattern", Str("b#c")), ("error", Str("separator_in_pattern")));
        yield return Obj(("id", Str("hits-error-empty")), ("documents", Strs(["ab", "cd"])), ("pattern", Str("")), ("error", Str("empty_pattern")));
    }

    private static IEnumerable<string> CollectionBorder()
    {
        yield return Format("collection_border.jsonl", "D4c");
        var cases = new List<(string Id, string[] Docs, string[] Patterns)> { ("border-known", ["ab", "", "c", "bab"], ["bc", "cb", "b", "ab"]) };
        int k = 0;
        foreach (CollectionCase c in SmallCollections(CasesPerFile)) cases.Add(($"border-{++k:D4}", c.Documents, c.Patterns));
        foreach ((string id, string[] docs, string[] patterns) in cases)
        {
            CollectionLayout legacy = CollectionsByDefinition.Build(docs, null);
            string entries = Arr(patterns.Select(p =>
            {
                IReadOnlyList<BorderHit> kept = CollectionsByDefinition.BorderFilteredLocate(legacy, p);
                return Obj(("pattern", Str(p)), ("unfiltered", Ints(CollectionsByDefinition.UnfilteredOccurrences(legacy, p))), ("count", Num(kept.Count)),
                    ("locate", Ints(kept.Select(h => h.Position))), ("hits", Arr(kept.Select(h => Row(h.Document, h.Offset)))));
            }));
            yield return Obj(("id", Str(id)), ("documents", Strs(docs)), ("text", Str(legacy.Text)), ("starts", Ints(legacy.Starts)), ("lengths", Ints(legacy.Lengths)), ("patterns", entries));
        }
    }

    private static IEnumerable<string> CollectionKCommon()
    {
        yield return Format("collection_kcommon.jsonl", "D4d");
        var cases = new List<(string Id, string[] Docs)> { ("kcommon-known", ["abcd", "bcde", "cdef"]), ("kcommon-empty", ["", ""]), ("kcommon-mixed", ["aaa", "", "aa"]) };
        int k = 0;
        foreach (CollectionCase c in SmallCollections(CasesPerFile)) cases.Add(($"kcommon-{++k:D4}", [.. c.KCommonDocuments.Take(6)]));
        foreach ((string id, string[] docs) in cases)
        {
            KCommonResult r = CollectionsByDefinition.KCommon(docs);
            yield return Obj(("id", Str(id)), ("documents", Strs(docs)), ("lengths", Ints(r.Lengths.Skip(1))), ("substrings", Arr(Enumerable.Range(1, r.K).Select(q => Strs(r.Substrings[q])))));
        }
    }
}
