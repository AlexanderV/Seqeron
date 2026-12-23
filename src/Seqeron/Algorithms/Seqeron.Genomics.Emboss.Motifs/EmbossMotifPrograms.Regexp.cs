// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.Motifs, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S107, S1854, S1066, S3358, S1125, S127, S1905, S2325, S1643, S4136
using System.Globalization;
using System.Text;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.Motifs;

using Seqeron.Genomics.Analysis;

/// <summary>The command lines of <c>preg</c> and <c>dreg</c> of EMBOSS 6.6.0 (<c>emboss/preg.c</c>, <c>dreg.c</c>): regular expression search of protein and nucleotide sequences with the DFA matcher of the PCRE of the installation (B09 WP113, F489).</summary>
public static partial class EmbossMotifPrograms
{
    /// <summary>A pattern of the regular expression list (<c>AjPPatternRegex</c>): the compiled expression is made when the list is read (<c>ajPatternRegexNewList</c>), a refused expression stays in the list without it.</summary>
    private sealed class RegexEntry(string name, string pattern, EmbossPcre? compiled)
    {
        public string Name { get; } = name;
        public string Pattern { get; } = pattern;
        public EmbossPcre? Compiled { get; } = compiled;
    }

    /// <summary><c>ajPatternRegexNewList</c>: an empty pattern is no entry; a name that is empty is <c>regex&lt;n&gt;</c> (n = the entries of the list + 1); the pattern is compiled (the library prints why it fails).</summary>
    private static void RegexAdd(List<RegexEntry> list, string name, string pattern, EmbossFeatureReadContext ctx)
    {
        if (pattern.Length == 0)
            return;
        if (name.Length == 0)
            name = "regex" + (list.Count + 1).ToString(CultureInfo.InvariantCulture);
        EmbossPcre? compiled = null;
        try
        {
            compiled = EmbossPcre.Compile(pattern);
        }
        catch (EmbossPcreException e)
        {
            ctx.Error($"Failed to compile regular expression '{pattern}' at position {e.Position.ToString(CultureInfo.InvariantCulture)}: {e.Message}");
        }

        list.Add(new RegexEntry(name, pattern, compiled));
    }

    /// <summary><see cref="ReadRegexpItem"/> as <c>acdSetAll</c> makes it (the value of the item: the command line or the reply).</summary>
    internal static void ReadRegexpValue(EmbossAcdArgs args, string item, IReadOnlyDictionary<string, string> files, EmbossFeatureReadContext context)
        => _ = ReadRegexpItem(args, args.Raw(item) ?? "", context, files, item);

    /// <summary><c>acdSetRegexp</c> and <c>ajPatlistRegexRead</c> (upper case): the pattern item with <c>-pname</c> and <c>-pformat</c>; a pattern file is read from <paramref name="files"/>.</summary>
    private static List<RegexEntry> ReadRegexpItem(EmbossAcdArgs a, string spec, EmbossFeatureReadContext ctx, IReadOnlyDictionary<string, string> files, string item = "pattern")
    {
        string patname = a.RawAssoc(item, "pname") ?? "", format = a.RawAssoc(item, "pformat") ?? "";
        string namestr = patname.Length > 0 ? patname : "regex";
        int ifmt = 0;
        if (format.Length > 0)
        {
            if (format.Equals("unknown", StringComparison.OrdinalIgnoreCase))
                ifmt = 0;
            else if (format.Equals("simple", StringComparison.OrdinalIgnoreCase))
                ifmt = 1;
            else if (format.Equals("fasta", StringComparison.OrdinalIgnoreCase))
                ifmt = 2;
            else
                ctx.Error($"Unrecognized regular expression file format '{format}'");
        }

        var list = new List<RegexEntry>();
        if (spec.Length == 0 || spec[0] != '@')
        {
            RegexAdd(list, namestr, EmbossStrOps.Upper(spec), ctx);
            return list;
        }

        string path = spec[1..];
        string? text = DataFileOnly(files, path);
        if (text is null)
        {
            ctx.Error($"Unable to open regular expression file '{path}'");
            throw a.Die(item, $"Error: Bad regular expression pattern:\n   '{spec}'");
        }

        var lines = text.Split('\n').ToList();
        if (lines.Count > 0 && lines[^1].Length == 0)
            lines.RemoveAt(lines.Count - 1);
        for (int i = 0; i < lines.Count; i++)
            lines[i] = lines[i].TrimEnd('\r');
        if (ifmt == 0)
            ifmt = lines.Count > 0 && lines[0].StartsWith('>') ? 2 : 1;
        if (ifmt == 1)
        {
            uint npat = 0;
            foreach (string line in lines)
            {
                npat++;
                RegexAdd(list, namestr + npat.ToString(CultureInfo.InvariantCulture), EmbossStrOps.Upper(line), ctx);
            }

            return list;
        }

        // the FASTA style: a line with a '>' anywhere is a header (its first character is cut); the text before the first header goes into the first pattern; the last pattern is added without case change and with the name of -pname
        string name = "", pat = "";
        uint n = 0;
        foreach (string line in lines)
        {
            if (line.Contains('>'))
            {
                n++;
                if (name.Length > 0)
                {
                    RegexAdd(list, name, EmbossStrOps.Upper(pat), ctx);
                    name = "";
                    pat = "";
                }

                name = line[1..];
                if (name.Length == 0)
                    name = namestr + n.ToString(CultureInfo.InvariantCulture);
            }
            else
            {
                pat += line;
            }
        }

        if (name.Length == 0)
            name = patname;
        RegexAdd(list, name, pat, ctx);
        return list;
    }

    /// <summary>
    /// The pattern list as <c>embPatlistRegexSearchAll</c> walks it with its iterator: a pattern that did not compile is removed (<c>ajPatlistRegexRemoveCurrent</c>: <c>ajListIterRemove</c> and <c>ajListIterGetBack</c>) and the iterator steps back, so
    /// the pattern in front of it is searched AGAIN (same node structure and end test as the list of the sequence patterns, see <c>FuzzList</c>).
    /// </summary>
    private sealed class RegexList
    {
        private sealed class Node
        {
            public RegexEntry? Item;
            public Node? Prev, Next;
        }

        private Node _first;

        public RegexList(IReadOnlyList<RegexEntry> patterns)
        {
            var sentinel = new Node();
            _first = sentinel;
            for (int i = patterns.Count - 1; i >= 0; i--)
            {
                var node = new Node { Item = patterns[i], Next = _first };
                _first.Prev = node;
                _first = node;
            }
        }

        public void Each(Action<RegexEntry> search)
        {
            Node here = _first;
            bool back = false;
            while (true)
            {
                bool done = !back ? here.Next is null : here.Next!.Next is null || here.Next.Next.Next is null;
                if (done)
                    return;
                RegexEntry entry;
                if (!back)
                {
                    entry = here.Item!;
                    here = here.Next!;
                }
                else
                {
                    back = false;
                    entry = here.Next!.Item!;
                    here = here.Next.Next!;
                }

                if (entry.Compiled is null)
                {
                    var removed = here.Prev!;
                    if (removed.Prev is null)
                        _first = here;
                    else
                        removed.Prev.Next = here;
                    here.Prev = removed.Prev;
                    if (here.Prev is not null)
                    {
                        if (here.Prev.Prev is not null)
                        {
                            here = here.Prev.Prev;
                            back = true;
                        }
                        else
                        {
                            here = here.Prev;
                        }
                    }

                    continue;
                }

                search(entry);
            }
        }
    }

    /// <summary><c>embPatternRegexSearchAll</c>: the matches of the DFA search at every start position of the sequence range, the longest first, as features (all those of a start have the start of the first).</summary>
    private static void RegexSearchAll(List<EmbossFeature> features, string program, EmbossSeq seq, RegexEntry pat, bool protein, EmbossFeatureReadContext ctx)
    {
        string full = seq.SeqText;
        int seqlen = full.Length;
        if (seqlen == 0)
            return;
        bool isreversed = seq.Reversed;
        if (isreversed)
            seqlen += seq.Offset;
        int pos = EmbossSeqRange.GetBegin(seq), adj = EmbossSeqRange.GetEnd(seq);
        string seqstr = EmbossStrOps.Upper(EmbossProgramBase.SubS(full, pos - 1, adj - 1));
        string? savestr = null;
        while (seqstr.Length > 0)
        {
            AlignmentCancellation.ThrowIfRequested();
            var r = pat.Compiled!.ExecDfa(seqstr);
            if (r.Code < 0)
                break;
            int j = r.Code;
            if (j == 0)
            {
                ctx.Warn("ajRegExecall too many substrings");
                if (savestr is not null)
                    throw new InvalidOperationException("ajRegExecall finds more matches than its result vector holds after an earlier match: the loop of embPatternRegexSearchAll searches the same text again and does not end: the reference program has no defined result.");
            }

            for (int k = 0; k < j; k++)
            {
                int off = r.Pairs[k].Start;
                if (k >= 10)
                    ctx.Error("Invalid substring number " + k.ToString(CultureInfo.InvariantCulture));
                int len = k >= 10 ? 0 : r.Pairs[k].End - r.Pairs[k].Start;
                if (k == 0)
                {
                    pos += off;
                    savestr = r.Pairs[0].End != 0 ? seqstr[r.Pairs[0].Start..] : "";
                }

                int start = pos, end = pos + len - 1;
                char strand = '\0';                // ajFeatNew with strand '.' (nucleotide) and ajFeatNewProt: no strand
                if (isreversed)
                {
                    if (start != end)
                        strand = strand == '-' ? '+' : '-';
                    (start, end) = (end != 0 ? 1 + seqlen - end : 0, start != 0 ? 1 + seqlen - start : 0);        // ajFeatReverse: a zero end/start stays 0
                }

                features.Add(new EmbossFeature(protein ? "SO:0001067" : "SO:0000714", program, start, end, 0.0, strand, 0, [Note("*pat " + pat.Name + ":" + pat.Pattern)]));
            }

            pos++;
            seqstr = savestr is { Length: > 0 } ? savestr[1..] : "";
        }
    }

    private static EmbossRunResult RegexpRun(string program, EmbossAcdArgs a, IReadOnlyDictionary<string, string> files, string seqType, bool protein)
    {
        var ctx = EmbossProgramBase.Context(program);
        var all = EmbossProgramBase.Open(program, a, files, ctx, seqType);
        if (all is null)
            return EmbossProgramBase.Died(ctx);
        EmbossReportArgs.Opened? report;
        List<RegexEntry> patterns;
        try
        {
            string spec = a.StringChecked("pattern", "", 1, int.MaxValue, null);
            patterns = ReadRegexpItem(a, spec, ctx, files);
            report = EmbossReportArgs.Open(a, ctx, "outfile", program, "seqtable", [new("str", "pat", "Pattern")], 3, "Pattern: " + spec + "\n", a.Raw("outfile"), BaseNameOf(all, a),
                EmbossRunEnvironment.Current.RunDate ?? DateTime.Now, files);
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        if (report is null)
            return EmbossProgramBase.Died(ctx, "outfile");

        var list = new RegexList(patterns);
        var tables = new List<EmbossReport>();
        EmbossReportArgs.Live(report, tables);
        string? refusal = null;
        var lengths = new List<long>();
        var marks = new List<int>();                  // the messages printed when each table is written (the search of its sequence has run)
        int count = 0;
        try
        {
            while (EmbossSeqretPrograms.TryNext(all, ctx, out var seq))
            {
                lengths.Add(RangeView(seq, !protein).Residues.Length);
                count++;
                var features = new List<EmbossFeature>();
                list.Each(p => RegexSearchAll(features, program, seq, p, protein, ctx));
                if (features.Count == 0)
                    continue;
                marks.Add(ctx.Messages.Count);
                var sequence = FuzzReportSequence(seq, !protein);
                var table = protein
                    ? new EmbossReport(sequence, features, true, "P", TableLength: EmbossReportWriter.UnsignedRegionEnd(features), Tags: report.Options.Tags)
                    : new EmbossReport(sequence, features, false, "N", TableLength: sequence.Length, Tags: report.Options.Tags);
                tables.Add(table);
                // ajReportWrite of every sequence prints its refusal (a format that does not fit the sequence type) when it is called, the loop goes on
                refusal ??= tables.Count == 1 ? (EmbossReportArgs.Refusal(report, table) ?? "") : "";
                if (refusal.Length > 0)
                    ctx.Error(refusal);
            }
        }
        catch (EmbossProgramFatalException e)
        {
            return EmbossProgramBase.Fatal(ctx, e.Message) with { Files = EmbossProgramBase.OpenedFiles(report.File) };
        }

        // ajReportSetSeqstats(report, seqall) comes after the loop, which reads every sequence whatever the report limit: the statistics are those of the whole input
        Func<int, (long, long)> stats = _ => (count, lengths.Sum());
        string text = EmbossReportArgs.Write(report, tables, ctx, stats, refusal is { Length: > 0 });
        if (report.File == "stderr" && tables.Count > 1 && refusal is not { Length: > 0 })
            text = InterleaveOnStderr(program, report, tables, marks, ctx, stats, text);
        return EmbossReportArgs.Result(ctx, report.File, text);
    }

    // The report goes to the error stream, unbuffered: every ajReportWrite prints its part when its sequence was searched, between the messages of the searches of the following sequences. The parts are found as the texts of the report of the first k tables
    // (the header and the first table, the next table, ... the footer with the statistics, which change with the statistics given); the messages are put in front of the part of the table they were printed before.
    private static string InterleaveOnStderr(string program, EmbossReportArgs.Opened report, List<EmbossReport> tables, List<int> marks, EmbossFeatureReadContext ctx, Func<int, (long, long)> stats, string full)
    {
        string Text(int k, Func<int, (long, long)> st) => EmbossReportArgs.Write(report, tables.Take(k).ToList(), EmbossProgramBase.Context(program), st);
        static int Common(string x, string y)
        {
            int n = Math.Min(x.Length, y.Length), i = 0;
            while (i < n && x[i] == y[i])
                i++;
            return i;
        }

        var texts = new List<string> { "" };
        for (int k = 1; k <= tables.Count; k++)
            texts.Add(Text(k, stats));
        // the footer block (blank line, rule, "# Total_sequences:" ...) is written when the report is closed: it is not part of the table that was written last
        static int FooterStart(string text)
        {
            int totals = text.LastIndexOf("# Total_sequences:", StringComparison.Ordinal);
            if (totals <= 0 || text.LastIndexOf("#---", totals, StringComparison.Ordinal) is not (var dash and > 0))
                return text.Length;
            return dash >= 2 && text[dash - 1] == '\n' && text[dash - 2] == '\n' ? dash - 1 : dash;
        }

        var bound = new List<int> { 0 };
        for (int k = 1; k < tables.Count; k++)
            bound.Add(Math.Max(bound[^1], Math.Min(Common(texts[k], texts[k + 1]), FooterStart(texts[k]))));        // a table past the limit of the report adds nothing: the parts stay empty
        string last = texts[tables.Count];
        bound.Add(Math.Max(bound[^1], Math.Min(Common(last, Text(tables.Count, _ => (1000003, 1000003))), FooterStart(last))));
        var sb = new StringBuilder();
        int printed = 0;
        for (int k = 1; k <= tables.Count; k++)
        {
            for (; printed < marks[k - 1]; printed++)
                sb.Append(ctx.Messages[printed]).Append('\n');
            sb.Append(texts[k], bound[k - 1], bound[k] - bound[k - 1]);
        }

        for (; printed < ctx.Messages.Count; printed++)
            sb.Append(ctx.Messages[printed]).Append('\n');
        sb.Append(last, bound[tables.Count], last.Length - bound[tables.Count]);
        ctx.Messages.Clear();
        return sb.ToString();
    }

    /// <summary><c>preg</c> (<c>emboss/preg.c</c>): the matches of a regular expression (PCRE, DFA matching) in protein sequences.</summary>
    internal static EmbossRunResult Preg(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files) => RegexpRun("preg", a, files, "protein", true);

    /// <summary><c>dreg</c> (<c>emboss/dreg.c</c>): the matches of a regular expression (PCRE, DFA matching) in nucleotide sequences.</summary>
    internal static EmbossRunResult Dreg(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files) => RegexpRun("dreg", a, files, "dna", false);
}
