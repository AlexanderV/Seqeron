// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.Motifs, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S107, S1854, S1066, S3358, S1125, S127, S1905, S2325, S1643
using System.Globalization;
using System.Text;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.Motifs;

using Seqeron.Genomics.Analysis;

/// <summary>The command lines of <c>fuzznuc</c>, <c>fuzzpro</c> and <c>fuzztran</c> of EMBOSS 6.6.0 (<c>emboss/fuzznuc.c</c>, <c>fuzzpro.c</c>, <c>fuzztran.c</c>): the ACD of the programs (the pattern item with <c>-pmismatch -pname -pformat</c>, the report <c>-outfile</c>) on the search and the tables of the library API (B09 WP112r2).</summary>
public static partial class EmbossMotifPrograms
{
    private const string FuzztranFrames = "1:1, 2:2, 3:3, F:Forward three frames, -1:-1, -2:-2, -3:-3, R:Reverse three frames, 6:All six frames";

    private const string FuzztranTables = "0:Standard; 1:Standard (with alternative initiation codons); 2:Vertebrate Mitochondrial; 3:Yeast Mitochondrial; 4:Mold, Protozoan, Coelenterate Mitochondrial and Mycoplasma/Spiroplasma; 5:Invertebrate Mitochondrial; "
        + "6:Ciliate Macronuclear and Dasycladacean; 9:Echinoderm Mitochondrial; 10:Euplotid Nuclear; 11:Bacterial; 12:Alternative Yeast Nuclear; 13:Ascidian Mitochondrial; 14:Flatworm Mitochondrial; 15:Blepharisma Macronuclear; "
        + "16:Chlorophycean Mitochondrial; 21:Trematode Mitochondrial; 22:Scenedesmus obliquus; 23:Thraustochytrium Mitochondrial";

    /// <summary><c>acdSetPattern</c> and <c>ajPatlistSeqRead</c>: the pattern item with its associated qualifiers (<c>-pmismatch -pname -pformat</c>); a pattern list file is read from <paramref name="files"/>.</summary>
    private static IReadOnlyList<EmbossProgramPattern> ReadPatternItem(EmbossAcdArgs a, EmbossFeatureReadContext ctx, IReadOnlyDictionary<string, string> files, string item = "pattern")
    {
        string spec = a.StringChecked(item, "", 1, int.MaxValue, null);
        int mismatch = a.IntAssoc(item, "pmismatch") ?? 0;
        string? name = a.RawAssoc(item, "pname"), format = a.RawAssoc(item, "pformat");
        if (mismatch < 0)
            mismatch = 0;
        if (!string.IsNullOrEmpty(format) && !format.Equals("fasta", StringComparison.OrdinalIgnoreCase) && !format.Equals("simple", StringComparison.OrdinalIgnoreCase))
            ctx.Error($"Unrecognized pattern file format '{format}'");
        if (spec.StartsWith('@'))
        {
            string path = spec[1..];
            if (DataFileOnly(files, path) is null)
            {
                ctx.Error($"Unable to open pattern file '{path}'");
                throw a.Die(item, $"Error: Bad pattern definition:\n   '{spec}'");
            }
        }

        return EmbossPatternList.Read(spec, name, format, mismatch, p => DataFileOnly(files, p) ?? "");
    }

    /// <summary><see cref="ReadPatternItem"/> as <c>acdSetAll</c> makes it (the value of the item: the command line or the reply).</summary>
    internal static void ReadPatternValue(EmbossAcdArgs args, string item, IReadOnlyDictionary<string, string> files, EmbossFeatureReadContext context) => _ = ReadPatternItem(args, context, files, item);

    // ajFilebuffNewNameS: the file of the work directory
    private static string? DataFileOnly(IReadOnlyDictionary<string, string> files, string name) => files.TryGetValue(name, out string? text) ? text : null;

    /// <summary>A pattern of the list (<c>AjPPatternSeq</c>): the compiled form is made when the program first searches with it (<c>embPatternSeqCompile</c>).</summary>
    private sealed class FuzzEntry(EmbossProgramPattern pattern)
    {
        public EmbossProgramPattern Pattern { get; } = pattern;
        public EmbossPat.FuzzCompiled Compiled { get; set; } = null!;
    }

    /// <summary>
    /// The pattern list as <c>embPatlistSeqSearchAll</c> walks it with its iterator: a pattern is compiled when the iterator first reaches it (<c>embPatGetTypeII</c>, <c>embPatCompileII</c>); a pattern that is refused (the warnings say why) is removed from the
    /// list (<c>ajPatlistSeqRemoveCurrent</c>: <c>ajListIterRemove</c> and <c>ajListIterGetBack</c>), and the iterator then steps back, so the pattern in front of the removed one is searched AGAIN unless the removed pattern was the last of a list in which it is
    /// not the second one (the end test of a backward step looks one node further) - the list structure of <c>ajlist.c</c> is reproduced with its sentinel node.
    /// </summary>
    private sealed class FuzzList
    {
        private sealed class Node
        {
            public FuzzEntry? Item;
            public Node? Prev, Next;
        }

        private readonly bool _protein;
        private readonly EmbossFeatureReadContext _ctx;
        private Node _first;

        public FuzzList(IReadOnlyList<EmbossProgramPattern> patterns, bool protein, EmbossFeatureReadContext ctx)
        {
            _protein = protein;
            _ctx = ctx;
            var sentinel = new Node();
            _first = sentinel;
            for (int i = patterns.Count - 1; i >= 0; i--)
            {
                var node = new Node { Item = new FuzzEntry(patterns[i]), Next = _first };
                _first.Prev = node;
                _first = node;
            }
        }

        /// <summary>The loop of <c>embPatlistSeqSearchAll</c>: <paramref name="search"/> is the search of one compiled pattern.</summary>
        public void Each(Action<FuzzEntry> search)
        {
            Node here = _first;
            bool back = false;
            while (true)
            {
                // ajListIterDone / ajListIterGet
                bool done = !back ? here.Next is null : here.Next!.Next is null || here.Next.Next.Next is null;
                if (done)
                    return;
                FuzzEntry entry;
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
                    var compiled = EmbossPat.GetTypeII(EmbossStrOps.Upper(entry.Pattern.Pattern), (uint)entry.Pattern.Mismatch, _protein, _ctx.Warn);
                    if (compiled is not null)
                    {
                        EmbossPat.CompileII(compiled, (uint)entry.Pattern.Mismatch);
                        entry.Compiled = compiled;
                    }
                }

                if (entry.Compiled is null)
                {
                    // ajListIterRemove: the node in front of Here goes; ajListIterGetBack: the iterator steps back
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

    // a hit of embPatternSeqSearchAll as the feature of the table before ajFeatReverse: 1-based start and end, the strand ('-' only for the search of the reverse strand) and the mismatches
    private readonly record struct FuzzHit(int Start, int End, bool Minus, int Length, int Mismatches);

    // embPatternSeqSearchAll: the hits of one pattern in the text (already cut, reverse complemented for the search of the complement and put in upper case), in the order the program pops them
    private static List<FuzzHit> FuzzHits(FuzzEntry fp, string text, int begin, int adj, bool reverse, EmbossFeatureReadContext ctx)
    {
        var hits = new List<FuzzHit>();
        foreach (var m in EmbossPat.SearchAllII(fp.Compiled, text, unchecked((uint)begin), unchecked((uint)fp.Pattern.Mismatch), reverse, ctx.Error))
        {
            int start = unchecked((int)m.Start), len = unchecked((int)m.Len);
            hits.Add(reverse ? new FuzzHit(unchecked(adj - start - len + begin + 1), unchecked(adj - start + begin), true, len, m.Mm) : new FuzzHit(start, unchecked(start + len - 1), false, len, m.Mm));
        }

        return hits;
    }

    private static EmbossFeatureTag Note(string text) => new("note", text);

    // the *pat and *mismatch tags of the feature
    private static List<EmbossFeatureTag> PatternTags(FuzzEntry fp, int mismatches)
    {
        var notes = new List<EmbossFeatureTag> { Note("*pat " + fp.Pattern.Name + ":" + fp.Pattern.Pattern) };
        if (mismatches != 0)
            notes.Add(Note("*mismatch " + mismatches.ToString(CultureInfo.InvariantCulture)));
        return notes;
    }

    // embPatlistSeqSearchAll on a sequence of the program: the features of every pattern in the order of the list (ajFeatReverse of a reversed sequence)
    private static List<EmbossFeature> FuzzSequenceFeatures(string program, EmbossSeq seq, FuzzList patterns, bool reverse, bool protein, EmbossFeatureReadContext ctx)
    {
        var features = new List<EmbossFeature>();
        string full = seq.SeqText;
        int seqlen = full.Length;
        bool isreversed = seq.Reversed;
        if (isreversed)
            seqlen += seq.Offset;
        int begin = EmbossSeqRange.GetBegin(seq), adj = EmbossSeqRange.GetEnd(seq);
        string? text = null;
        patterns.Each(fp =>
        {
            if (full.Length == 0)
                return;                                                              // embPatternSeqSearchAll: no sequence, no search (the patterns were compiled)
            if (text is null)
            {
                text = EmbossProgramBase.SubS(full, begin - 1, adj - 1);
                if (reverse)
                    text = EmbossNuc.ReverseComplement(text);
                text = EmbossStrOps.Upper(text);
            }

            foreach (var h in FuzzHits(fp, text, begin, adj, reverse, ctx))
            {
                int start = h.Start, end = h.End;
                char strand = h.Minus ? '-' : '\0';
                if (isreversed)
                {
                    if (start != end)
                        strand = strand == '-' ? '+' : '-';
                    (start, end) = (1 + seqlen - end, 1 + seqlen - start);
                }

                features.Add(new EmbossFeature(protein ? "SO:0001067" : "SO:0000714", program, start, end, h.Length - h.Mismatches, protein ? '\0' : strand, 0, PatternTags(fp, h.Mismatches)));
            }
        });
        return features;
    }

    private static string BaseNameOf(EmbossSeqall all, EmbossAcdArgs a) => EmbossOutPath.DefaultBaseName(all.Peek().Name, a.Raw("sequence") ?? "");

    // the part of the sequence of the range (ajSeqGetBeginTrue .. ajSeqGetEndTrue) as the view the library API searches
    private static EmbossSequenceView RangeView(EmbossSeq seq, bool nucleotide)
    {
        string full = seq.SeqText;
        int begin = EmbossSeqRange.GetBegin(seq), end = EmbossSeqRange.GetEnd(seq);
        if (end < begin)
            return new EmbossSequenceView("", begin - 1, 0, seq.Reversed, full, 0, 0, nucleotide, true);
        return new EmbossSequenceView(full.Substring(begin - 1, end - begin + 1), begin - 1, full.Length - end, seq.Reversed, full, 0, 0, nucleotide, true);
    }

    private static EmbossReportSequence FuzzReportSequence(EmbossSeq seq, bool nucleotide) =>
        new(seq.Name, EmbossFeatureReports.MakeUsa(seq), seq.Acc, seq.Desc, seq.Seq.ToString(), EmbossSeqRange.GetBegin(seq), EmbossSeqRange.GetEnd(seq), seq.Offset, seq.Reversed, nucleotide);

    private static string PatternHeader(IReadOnlyList<EmbossProgramPattern> patterns)
    {
        var sb = new StringBuilder(string.Create(CultureInfo.InvariantCulture, $"{"Pattern_name",-12} {"Mismatch",8} {"Pattern"}\n"));
        foreach (var p in patterns)
            sb.Append(string.Create(CultureInfo.InvariantCulture, $"{p.Name,-12} {p.Mismatch,8} {p.Pattern}\n"));
        return sb.ToString();
    }

    // the loop of the three programs: the sequences, the search of each (per sequence: the tables of every pattern), the table of a sequence with a hit, the report
    private static EmbossRunResult FuzzRun(string program, EmbossAcdArgs a, IReadOnlyDictionary<string, string> files, string seqType, string defaultFormat, bool nucleotide, bool proteinPattern,
        Func<EmbossAcdArgs, EmbossFeatureReadContext, IReadOnlyDictionary<string, string>, (IReadOnlyList<EmbossProgramPattern> Patterns, string Header, object? Extra)> items,
        Func<EmbossSeqall, EmbossSeq, EmbossSequenceView, FuzzList, object?, int, EmbossFeatureReadContext, EmbossReport> search)
    {
        var ctx = EmbossProgramBase.Context(program);
        var all = EmbossProgramBase.Open(program, a, files, ctx, seqType);
        if (all is null)
            return EmbossProgramBase.Died(ctx);
        EmbossReportArgs.Opened? report;
        IReadOnlyList<EmbossProgramPattern> patterns;
        object? extra;
        try
        {
            string header;
            (patterns, header, extra) = items(a, ctx, files);
            report = EmbossReportArgs.Open(a, ctx, "outfile", program, defaultFormat, EmbossReportTagLists.TagList(program), 0, header, a.Raw("outfile"), BaseNameOf(all, a), EmbossRunEnvironment.Current.RunDate ?? DateTime.Now, files);
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        if (report is null)
            return EmbossProgramBase.Died(ctx, "outfile");

        var list = new FuzzList(patterns, proteinPattern, ctx);
        var tables = new List<EmbossReport>();
        EmbossReportArgs.Live(report, tables);
        var index = new List<int>();
        var lengths = new List<long>();
        int count = 0;
        try
        {
            while (EmbossSeqretPrograms.TryNext(all, ctx, out var seq))
            {
                var view = RangeView(seq, nucleotide);
                lengths.Add(view.Residues.Length);
                var table = search(all, seq, view, list, extra, count, ctx);
                bool writeok = true;
                if (table.Features.Count > 0)
                {
                    tables.Add(table);
                    index.Add(count);
                    writeok = tables.Count > 1 || EmbossReportArgs.CanWrite(report, table);             // the loop of the programs stops when ajReportWrite fails (a format that does not fit the sequence type)
                }

                count++;
                if (!writeok)
                    break;
            }
        }
        catch (EmbossProgramFatalException e)
        {
            return EmbossProgramBase.Fatal(ctx, e.Message) with { Files = EmbossProgramBase.OpenedFiles(report.File) };
        }

        if (ctx.Fatal)
            return EmbossRunResults.From(new EmbossSeqretOutput("", "", 0, [.. ctx.Messages]) { Died = true }) with { Files = EmbossProgramBase.OpenedFiles(report.File) };
        string text = EmbossReportArgs.Write(report, tables, ctx, stoppedAt =>
        {
            int read = stoppedAt < 0 ? count : index[stoppedAt] + 1;
            return (read, lengths.Take(read).Sum());
        });
        return EmbossReportArgs.Result(ctx, report.File, text);
    }

    /// <summary><c>fuzznuc</c> (<c>emboss/fuzznuc.c</c>): the sites of nucleotide patterns (IUPAC codes, classes, repeats, mismatches) in the sequences, on the forward strand and with <c>-complement</c> on the reverse strand too.</summary>
    internal static EmbossRunResult Fuzznuc(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        bool complement = false;
        return FuzzRun("fuzznuc", a, files, "dna", "seqtable", true, false,
            (args, ctx, f) =>
            {
                var patterns = ReadPatternItem(args, ctx, f);
                complement = args.Bool("complement", false);
                return (patterns, PatternHeader(patterns) + "\nComplement: " + (complement ? "Yes" : "No") + "\n", null);
            },
            (all, seq, view, patterns, _, number, ctx) =>
            {
                var features = FuzzSequenceFeatures("fuzznuc", seq, patterns, false, false, ctx);
                if (complement)
                    features.AddRange(FuzzSequenceFeatures("fuzznuc", seq, patterns, true, false, ctx));
                var sequence = FuzzReportSequence(seq, true);
                return new EmbossReport(sequence, features, false, "N", TableLength: sequence.Length, Tags: EmbossReportTagLists.TagList("fuzznuc"));
            });
    }

    /// <summary><c>fuzzpro</c> (<c>emboss/fuzzpro.c</c>): the sites of protein patterns (PROSITE style) in the sequences.</summary>
    internal static EmbossRunResult Fuzzpro(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files) =>
        FuzzRun("fuzzpro", a, files, "protein", "seqtable", false, true,
            (args, ctx, f) =>
            {
                var patterns = ReadPatternItem(args, ctx, f);
                return (patterns, PatternHeader(patterns), null);
            },
            (all, seq, view, patterns, _, number, ctx) =>
            {
                var features = FuzzSequenceFeatures("fuzzpro", seq, patterns, false, true, ctx);
                return new EmbossReport(FuzzReportSequence(seq, false), features, true, number == 0 ? "P" : "p", TableLength: EmbossReportWriter.UnsignedRegionEnd(features), Tags: EmbossReportTagLists.TagList("fuzzpro"));
            });

    /// <summary><c>fuzztran</c> (<c>emboss/fuzztran.c</c>): the sites of protein patterns in the translations of nucleotide sequences, in the frames of <c>-frame</c> with the genetic code of <c>-table</c>.</summary>
    internal static EmbossRunResult Fuzztran(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files) =>
        FuzzRun("fuzztran", a, files, "dna", "table", true, true,
            (args, ctx, f) =>
            {
                var patterns = ReadPatternItem(args, ctx, f);
                string frame = args.List("frame", "1", FuzztranFrames, 1, 1, ",")[0];
                string table = args.List("table", "0", FuzztranTables, 1, 1, ";")[0];
                return (patterns, PatternHeader(patterns) + "TransTable: " + table + "\nFrames: " + frame + "\n", (frame, int.Parse(table, CultureInfo.InvariantCulture)));
            },
            (all, seq, view, patterns, extra, number, ctx) =>
            {
                var (frame, table) = ((string, int))extra!;
                int begin = all.GetSeqBegin(seq), end = all.GetSeqEnd(seq);
                string text = SequenceCase.ToUpperAscii(EmbossProgramBase.SubS(seq.SeqText, begin - 1, end - 1));
                var translations = FuzztranTranslations(text, table);
                var features = new List<EmbossFeature>();
                // fuzztran.c: the frames 1 2 3 of F / 6, then -1 -2 -3 of R / 6 (the end of the sequence anchors frame -3 there), then the number of the frame (ajStrToInt: 0 for F and R)
                string selector = frame.Trim().ToUpperInvariant();
                int[] selected = selector switch { "F" => [1, 2, 3], "R" => [-1, -2, -3], "6" => [1, 2, 3, -1, -2, -3], _ => [int.Parse(selector, CultureInfo.InvariantCulture)] };
                foreach (int fr in selected)
                {
                    string protein = translations[fr];
                    int anchor = fr == -3 && selector is "R" or "6" ? end : begin;
                    patterns.Each(fp =>
                    {
                        if (protein.Length == 0)
                            return;
                        foreach (var h in FuzzHits(fp, protein, 1, protein.Length, false, ctx))
                        {
                            int framenum = Math.Abs(fr);
                            int s = h.Start, e = h.End;
                            int fs = fr > 0 ? anchor + framenum + 3 * s - 4 : anchor - framenum - 3 * s + 4;
                            int fe = fr > 0 ? anchor + framenum + 3 * e - 2 : anchor - framenum - 3 * e + 2;
                            var notes = PatternTags(fp, h.Mismatches);
                            notes.AddRange([Note("*frame " + framenum.ToString(CultureInfo.InvariantCulture)), Note("*start " + s.ToString(CultureInfo.InvariantCulture)), Note("*end " + e.ToString(CultureInfo.InvariantCulture)),
                                Note("*translation " + EmbossProgramBase.SubS(protein, s - 1, e - 1))]);
                            features.Add(new EmbossFeature("SO:0000110", "fuzztran", fs, fe, h.Length - h.Mismatches, fr < 0 ? '-' : '+', framenum, notes));
                        }
                    });
                }

                return new EmbossReport(FuzzReportSequence(seq, true), features, false, "N", TableLength: EmbossReportWriter.UnsignedRegionEnd(features), Tags: EmbossReportTagLists.TagList("fuzztran"));
            });
}
