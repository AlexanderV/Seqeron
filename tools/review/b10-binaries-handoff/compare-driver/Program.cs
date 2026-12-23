// B10 R4-WP5 hand-off comparison driver. Stage 2 of the two-stage comparators: the Python side (binaries_handoff_compare.py parse-<tool>)
// wrote <dir>/<tool>_cmp.json from the returned binary outputs; this program runs the Seqeron side on the SAME inputs and prints
//   "<tool>[...] ... identical N different M"  and  "DIFF ..." lines (first MaxDiffs per case).
// Commands: musket | bowtie2 | miniprot | cutadapt | nucmer | delta-filter | dnadiff | all     (argument 2: the extracted archive folder)
using System.Globalization;
using System.Text.Json;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Chromosome;
using SA = Seqeron.Genomics.Alignment.SequenceAssembler;
using GA = Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

const int MaxDiffs = 5;
if (args.Length < 2) { Console.WriteLine("usage: compare-driver <musket|bowtie2|miniprot|cutadapt|nucmer|delta-filter|dnadiff|all> <archive-dir>"); return 2; }
string dir = Path.GetFullPath(args[1]);
Directory.SetCurrentDirectory(dir);                      // file: adapter paths in cutadapt_cases.json are relative to the archive root
string cmd = args[0];
int rc = 0;
void Run(string name, Func<int> f)
{
    try { rc |= f(); }
    catch (Exception e) { Console.WriteLine($"{name}: driver FAILED: {e.GetType().Name}: {e.Message}"); rc = 1; }
}
if (cmd is "musket" or "all") Run("musket", Musket);
if (cmd is "bowtie2" or "all") Run("bowtie2", Bowtie2);
if (cmd is "miniprot" or "all") Run("miniprot", Miniprot);
if (cmd is "cutadapt" or "all") Run("cutadapt", Cutadapt);
if (cmd is "nucmer" or "all") Run("nucmer", Nucmer);
if (cmd is "delta-filter" or "all") Run("delta-filter", DeltaFilterCmp);
if (cmd is "dnadiff" or "all") Run("dnadiff", DnadiffCmp);
return rc;

JsonElement Load(string tool) => JsonDocument.Parse(File.ReadAllText(Path.Combine(dir, tool + "_cmp.json"))).RootElement;
static string Trunc(string s) => s.Length <= 90 ? s : s[..45] + "..." + s[^40..];
static string[] Strs(JsonElement e) => e.EnumerateArray().Select(x => x.GetString()!).ToArray();
static int? OptInt(JsonElement e, string name) => e.TryGetProperty(name, out var v) && v.ValueKind == JsonValueKind.Number ? v.GetInt32() : null;

// ---------------------------------------------------------------------------------------------------------------- Musket
int Musket()
{
    var tot = new Dictionary<string, (int Same, int Diff, int CaseSame, int CaseDiff, int CutSame, int CutDiff)>();
    foreach (var c in Load("musket").GetProperty("cases").EnumerateArray())
    {
        string name = c.GetProperty("name").GetString()!; int k = c.GetProperty("k").GetInt32();
        var reads = Strs(c.GetProperty("reads"));
        int? est = null;
        try { est = SA.EstimateKmerCutoff(reads, k); } catch (Exception) { /* e.g. degenerate histogram */ }
        foreach (var (mode, label) in new[] { ("auto", "auto"), ("min1", "min1"), ("maxtrim4", "maxtrim4"), ("auto", "auto-preset") })
        {
            var run = c.GetProperty("runs").GetProperty(mode);
            if (run.GetProperty("out").ValueKind == JsonValueKind.Null) { Console.WriteLine($"musket[{label}] {name}: no Musket output (step failed or not run)"); continue; }
            var theirs = Strs(run.GetProperty("out"));
            IReadOnlyList<string> mine = mode switch
            {
                "auto" when label == "auto" => SA.ErrorCorrectReads(reads, k, null, SA.ErrorCorrectionOptions.MusketExact),
                "auto" => SA.ErrorCorrectReads(reads, k, null, SA.ErrorCorrectionOptions.Musket),
                "min1" => SA.ErrorCorrectReads(reads, k, 1, SA.ErrorCorrectionOptions.MusketExact),
                _ => SA.ErrorCorrectReads(reads, k, null, SA.ErrorCorrectionOptions.MusketExact with { MaxTrim = 4 }),
            };
            int same = 0, diff = 0, shown = 0;
            for (int i = 0; i < Math.Max(mine.Count, theirs.Length); i++)
            {
                string? a = i < mine.Count ? mine[i] : null, b = i < theirs.Length ? theirs[i] : null;
                if (a == b) { same++; continue; }
                diff++;
                if (shown++ < MaxDiffs) Console.WriteLine($"DIFF musket[{label}] {name} read {i}: input {Trunc(i < reads.Length ? reads[i] : "-")} musket {Trunc(b ?? "-")} seqeron {Trunc(a ?? "-")}");
            }
            int cutSame = 0, cutDiff = 0;
            if (label == "auto" && OptInt(run, "cutoff") is { } musketCutoff && est is { } mineCutoff)
            {
                if (musketCutoff == mineCutoff) cutSame = 1; else { cutDiff = 1; Console.WriteLine($"DIFF musket[cutoff] {name}: musket {musketCutoff} seqeron {mineCutoff}"); }
            }
            tot.TryGetValue(label, out var t);
            tot[label] = (t.Same + same, t.Diff + diff, t.CaseSame + (diff == 0 ? 1 : 0), t.CaseDiff + (diff == 0 ? 0 : 1), t.CutSame + cutSame, t.CutDiff + cutDiff);
        }
    }
    foreach (var (label, t) in tot)
    {
        Console.WriteLine($"musket[{label}] reads identical {t.Same} different {t.Diff}");
        Console.WriteLine($"musket[{label}] cases identical {t.CaseSame} different {t.CaseDiff}" + (label == "auto-preset" ? "   (informational: default preset deviates from musket-1.1 by design)" : ""));
        if (label == "auto") Console.WriteLine($"musket[cutoff] cases identical {t.CutSame} different {t.CutDiff}   (estimated cut-off parsed from the Musket log; 0+0 = no cut-off line found)");
    }
    return 0;
}

// ---------------------------------------------------------------------------------------------------------------- Bowtie 2
int Bowtie2()
{
    var root = Load("bowtie2");
    string reference = root.GetProperty("ref").GetString()!;
    var reads = root.GetProperty("reads").EnumerateArray().Select(r => (Name: r.GetProperty("name").GetString()!, Seq: r.GetProperty("seq").GetString()!, Qual: r.GetProperty("qual").GetString()!)).ToList();
    foreach (var run in root.GetProperty("runs").EnumerateObject())
    {
        bool local = run.Value.GetProperty("mode").GetString() == "local", quals = run.Value.GetProperty("quals").GetBoolean();
        // Bowtie 2 as run by container-run.sh: the default heuristic search; --ignore-quals for the "noquals" runs. The read name, bases and
        // qualities seed Bowtie 2's tie-breaking generator, so all three are always passed.
        var opt = (local ? SA.ReadPlacementOptions.Local : SA.ReadPlacementOptions.EndToEnd) with { IgnoreQualities = !quals };
        var sam = run.Value.GetProperty("sam");
        int same = 0, diff = 0, shown = 0, fPos = 0, fStrand = 0, fCigar = 0, fAs = 0, fXs = 0, fMapq = 0;
        foreach (var (name, seq, qual) in reads)
        {
            var mine = SA.AlignRead(reference, seq, opt, true, qual, readName: name);
            bool has = sam.TryGetProperty(name, out var rec);
            if (!has && mine is null) { same++; continue; }
            if (!has || mine is null)
            {
                diff++;
                if (shown++ < MaxDiffs) Console.WriteLine($"DIFF bowtie2[{run.Name}] {name}: bowtie2 {(has ? "aligned" : "unaligned")} seqeron {(mine is null ? "unaligned" : $"pos {mine.Value.Position + 1} {mine.Value.Cigar} AS {mine.Value.Score}")}");
                continue;
            }
            var m = mine.Value;
            bool bad = false;
            if (rec.GetProperty("pos").GetInt32() != m.Position + 1) { fPos++; bad = true; }
            if (((rec.GetProperty("flag").GetInt32() & 16) != 0) != m.Reverse) { fStrand++; bad = true; }
            if (rec.GetProperty("cigar").GetString() != m.Cigar) { fCigar++; bad = true; }
            if (OptInt(rec, "AS") != m.Score) { fAs++; bad = true; }
            if (OptInt(rec, "XS") != m.SecondBestScore) { fXs++; bad = true; }
            if (rec.GetProperty("mapq").GetInt32() != m.Mapq) { fMapq++; bad = true; }
            if (!bad) { same++; continue; }
            diff++;
            if (shown++ < MaxDiffs)
                Console.WriteLine($"DIFF bowtie2[{run.Name}] {name}: bowtie2 pos {rec.GetProperty("pos")} flag {rec.GetProperty("flag")} {rec.GetProperty("cigar")} AS {OptInt(rec, "AS")?.ToString() ?? "-"} XS {OptInt(rec, "XS")?.ToString() ?? "-"} MAPQ {rec.GetProperty("mapq")}"
                    + $" | seqeron pos {m.Position + 1} {(m.Reverse ? "rev" : "fwd")} {m.Cigar} AS {m.Score} XS {m.SecondBestScore?.ToString() ?? "-"} MAPQ {m.Mapq}");
        }
        Console.WriteLine($"bowtie2[{run.Name}] reads identical {same} different {diff}");
        Console.WriteLine($"bowtie2[{run.Name}] field mismatches: pos {fPos} strand {fStrand} cigar {fCigar} AS {fAs} XS {fXs} MAPQ {fMapq}");
    }
    return 0;
}

// ---------------------------------------------------------------------------------------------------------------- miniprot
int Miniprot()
{
    var root = Load("miniprot");
    string genome = root.GetProperty("genome").GetString()!;
    var paf = root.GetProperty("paf"); var gff = root.GetProperty("gff");
    int caseSame = 0, caseDiff = 0, exSame = 0, exDiff = 0, scSame = 0, scDiff = 0;
    foreach (var p in root.GetProperty("proteins").EnumerateArray())
    {
        string name = p.GetProperty("name").GetString()!, seq = p.GetProperty("seq").GetString()!;
        var mine = GA.FindSplicedProteinHits(seq, new[] { ("chr", genome) });
        var theirs = paf.TryGetProperty(name, out var l) ? l.EnumerateArray().ToList() : new List<JsonElement>();
        // a miniprot alignment equals a Seqeron hit when strand and [tstart, tend) agree (the terminal stop codon may or may not be inside the span)
        bool SpanEq(JsonElement a, GA.SplicedProteinHit h, out bool withStop)
        {
            withStop = false;
            if (a.GetProperty("strand").GetString()![0] != h.Hit.Strand) return false;
            int ts = a.GetProperty("tstart").GetInt32(), te = a.GetProperty("tend").GetInt32();
            if (ts == h.Hit.Start && te == h.Hit.End + 1) return true;
            if (h.TerminalStop is { } st)
            {
                int s2 = Math.Min(h.Hit.Start, st.Start), e2 = Math.Max(h.Hit.End, st.End);
                if (ts == s2 && te == e2 + 1) { withStop = true; return true; }
            }
            return false;
        }
        var matched = new HashSet<int>(); bool allSame = true;
        foreach (var a in theirs)
        {
            int idx = -1; bool ws = false;
            for (int i = 0; i < mine.Count && idx < 0; i++) if (SpanEq(a, mine[i], out ws)) idx = i;
            if (idx < 0)
            {
                allSame = false;
                Console.WriteLine($"DIFF miniprot {name}: miniprot {a.GetProperty("strand")} {a.GetProperty("tstart")}-{a.GetProperty("tend")} tp {a.GetProperty("tp")} AS {OptInt(a, "AS")?.ToString() ?? "-"} has no equal Seqeron hit; Seqeron: "
                    + string.Join(" ", mine.Select(h => $"{h.Hit.Strand} {h.Hit.Start}-{h.Hit.End + 1} score {h.Score}")));
                continue;
            }
            matched.Add(idx);
            var h = mine[idx];
            if (OptInt(a, "AS") is { } asc) { if (asc == h.Score) scSame++; else { scDiff++; Console.WriteLine($"DIFF miniprot[score] {name}: miniprot AS {asc} seqeron {h.Score}"); } }
            // exons: GFF CDS (1-based inclusive); miniprot GFF3 appends the stop codon to the last CDS unless a separate stop_codon line exists
            if (gff.TryGetProperty(name, out var gl))
            {
                var g = gl.EnumerateArray().FirstOrDefault(x => x.GetProperty("strand").GetString()![0] == h.Hit.Strand && x.GetProperty("start").GetInt32() - 1 <= h.Hit.End + 3 && x.GetProperty("end").GetInt32() - 1 >= h.Hit.Start - 3);
                if (g.ValueKind == JsonValueKind.Object)
                {
                    var cds = g.GetProperty("cds").EnumerateArray().Select(e => (S: e[0].GetInt32() - 1, E: e[1].GetInt32() - 1)).OrderBy(e => e.S).ToList();
                    var ex = h.Exons.Select(e => (S: Math.Min(e.Start, e.End), E: Math.Max(e.Start, e.End))).OrderBy(e => e.S).ToList();
                    var exStop = new List<(int S, int E)>(ex);
                    if (h.TerminalStop is { } st && exStop.Count > 0)
                    {
                        if (h.Hit.Strand == '+') exStop[^1] = (exStop[^1].S, st.End); else exStop[0] = (st.Start, exStop[0].E);
                    }
                    if (cds.SequenceEqual(ex) || cds.SequenceEqual(exStop)) exSame++;
                    else { exDiff++; Console.WriteLine($"DIFF miniprot[exons] {name}: miniprot CDS {string.Join(",", cds.Select(e => $"{e.S + 1}-{e.E + 1}"))} seqeron {string.Join(",", ex.Select(e => $"{e.S + 1}-{e.E + 1}"))}"); }
                }
            }
        }
        if (mine.Count > matched.Count)
        {
            // Seqeron loci miniprot did not report as an alignment (informational: miniprot has its own score / identity filters)
            Console.WriteLine($"INFO miniprot {name}: {mine.Count - matched.Count} Seqeron locus(es) without a miniprot alignment: "
                + string.Join(" ", mine.Where((_, i) => !matched.Contains(i)).Select(h => $"{h.Hit.Strand} {h.Hit.Start}-{h.Hit.End + 1} score {h.Score}")));
            allSame = false;
        }
        if (allSame) caseSame++; else caseDiff++;
    }
    Console.WriteLine($"miniprot cases identical {caseSame} different {caseDiff}   (case = protein; spans = strand + [tstart,tend) of every miniprot alignment, no extra Seqeron loci)");
    Console.WriteLine($"miniprot[exons] loci identical {exSame} different {exDiff}");
    Console.WriteLine($"miniprot[score] loci identical {scSame} different {scDiff}   (AS:i vs SplicedProteinHit.Score; scales may differ, informational)");
    return 0;
}

// ---------------------------------------------------------------------------------------------------------------- cutadapt
int Cutadapt()
{
    int cs = 0, cd = 0, shownTotal = 0;
    foreach (var c in Load("cutadapt").GetProperty("cases").EnumerateArray())
    {
        string name = c.GetProperty("name").GetString()!;
        var reads = c.GetProperty("reads").EnumerateArray().Select(r => (Name: r.GetProperty("name").GetString()!, Seq: r.GetProperty("seq").GetString()!, Qual: r.GetProperty("qual").GetString()!)).ToList();
        if (c.GetProperty("out").ValueKind == JsonValueKind.Null) { Console.WriteLine($"cutadapt[{name}] no cutadapt output (step failed or not run)"); continue; }
        var theirs = c.GetProperty("out").EnumerateArray().Select(o => (Seq: o.GetProperty("seq").GetString()!, Rc: o.GetProperty("rc").GetBoolean())).ToList();
        var mine = new List<(string Seq, bool Rc)>();
        if (c.TryGetProperty("q", out var q) && q.ValueKind == JsonValueKind.Array)
            foreach (var r in reads)
            {
                var (s, e) = SA.QualityTrimIndex(r.Qual.Select(ch => (byte)(ch - 33)).ToList(), q[0].GetInt32(), q[1].GetInt32());
                mine.Add((r.Seq[s..e], false));
            }
        else if (c.TryGetProperty("nextseq", out var ns) && ns.ValueKind == JsonValueKind.Number)
            foreach (var r in reads) mine.Add((r.Seq[..SA.NextSeqTrimIndex(r.Seq, r.Qual.Select(ch => (byte)(ch - 33)).ToList(), ns.GetInt32())], false));
        else if (c.TryGetProperty("polya", out var pa) && pa.ValueKind == JsonValueKind.True)
            foreach (var r in reads) mine.Add((r.Seq[..SA.PolyATrimIndex(r.Seq)], false));
        else
        {
            var adapters = new List<SA.IAdapterSpec>();
            foreach (var a in c.GetProperty("adapters").EnumerateArray())
            {
                var opt = a[0].GetString() switch { "a" => SA.AdapterOption.Back, "g" => SA.AdapterOption.Front, _ => SA.AdapterOption.Anywhere };
                adapters.AddRange(SA.ParseAdapters(a[1].GetString()!, opt));
            }
            var action = c.GetProperty("action").GetString() switch
            {
                "trim" => SA.AdapterAction.Trim, "retain" => SA.AdapterAction.Retain, "mask" => SA.AdapterAction.Mask,
                "lowercase" => SA.AdapterAction.Lowercase, "crop" => SA.AdapterAction.Crop, _ => SA.AdapterAction.None,
            };
            var res = SA.TrimAdapters(reads.Select(r => r.Seq).ToList(), adapters, c.GetProperty("e").GetDouble(), c.GetProperty("O").GetInt32(), c.GetProperty("times").GetInt32(),
                c.GetProperty("indels").GetBoolean(), c.GetProperty("aw").GetBoolean(), c.GetProperty("rw").GetBoolean(), action, c.GetProperty("revcomp").GetBoolean());
            foreach (var r in res) mine.Add((r.Sequence, r.ReverseComplemented));
        }
        int same = 0, diff = 0, shown = 0;
        for (int i = 0; i < reads.Count; i++)
        {
            if (i < theirs.Count && theirs[i] == mine[i]) { same++; continue; }
            diff++;
            if (shown++ < 3 && shownTotal++ < 400)
                Console.WriteLine($"DIFF cutadapt[{name}] {reads[i].Name}: input {Trunc(reads[i].Seq)} cutadapt {(i < theirs.Count ? Trunc(theirs[i].Seq) + (theirs[i].Rc ? " rc" : "") : "-")} seqeron {Trunc(mine[i].Seq)}{(mine[i].Rc ? " rc" : "")}");
        }
        if (theirs.Count != reads.Count) Console.WriteLine($"cutadapt[{name}] WARNING: cutadapt wrote {theirs.Count} records for {reads.Count} reads");
        Console.WriteLine($"cutadapt[{name}] reads identical {same} different {diff}");
        if (diff == 0) cs++; else cd++;
    }
    Console.WriteLine($"cutadapt cases identical {cs} different {cd}");
    return 0;
}

// ---------------------------------------------------------------------------------------------------------------- nucmer / delta-filter / dnadiff
static GA.NucmerAlignment ToAln(JsonElement a) => new(a.GetProperty("ref").GetString()!, a.GetProperty("qry").GetString()!, a.GetProperty("rlen").GetInt32(), a.GetProperty("qlen").GetInt32(),
    a.GetProperty("rs").GetInt32(), a.GetProperty("re").GetInt32(), a.GetProperty("qs").GetInt32(), a.GetProperty("qe").GetInt32(), a.GetProperty("err").GetInt32(),
    a.GetProperty("sim").GetInt32(), a.GetProperty("nonalpha").GetInt32(), a.GetProperty("delta").EnumerateArray().Select(x => x.GetInt32()).ToList());
static string Key(GA.NucmerAlignment a) => $"{a.Reference}|{a.Query}|{a.ReferenceStart}|{a.ReferenceEnd}|{a.QueryStart}|{a.QueryEnd}";
static string Full(GA.NucmerAlignment a) => $"{Key(a)}|{a.Errors}|{a.SimilarityErrors}|{a.NonAlphas}|{string.Join(",", a.Delta)}";
static string Show(GA.NucmerAlignment a) => $"{a.Reference} {a.Query} {a.ReferenceStart}-{a.ReferenceEnd} {a.QueryStart}-{a.QueryEnd} err {a.Errors}/{a.SimilarityErrors}/{a.NonAlphas} delta[{a.Delta.Count}]";
static (int Same, int Diff, bool Ordered) CompareSets(string label, IReadOnlyList<GA.NucmerAlignment> mine, IReadOnlyList<GA.NucmerAlignment> theirs)
{
    var m = mine.GroupBy(Full).ToDictionary(g => g.Key, g => g.Count());
    var t = theirs.GroupBy(Full).ToDictionary(g => g.Key, g => g.Count());
    int same = 0, shown = 0;
    foreach (var (k, n) in m) same += Math.Min(n, t.GetValueOrDefault(k));
    int diff = Math.Max(mine.Count, theirs.Count) - same;
    var tKeys = theirs.ToDictionary(a => Key(a), a => a, StringComparer.Ordinal);
    foreach (var a in mine.Where(a => t.GetValueOrDefault(Full(a)) == 0))
        if (shown++ < MaxDiffs) Console.WriteLine($"DIFF {label}: seqeron {Show(a)}  ->  " + (tKeys.TryGetValue(Key(a), out var o) ? "binary same span, " + Show(o) : "binary has no alignment with this span"));
    foreach (var a in theirs.Where(a => m.GetValueOrDefault(Full(a)) == 0 && !mine.Any(x => Key(x) == Key(a))))
        if (shown++ < MaxDiffs) Console.WriteLine($"DIFF {label}: binary {Show(a)}  ->  no Seqeron alignment with this span");
    return (same, diff, mine.Select(Full).SequenceEqual(theirs.Select(Full)));
}

int Nucmer()
{
    int cs = 0, cd = 0;
    foreach (var c in Load("nucmer").GetProperty("cases").EnumerateArray())
    {
        string name = c.GetProperty("name").GetString()!;
        if (c.GetProperty("delta").ValueKind == JsonValueKind.Null) { Console.WriteLine($"nucmer[{name}] no nucmer .delta (step failed or not run)"); continue; }
        var reference = c.GetProperty("ref").EnumerateArray().Select(x => (x[0].GetString()!, x[1].GetString()!)).ToList();
        var query = c.GetProperty("qry").EnumerateArray().Select(x => (x[0].GetString()!, x[1].GetString()!)).ToList();
        var theirs = c.GetProperty("delta").EnumerateArray().Select(ToAln).ToList();
        var mine = GA.NucmerAlign(reference, query);
        var (same, diff, ordered) = CompareSets($"nucmer[{name}]", mine, theirs);
        Console.WriteLine($"nucmer[{name}] alignments identical {same} different {diff} (binary {theirs.Count}, seqeron {mine.Count}; same order: {ordered})");
        if (diff == 0) cs++; else cd++;
    }
    Console.WriteLine($"nucmer cases identical {cs} different {cd}");
    return 0;
}

int DeltaFilterCmp()
{
    var perFilter = new Dictionary<string, (int S, int D)>();
    foreach (var c in Load("nucmer").GetProperty("cases").EnumerateArray())
    {
        string name = c.GetProperty("name").GetString()!;
        if (c.GetProperty("delta").ValueKind == JsonValueKind.Null) { Console.WriteLine($"delta-filter[{name}] no nucmer .delta"); continue; }
        var raw = c.GetProperty("delta").EnumerateArray().Select(ToAln).ToList();      // the BINARY's own alignments isolate the filter
        foreach (var f in c.GetProperty("filters").EnumerateObject())
        {
            if (f.Value.GetProperty("delta").ValueKind == JsonValueKind.Null) { Console.WriteLine($"delta-filter[{f.Name}] {name}: no output"); continue; }
            var o = f.Value.GetProperty("opts");
            var opt = new GA.DeltaFilterOptions
            {
                OneToOne = o.TryGetProperty("OneToOne", out var a1) && a1.GetBoolean(), ManyToMany = o.TryGetProperty("ManyToMany", out var a2) && a2.GetBoolean(),
                QueryLis = o.TryGetProperty("QueryLis", out var a3) && a3.GetBoolean(), ReferenceLis = o.TryGetProperty("ReferenceLis", out var a4) && a4.GetBoolean(),
                GlobalLis = o.TryGetProperty("GlobalLis", out var a5) && a5.GetBoolean(),
                MinIdentity = o.TryGetProperty("MinIdentity", out var a6) ? a6.GetDouble() : 0, MinLength = o.TryGetProperty("MinLength", out var a7) ? a7.GetInt32() : 0,
                MinUnique = o.TryGetProperty("MinUnique", out var a8) ? a8.GetDouble() : 0,
            };
            var theirs = f.Value.GetProperty("delta").EnumerateArray().Select(ToAln).ToList();
            var mine = GA.DeltaFilter(raw, opt);
            var (same, diff, ordered) = CompareSets($"delta-filter[{f.Name}] {name}", mine, theirs);
            Console.WriteLine($"delta-filter[{f.Name}] {name} alignments identical {same} different {diff} (same order: {ordered})");
            perFilter.TryGetValue(f.Name, out var t);
            perFilter[f.Name] = (t.S + (diff == 0 ? 1 : 0), t.D + (diff == 0 ? 0 : 1));
        }
    }
    foreach (var (n, t) in perFilter) Console.WriteLine($"delta-filter[{n}] cases identical {t.S} different {t.D}");
    Console.WriteLine($"delta-filter cases identical {perFilter.Values.Sum(t => t.S)} different {perFilter.Values.Sum(t => t.D)}");
    return 0;
}

int DnadiffCmp()
{
    var total = new Dictionary<string, (int S, int D)>();
    foreach (var c in Load("nucmer").GetProperty("cases").EnumerateArray())
    {
        string name = c.GetProperty("name").GetString()!;
        var reference = c.GetProperty("ref").EnumerateArray().Select(x => (x[0].GetString()!, x[1].GetString()!)).ToList();
        var query = c.GetProperty("qry").EnumerateArray().Select(x => (x[0].GetString()!, x[1].GetString()!)).ToList();
        foreach (var (key, tag) in new[] { ("dd", "dnadiff"), ("ddfull", "dnadiff[full]") })
        {
            var rep = c.GetProperty("reports").GetProperty(key);
            if (rep.ValueKind == JsonValueKind.Null) { Console.WriteLine($"{tag} {name}: no .report (step failed or not run)"); continue; }
            // dd = `dnadiff -d <nucmer delta>` (same alignments as the binary nucmer run); ddfull = dnadiff's own nucmer run (it may use --maxmatch)
            GA.DnadiffReport mine = key == "dd" && c.GetProperty("delta").ValueKind == JsonValueKind.Array
                ? GA.Dnadiff(c.GetProperty("delta").EnumerateArray().Select(ToAln).ToList(), reference, query)
                : GA.Dnadiff(reference, query);
            double[]? Get(string section, string sub, string k)
            {
                foreach (var p in rep.EnumerateObject())
                {
                    var parts = p.Name.Split('/');
                    if (parts.Length == 3 && parts[2] == k && (section == "" || parts[0] == section) && (sub == "" || parts[1] == sub))
                        return p.Value.EnumerateArray().Select(x => x.GetDouble()).ToArray();
                }
                return null;
            }
            int same = 0, diff = 0;
            void Chk(string label, double[]? got, params double[] mineVals)
            {
                if (got is null) { Console.WriteLine($"INFO {tag} {name} {label}: not in the report"); return; }
                bool ok = got.Length >= mineVals.Length;
                for (int i = 0; ok && i < mineVals.Length; i++) ok = Math.Abs(got[i] - mineVals[i]) <= 0.0051;
                if (ok) same++; else { diff++; Console.WriteLine($"DIFF {tag} {name} {label}: binary {string.Join("/", got.Select(x => x.ToString(CultureInfo.InvariantCulture)))} seqeron {string.Join("/", mineVals.Select(x => x.ToString("0.##", CultureInfo.InvariantCulture)))}"); }
            }
            Chk("TotalSeqs", Get("Sequences", "", "TotalSeqs"), mine.ReferenceSequences, mine.QuerySequences);
            Chk("AlignedSeqs", Get("Sequences", "", "AlignedSeqs"), mine.ReferenceAlignedSequences, mine.QueryAlignedSequences);
            Chk("TotalBases", Get("Bases", "", "TotalBases"), mine.ReferenceBases, mine.QueryBases);
            Chk("AlignedBases", Get("Bases", "", "AlignedBases"), mine.ReferenceAlignedBases, mine.QueryAlignedBases);
            foreach (var (sub, s) in new[] { ("1-to-1", mine.OneToOne), ("M-to-M", mine.ManyToMany) })
            {
                Chk(sub + " count", Get("Alignments", sub, sub), s.Count, s.Count);
                Chk(sub + " TotalLength", Get("Alignments", sub, "TotalLength"), s.ReferenceTotalLength, s.QueryTotalLength);
                Chk(sub + " AvgLength", Get("Alignments", sub, "AvgLength"), s.ReferenceAverageLength, s.QueryAverageLength);
                Chk(sub + " AvgIdentity", Get("Alignments", sub, "AvgIdentity"), s.AverageIdentity, s.AverageIdentity);
            }
            foreach (var (k, r, q) in new (string, double, double)[]
            {
                ("Breakpoints", mine.Reference.Breakpoints, mine.Query.Breakpoints), ("Relocations", mine.Reference.Relocations, mine.Query.Relocations),
                ("Translocations", mine.Reference.Translocations, mine.Query.Translocations), ("Inversions", mine.Reference.Inversions, mine.Query.Inversions),
                ("Insertions", mine.Reference.Insertions, mine.Query.Insertions), ("InsertionSum", mine.Reference.InsertionSum, mine.Query.InsertionSum),
                ("TandemInsertions", mine.Reference.TandemInsertions, mine.Query.TandemInsertions), ("TandemInsertionSum", mine.Reference.TandemInsertionSum, mine.Query.TandemInsertionSum),
            }) Chk(k, Get("Feature Estimates", "", k), r, q);
            Chk("TotalSNPs", Get("", "", "TotalSNPs"), mine.TotalSnps); Chk("TotalGSNPs", Get("", "", "TotalGSNPs"), mine.TotalGoodSnps);
            Chk("TotalIndels", Get("", "", "TotalIndels"), mine.TotalIndels); Chk("TotalGIndels", Get("", "", "TotalGIndels"), mine.TotalGoodIndels);
            Console.WriteLine($"{tag}[{name}] fields identical {same} different {diff}");
            total.TryGetValue(tag, out var t);
            total[tag] = (t.S + (diff == 0 ? 1 : 0), t.D + (diff == 0 ? 0 : 1));
        }
    }
    foreach (var (tag, t) in total) Console.WriteLine($"{tag} cases identical {t.S} different {t.D}");
    return 0;
}
