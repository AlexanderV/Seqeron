// B10 R19c (F1640-F1669): runs one row of the velvet_r19c_real_oracle corpora (tools/review/oracles/B10/velvet_r19c_real_oracle.py) through the port, as velveth (read files -> Sequences file)
// and velvetg (node graph, Pebble / Rock Band, stats.txt, LastGraph, Graph2, contigs.fa) do, and lists the outputs that differ from the real programs'. No NUnit dependency: the tests and the
// scratch harness share it.

using System.Text.Json;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

internal static class VelvetR19cRunner
{
    private static string Rc(string s) => string.Concat(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', 'a' => 't', 'c' => 'g', 'g' => 'c', 't' => 'a', _ => c }));

    private static string Canon(string s) { string r = Rc(s); return string.CompareOrdinal(s.ToUpperInvariant(), r.ToUpperInvariant()) <= 0 ? s : r; }

    internal static List<string> CanonSorted(IEnumerable<string> contigs) => contigs.Select(Canon).OrderBy(x => x, StringComparer.Ordinal).ToList();

    /// <summary>Debug hook of the scratch harness: receives (output name, text of the port) for every output compared.</summary>
    internal static Action<string, string?>? Trace { get; set; }

    private static double? Num(JsonElement vg, string name) => vg.TryGetProperty(name, out var e) && e.ValueKind == JsonValueKind.Number ? e.GetDouble() : null;

    /// <summary>The outputs of the row that differ from the real programs'; empty = all equal. A velveth refusal is expected to throw.</summary>
    internal static List<string> Diff(JsonElement row)
    {
        var diffs = new List<string>();
        var files = new List<VelvetReadFile>();
        var samReads = new List<VelvetAlignmentReads>();
        var refHeaders = new List<string>();
        foreach (var f in row.GetProperty("files").EnumerateArray())
        {
            string flag = f.GetProperty("flag").GetString()!, fmt = f.GetProperty("fmt").GetString()!;
            byte[] content = Convert.FromBase64String(f.GetProperty("b64").GetString()!);
            if (flag == "-reference") foreach (var line in System.Text.Encoding.Latin1.GetString(content).Split('\n').Where(l => l.StartsWith('>'))) refHeaders.Add(line[1..].Split(' ')[0].Split('\t')[0]);
        }

        VelvetReadSet? set = null;
        VelvetAlignmentReads? sam = null;
        Exception? refusal = null;
        try
        {
            foreach (var f in row.GetProperty("files").EnumerateArray())
            {
                string flag = f.GetProperty("flag").GetString()!, fmt = f.GetProperty("fmt").GetString()!;
                byte[] content = Convert.FromBase64String(f.GetProperty("b64").GetString()!);
                if (fmt is "sam" or "bam")
                {
                    bool paired = flag == "-shortPaired";
                    sam = fmt == "sam"
                        ? VelvetAlignmentReader.ReadSam(System.Text.Encoding.Latin1.GetString(content).Split('\n').Where(l => l.Length > 0), refHeaders, paired)
                        : VelvetAlignmentReader.ReadBam(new MemoryStream(content), refHeaders, paired);
                    continue;
                }

                int category = flag switch { "-short" => 0, "-shortPaired" => 1, "-short2" => 2, "-shortPaired2" => 3, "-long" => 4, "-longPaired" => 5, "-reference" => 6, _ => throw new InvalidOperationException(flag) };
                var format = fmt switch
                {
                    "fasta" or "fasta.gz" => VelvetReadFormat.Fasta,
                    "fastq" or "fastq.gz" => VelvetReadFormat.Fastq,
                    "raw" => VelvetReadFormat.Raw,
                    "raw.gz" => VelvetReadFormat.RawGz,
                    _ => VelvetReadFormat.Auto,
                };
                byte[]? mate = f.TryGetProperty("mate", out var m) && m.ValueKind == JsonValueKind.String ? Convert.FromBase64String(m.GetString()!) : null;
                files.Add(new VelvetReadFile(content, format, category, mate));
            }

            set = VelvetReadFiles.Read(files, emulatePackagedBzip2ForkFlush: true);
        }
        catch (Exception e) when (e is FormatException or NotSupportedException or InvalidOperationException or ArgumentException)
        {
            refusal = e;
        }


        bool realRefused = row.GetProperty("velveth_exit").GetInt32() != 0;
        if (realRefused || refusal is not null)
        {
            if (realRefused != (refusal is not null))
                diffs.Add(realRefused ? "accepted-but-refused-by-real" : "refused:" + refusal!.Message);
            return diffs;
        }

        // reads in Velvet's order: files in command-line order; sam rows have one file next to the reference
        List<string> names, seqs;
        List<int> cats;
        List<(int, int)> pairs;
        if (sam is not null)
        {
            seqs = sam.Sequences.ToList(); cats = sam.Categories.ToList(); pairs = sam.Pairs.ToList(); names = sam.Names.ToList();
            var refs0 = new List<string>();
            foreach (var f in row.GetProperty("files").EnumerateArray().Where(f => f.GetProperty("flag").GetString() == "-reference"))
                refs0.AddRange(FastaSequences(Convert.FromBase64String(f.GetProperty("b64").GetString()!)));
            set = new VelvetReadSet(refs0.Select((_, i) => refHeaders[i]).Concat(names).ToList(), refs0.Concat(seqs).ToList(), refs0.Select(_ => 6).Concat(cats).ToList(), pairs.Select(p => (p.Item1 + refs0.Count, p.Item2 + refs0.Count)).ToList());   // F1991: the pairs index the reads behind the references
        }

        string? expectedSeqs = row.GetProperty("seqs").GetString();
        if (sam is null)
        {
            Trace?.Invoke("seqs", set!.SequencesFileText());
            if (expectedSeqs is not null ? set!.SequencesFileText() != expectedSeqs : Sha(set!.SequencesFileText()) != row.GetProperty("seqs_sha256").GetString()) diffs.Add("sequences-file");
        }
        else
        {
            // the Sequences file of -sam rows: compare reads, categories and M lines (the packaged velveth keeps one M line, F1251)
            var parsed = ParseSequences(expectedSeqs!);
            var got = sam.Sequences.Select((s, i) => (sam.Names[i], sam.Categories[i], s)).ToList();
            var want = parsed.Where(p => p.Cat != 6).Select(p => (p.Name, p.Cat, p.Seq)).ToList();
            if (!got.SequenceEqual(want)) diffs.Add("sam-reads");
            var gotM = sam.Mappings.Select(m => string.Join(";", m.Select(x => x.ReferenceId + ":" + x.Position))).ToList();
            var wantM = parsed.Where(p => p.Cat != 6).Select(p => string.Join(";", p.Maps)).ToList();
            Trace?.Invoke("mlines", string.Join("\n", gotM));
            if (!gotM.SequenceEqual(wantM)) diffs.Add("sam-mlines");
        }

        var all = set!;
        bool realVelvetgRefused = row.TryGetProperty("velvetg_exit", out var vgExit) && vgExit.ValueKind == JsonValueKind.Number && vgExit.GetInt32() != 0;
        if (all.ForkFlushInsertions.Count == 0 && realVelvetgRefused)
        {
            diffs.Add("velvetg-accepted-but-refused-by-real");
            return diffs;
        }

        if (all.ForkFlushInsertions.Count > 0)
        {
            Trace?.Invoke("fork", string.Join("|", all.ForkFlushInsertions.Select(i => i.ReadsBefore + ":" + i.Text.Length + ":" + i.Text[..Math.Min(14, i.Text.Length)].Replace("\n", "\\n"))));
            // velvetg reads the Sequences file back (importReadSet): the flushed tail makes longer reads and duplicated reads
            try
            {
                var (rs, rc, rp) = VelvetReadFiles.ReadSequencesFileText(all.SequencesFileText(), refuseIrregular: true);
                all = new VelvetReadSet(rs.Select((_, i) => "r" + i).ToList(), rs, rc, rp);
            }
            catch (InvalidOperationException e)
            {
                if (!realVelvetgRefused)
                    diffs.Add("velvetg-refused:" + e.Message);
                return diffs;
            }
        }

        if (realVelvetgRefused)
        {
            diffs.Add("velvetg-accepted-but-refused-by-real");
            return diffs;
        }

        var shortIdx = new List<int>();
        var longIdx = new List<int>();
        var refIdx = new List<int>();
        var order = new List<VelvetReadKind>();
        bool leading = true;
        for (int i = 0; i < all.Sequences.Count; i++)
        {
            int cat = all.Categories[i];
            if (cat == 6 && leading) { refIdx.Add(i); order.Add(VelvetReadKind.Reference); continue; }
            leading = false;
            if (cat == 6) order.Add(VelvetReadKind.LateReference);
            else if (cat >= 4) { longIdx.Add(i); order.Add(VelvetReadKind.Long); }
            else { shortIdx.Add(i); order.Add(VelvetReadKind.Short); }
        }
        var reads = shortIdx.Select(i => all.Sequences[i]).ToList();
        var longs = longIdx.Select(i => all.Sequences[i]).ToList();
        var refs = refIdx.Select(i => all.Sequences[i]).ToList();
        var shortPos = shortIdx.Select((g, p) => (g, p)).ToDictionary(x => x.g, x => x.p);
        var longPos = longIdx.Select((g, p) => (g, p)).ToDictionary(x => x.g, x => x.p);
        var lib1 = all.Pairs.Where(p => all.Categories[p.Read1] == 1).Select(p => (shortPos[p.Read1], shortPos[p.Read2])).ToList();
        var lib2 = all.Pairs.Where(p => all.Categories[p.Read1] == 3).Select(p => (shortPos[p.Read1], shortPos[p.Read2])).ToList();
        var longPairs = all.Pairs.Where(p => all.Categories[p.Read1] == 5).Select(p => (longPos[p.Read1], longPos[p.Read2])).ToList();

        var vg = row.GetProperty("vg");
        // F1993: a -short2 read or the lone last read of an odd -shortPaired2 run belongs to library 2 through its category (coverage category, stats.txt counts) without a mate
        var pairedGlobal = all.Pairs.SelectMany(p => new[] { p.Read1, p.Read2 }).ToHashSet();
        var unpaired2 = shortIdx.Where(g => all.Categories[g] is 2 or 3 && !pairedGlobal.Contains(g)).Select(g => shortPos[g]).ToList();
        var libs = new List<PebbleLibrary>();
        if (lib1.Count > 0 || lib2.Count > 0 || unpaired2.Count > 0)
            libs.Add(new PebbleLibrary(lib1, Num(vg, "ins1"), Num(vg, "sd1")));
        if (lib2.Count > 0 || unpaired2.Count > 0)
            libs.Add(new PebbleLibrary(lib2, Num(vg, "ins2"), Num(vg, "sd2"), UnpairedReads: unpaired2));

        PebbleLongReadLibrary? longLib = longPairs.Count > 0 ? new PebbleLongReadLibrary(longPairs, Num(vg, "ins_long"), Num(vg, "sd_long")) : null;
        var expCov = vg.GetProperty("exp_cov");
        string cut = vg.GetProperty("cov_cutoff").GetString()!;
        var report = new VelvetRunReport { ExportFiles = true, ReferenceHeaders = refs.Count > 0 ? refIdx.Select(i => all.Names[i]).ToList() : null };
        var contigs = SequenceAssembler.ResolveRepeatsWithLibraries(reads, libs, row.GetProperty("k").GetInt32(),
            expCov.ValueKind == JsonValueKind.String ? null : expCov.GetDouble(),
            minPairCount: (int?)Num(vg, "min_pair") ?? 5, minContigLength: vg.GetProperty("minlen").GetInt32(), cleanGraph: true,
            coverageCutoff: cut == "auto" ? 0 : double.Parse(cut, System.Globalization.CultureInfo.InvariantCulture), autoCoverageCutoff: cut == "auto", coverageMask: vg.GetProperty("mask").GetInt32(),
            longReads: longs.Count > 0 ? longs : null, longMultCutoff: (int?)Num(vg, "long_mult") ?? 2, longCoverageCutoff: Num(vg, "long_cov") ?? -1,
            references: refs.Count > 0 ? refs : null, longReadLibrary: longLib, report: report, emulatePackagedVelvetgUnguardedRead: true, readOrder: order, velvethHashLength: row.GetProperty("k").GetInt32() % 2 == 0,
            readMappings: sam?.Mappings.Select(m => (IReadOnlyList<(int ReferenceId, long Position)>?)m).ToList());

        Trace?.Invoke("contigs", string.Join("\n", CanonSorted(contigs)));
        if (!CanonSorted(contigs).SequenceEqual(CanonSorted(row.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!)))) diffs.Add("contigs");
        void CheckSha(string name, string? got)
        {
            Trace?.Invoke(name, got);
            string? want = row.GetProperty(name + "_sha256").GetString();
            if ((got is null ? null : Sha(got)) != want) diffs.Add(name);
        }

        void Check(string name, string? got)
        {
            var want = row.GetProperty(name).GetString();
            Trace?.Invoke(name, got);
            if (got != want) diffs.Add(name);
        }

        Check("stats", report.StatsText);
        CheckSha("lastgraph", report.LastGraphText);
        CheckSha("graph2", report.Graph2Text);
        return diffs;
    }

    /// <summary>
    /// The Rock Band default-route gate (F1654, flipped in R21a): for a row of one unpaired short library and <c>-long</c> reads with a numeric <c>-exp_cov</c> and <c>-cov_cutoff</c> and no mask, whether
    /// <see cref="SequenceAssembler.ResolveRepeatsWithLongReads"/> with its default route (no <c>velvetGraph</c> argument) gives the contigs of the real velvetg, and whether the explicit <c>velvetGraph: true</c> does; null = row not eligible.
    /// </summary>
    internal static (bool DefaultRoute, bool NodeRoute, bool NumericOptions)? RockBandRoutes(JsonElement row)
    {
        var files = row.GetProperty("files").EnumerateArray().ToList();
        var vg = row.GetProperty("vg");
        int k = row.GetProperty("k").GetInt32();
        if (files.Count != 2 || files[0].GetProperty("flag").GetString() != "-short" || files[1].GetProperty("flag").GetString() != "-long" || k % 2 == 0 || vg.GetProperty("mask").GetInt32() != 0)
            return null;
        bool numeric = vg.GetProperty("exp_cov").ValueKind != JsonValueKind.String && vg.GetProperty("cov_cutoff").GetString() != "auto";
        var set = VelvetReadFiles.Read(files.Select(f => new VelvetReadFile(Convert.FromBase64String(f.GetProperty("b64").GetString()!),
            f.GetProperty("fmt").GetString()! switch { "fasta" or "fasta.gz" => VelvetReadFormat.Fasta, "fastq" or "fastq.gz" => VelvetReadFormat.Fastq, "raw" => VelvetReadFormat.Raw, "raw.gz" => VelvetReadFormat.RawGz, _ => VelvetReadFormat.Auto },
            f.GetProperty("flag").GetString() == "-short" ? 0 : 4)));
        var shorts = Enumerable.Range(0, set.Sequences.Count).Where(i => set.Categories[i] == 0).Select(i => set.Sequences[i]).ToList();
        var longs = Enumerable.Range(0, set.Sequences.Count).Where(i => set.Categories[i] == 4).Select(i => set.Sequences[i]).ToList();
        var want = CanonSorted(row.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!));
        int minLength = vg.GetProperty("minlen").GetInt32();
        double? expCov = vg.GetProperty("exp_cov").ValueKind == JsonValueKind.String ? null : vg.GetProperty("exp_cov").GetDouble();
        string cutText = vg.GetProperty("cov_cutoff").GetString()!;
        double cutoff = cutText == "auto" ? 0 : double.Parse(cutText, System.Globalization.CultureInfo.InvariantCulture);
        int mult = (int?)Num(vg, "long_mult") ?? 2;
        double longCov = Num(vg, "long_cov") ?? -1;
        bool Run(bool explicitNode)
        {
            try
            {
                var got = explicitNode
                    ? SequenceAssembler.ResolveRepeatsWithLongReads(shorts, longs, k, expCov, mult, minLength, longCov, cutoff, cleanGraph: true, velvetGraph: true, autoCoverageCutoff: cutText == "auto")
                    : SequenceAssembler.ResolveRepeatsWithLongReads(shorts, longs, k, expCov, mult, minLength, longCov, cutoff, cleanGraph: true, autoCoverageCutoff: cutText == "auto");
                return CanonSorted(got).SequenceEqual(want);
            }
            catch (Exception e) when (e is ArgumentException or InvalidOperationException)
            {
                return false;
            }
        }

        return (Run(false), Run(true), numeric);
    }

    internal static string Sha(string text) => Convert.ToHexStringLower(System.Security.Cryptography.SHA256.HashData(System.Text.Encoding.UTF8.GetBytes(text)));

    private static IEnumerable<string> FastaSequences(byte[] content)
    {
        var sb = new System.Text.StringBuilder();
        bool any = false;
        foreach (var line in System.Text.Encoding.Latin1.GetString(content).Split('\n'))
        {
            if (line.StartsWith('>'))
            {
                if (any)
                    yield return sb.ToString();
                sb.Clear();
                any = true;
            }
            else
            {
                sb.Append(line.Trim());
            }
        }

        if (any) yield return sb.ToString();
    }

    private static List<(string Name, int Cat, string Seq, List<string> Maps)> ParseSequences(string text)
    {
        var rows = new List<(string, int, string, List<string>)>();
        string name = "", seq = ""; int cat = 0; bool open = false; var maps = new List<string>();
        foreach (var line in text.Split('\n'))
        {
            if (line.StartsWith('>'))
            {
                if (open)
                    rows.Add((name, cat, seq, maps));
                maps = [];
                var p = line[1..].Split('\t');
                name = p[0];
                cat = int.Parse(p[2]);
                seq = "";
                open = true;
            }
            else if (line.StartsWith("M\t") && open)
            {
                var q = line.Split('\t');
                maps.Add(q[1] + ":" + q[2]);
            }
            else if (!line.StartsWith('M') && open)
            {
                seq += line;
            }
        }

        if (open) rows.Add((name, cat, seq, maps));
        return rows;
    }
}
