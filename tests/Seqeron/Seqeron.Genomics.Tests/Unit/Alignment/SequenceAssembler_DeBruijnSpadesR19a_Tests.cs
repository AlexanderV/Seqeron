// ASSEMBLY-DBG-001 R19a (F1430-F1479) - SPAdes contig libraries (--trusted-contigs) and mate-pair libraries mapped by the BWA-mem mapper (--mp), real spades 3.15.5 as oracle.
//  F1430-F1439: trusted contigs: graph construction (the contig (k+1)-mers join the graph of every k without coverage), HybridLibrariesAligning for TrustedContigs (BasicSequenceMapper, LongReadMapper,
//               GappedPathExtractorForTrustedContigs, MappingPathFixer::TryCloseGap, MergePaths), PathExtend (LongReadsUniqueEdgeAnalyzer, TrustedContigsExtensionChooser in a SimpleExtender before the paired-end
//               extenders, the unique-edge storages of long-read libraries, LongReadsLibConnectionCondition + ExtensionChooser2015 scaffolding extender), spades.py contig preprocessing (break at 10 N).
//  F1450-F1459: the mate-pairs library type (--mp): not graph-constructable, mapped by the BWA-mem mapper (BWAReadMapper over mem_align1), lrand48 stream of the process.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R19a addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: ablab/spades tag v3.15.5 assembler/src (common/stages/construction.cpp, projects/spades/{hybrid_aligning,pair_info_count}.cpp, common/modules/alignment/{long_read_mapper,bwa_index,bwa_sequence_mapper,sequence_mapper}.*,
//         common/modules/path_extend/{extension_chooser.hpp,path_extenders.cpp,pe_utils.hpp,pipeline/{launcher,extenders_logic,launch_support}.cpp,scaffolder2015/*}, common/assembly_graph/{graph_support/scaff_supplementary.*,paths/bidirectional_path.hpp},
//         spades_pipeline/{support.py break_scaffolds, scripts/preprocess_contigs.py}), read as text.
// Oracles: the real spades 3.15.5 binary (tools/review/oracles/B10/spades_longlib_real.py, spades_mp_bwa_real.py; before_rr.fasta, contigs.fasta, scaffolds.fasta, unique-edge storage counters, final.lib_data).

using System.Text.Json;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;
using R11 = Seqeron.Genomics.Tests.Unit.Alignment.SequenceAssembler_DeBruijnSpadesR11_Tests;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_DeBruijnSpadesR19a_Tests
{
    private static readonly SpadesSimplificationOptions KmerIndexOptions = new() { CorrectMismatches = true, EdgeIdOrder = SpadesEdgeIdOrder.KmerIndex };

    private static string Canonical(string s) => string.CompareOrdinal(s, R11.Rc(s)) <= 0 ? s : R11.Rc(s);

    private static List<string> CanonicalSorted(IEnumerable<string> seqs) => seqs.Select(Canonical).OrderBy(x => x, StringComparer.Ordinal).ToList();

    private static List<string> StrArray(JsonElement e) => e.EnumerateArray().Select(x => x.GetString()!).ToList();

    private static string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', 'N' => 'N', _ => 'A' }).ToArray());

    /// <summary>The reads of a row; the mate-pair rows have their own read length per library (<c>readLengths</c>).</summary>
    internal static List<string> Reads(JsonElement row)
    {
        string genome = row.GetProperty("genome").GetString()!;
        int rl = row.GetProperty("readLength").GetInt32();
        var rls = row.TryGetProperty("readLengths", out var el) ? el.EnumerateArray().Select(x => x.GetInt32()).ToList() : null;
        var edits = row.GetProperty("edits");
        var reads = new List<string>();
        int i = 0;
        foreach (var code in row.GetProperty("reads").EnumerateArray())
        {
            int c = code.GetInt32();
            var seg = genome.Substring(c >> 1, rls?[i] ?? rl).ToCharArray();
            if (edits.TryGetProperty(i.ToString(), out var e))
                foreach (var ed in e.EnumerateArray()) seg[ed[0].GetInt32()] = ed[1].GetString()![0];
            string read = new(seg);
            reads.Add((c & 1) == 1 ? R11.Rc(read) : read);
            i++;
        }

        return reads;
    }

    internal static List<SpadesPairedLibrary> Libs(JsonElement row, SpadesLibraryType? forceMate = null)
    {
        var libs = new List<SpadesPairedLibrary>();
        foreach (var l in row.GetProperty("libs").EnumerateArray())
        {
            var idx = l.GetProperty("idx").EnumerateArray().Select(j => j.GetInt32()).ToList();
            string type = l.TryGetProperty("type", out var te) ? te.GetString()! : "pe";
            var lt = type == "mp" ? forceMate ?? SpadesLibraryType.MatePairs : SpadesLibraryType.PairedEnd;
            var orient = l.TryGetProperty("orient", out var oe) && oe.GetString() == "rf" ? SpadesLibraryOrientation.ReverseForward : SpadesLibraryOrientation.ForwardReverse;
            libs.Add(new SpadesPairedLibrary(l.GetProperty("insert").GetDouble(), l.GetProperty("sd").GetDouble(), orient,
                Enumerable.Range(idx[0], idx[1] - idx[0]).Select(j => (2 * j, 2 * j + 1)).ToList(), lt));
        }

        return libs;
    }

    /// <summary>The contigs of a trusted-contig row: genome intervals (reverse-complemented when <c>strand</c> is 1) with the listed substitutions / runs of N.</summary>
    internal static List<string> Contigs(JsonElement row)
    {
        string genome = row.GetProperty("genome").GetString()!;
        var contigs = new List<string>();
        if (row.TryGetProperty("contigSeqs", out var seqs) && seqs.ValueKind == JsonValueKind.Array)
            return seqs.EnumerateArray().Select(x => x.GetString()!).ToList();
        foreach (var c in row.GetProperty("contigIn").EnumerateArray())
        {
            var seg = genome.Substring(c.GetProperty("start").GetInt32(), c.GetProperty("length").GetInt32()).ToCharArray();
            foreach (var ed in c.GetProperty("edits").EnumerateArray())
            {
                string t = ed[1].GetString()!;
                for (int q = 0; q < t.Length; q++) seg[ed[0].GetInt32() + q] = t[q];
            }

            string s = new(seg);
            contigs.Add(c.GetProperty("strand").GetInt32() == 1 ? Rc(s) : s);
        }

        return contigs;
    }

    private static void AssertUniqueStorages(JsonElement row, SpadesPathExtendResult res, string id)
    {
        if (!row.GetProperty("log").TryGetProperty("unique", out var uq) || uq.GetArrayLength() == 0) return;
        var want = uq.EnumerateArray().Select(u => (Cut: u[0].GetInt32(), N: u[2].GetInt32(), L: u[3].GetInt64(), T: u[4].GetInt64())).ToList();
        var len = res.Distances.PairInfo.Edges.ToDictionary(e => e.Id, e => (long)e.Length);
        long total = len.Values.Sum();
        Assert.That(res.UniqueEdgeStorages.Select(u => (Cut: u.MinLength, N: u.Edges.Count, L: u.Edges.Sum(e => len[e]), T: total)).ToList(), Is.EqualTo(want), id + " unique-edge storages");
    }

    // ------------------------------------------------------------------ preprocessing (spades.py)
    [Test]
    public void PreprocessContig_BreaksAtRunsOfTenN_AndTurnsOtherNIntoA()
    {
        // support.break_scaffolds(file, 10, replace_char='A') of preprocess_contigs.py
        Assert.That(PreprocessContig("ACGT" + new string('N', 10) + "TTGA"), Is.EqualTo(new[] { "ACGT", "TTGA" }));
        Assert.That(PreprocessContig("ACGT" + new string('N', 9) + "TTGA"), Is.EqualTo(new[] { "ACGT" + new string('A', 9) + "TTGA" }), "a run of 9 N is not a break");
        Assert.That(PreprocessContig("ACNGT"), Is.EqualTo(new[] { "ACAGT" }));
        Assert.That(PreprocessContig(new string('N', 12) + "ACGT"), Is.EqualTo(new[] { "ACGT" }), "no empty piece before a leading break");
        Assert.That(PreprocessContig("ACGT" + new string('N', 12)), Is.EqualTo(new[] { "ACGT" }));
        Assert.That(PreprocessContig("ACGTNNNNNNNNNNNNACGTNNNNNNNNNNACG"), Is.EqualTo(new[] { "ACGT", "ACGT", "ACG" }));
        Assert.That(PreprocessContig(""), Is.Empty);
        Assert.That(PreprocessContig("acgtRYn"), Is.EqualTo(new[] { "ACGTAAA" }), "case folded; other characters become A");
    }

    // ------------------------------------------------------------------ trusted contigs
    [Test]
    public void TrustedContigs_RealBinaryRows_BeforeRrContigsAndScaffoldsEqual_AndEveryKnobMatters()
    {
        var variants = new (string Name, SpadesPathExtendOptions Options)[]
        {
            ("weight priority 1.0 (no dominance)", new SpadesPathExtendOptions { ContigsLongReads = new SpadesLongReadsOptions(0.0, 1.0, 2.0, 0) }),
            ("unique edge priority 1.0", new SpadesPathExtendOptions { ContigsLongReads = new SpadesLongReadsOptions(0.0, 1.5, 1.0, 0) }),
            ("filtering 1000", new SpadesPathExtendOptions { ContigsLongReads = new SpadesLongReadsOptions(1000.0, 1.5, 2.0, 0) }),
            ("max repeat length 0", new SpadesPathExtendOptions { MaxRepeatLength = 0 }),
            ("min significant overlap 100000", new SpadesPathExtendOptions { ContigsLongReads = new SpadesLongReadsOptions(0.0, 1.5, 2.0, 100000) }),
            ("no scaffolding", new SpadesPathExtendOptions { Scaffolding = false }),
        };
        var changed = variants.ToDictionary(v => v.Name, _ => 0);
        int rows = 0, joined = 0, withoutContigs = 0, rcContig = 0, multiK = 0, twoLibs = 0, withN = 0, withSubstitution = 0, storages = 0;
        var modes = new Dictionary<string, int>();
        foreach (var row in R11.ResourceRows("spades_r19a_longlib_real.jsonl"))
        {
            string id = $"row {row.GetProperty("id").GetInt32()} ({row.GetProperty("source").GetString()})";
            var contigs = Contigs(row);
            var libs = new[] { new SpadesContigLibrary(contigs) };
            var dist = AssembleDeBruijnSpadesDistances(Reads(row), R11.Ks(row), Libs(row), null, null, false, KmerIndexOptions, contigLibraries: libs);
            var res = ExtendSpadesPaths(dist);
            Assert.That(CanonicalSorted(dist.PairInfo.Assembly.Contigs), Is.EqualTo(CanonicalSorted(StrArray(row.GetProperty("beforeRr")))), id + " before_rr");
            Assert.That(CanonicalSorted(res.Contigs.Select(c => c.Sequence)), Is.EqualTo(CanonicalSorted(StrArray(row.GetProperty("contigs")))), id + " contigs.fasta");
            Assert.That(CanonicalSorted(res.Scaffolds.Select(c => c.Sequence)), Is.EqualTo(CanonicalSorted(StrArray(row.GetProperty("scaffolds")))), id + " scaffolds.fasta");
            Assert.That(res.Contigs.Select(c => c.Sequence.Length), Is.EqualTo(StrArray(row.GetProperty("contigs")).Select(c => c.Length)), id + " contig order by length");
            AssertUniqueStorages(row, res, id);
            Assert.That(res.UniqueEdgeStorages, Has.Count.EqualTo(2), id + ": the main storage and the long-read storage (500, 0.5)");
            Assert.That(dist.PairInfo.ContigLibraries, Has.Count.EqualTo(1));
            Assert.That(dist.PairInfo.ContigLibraries[0].Library, Is.EqualTo(row.GetProperty("libs").GetArrayLength()), "library index follows the paired libraries");

            var noContigs = AssembleDeBruijnSpadesPathExtend(Reads(row), R11.Ks(row), Libs(row), null, null, false, KmerIndexOptions);
            if (!CanonicalSorted(noContigs.Scaffolds.Select(c => c.Sequence)).SequenceEqual(CanonicalSorted(StrArray(row.GetProperty("scaffolds"))))
                || !CanonicalSorted(noContigs.Contigs.Select(c => c.Sequence)).SequenceEqual(CanonicalSorted(StrArray(row.GetProperty("contigs"))))
                || !CanonicalSorted(noContigs.Distances.PairInfo.Assembly.Contigs).SequenceEqual(CanonicalSorted(StrArray(row.GetProperty("beforeRr"))))) withoutContigs++;
            foreach (var (name, options) in variants)
            {
                var other = ExtendSpadesPaths(dist, options);
                if (!CanonicalSorted(other.Scaffolds.Select(c => c.Sequence)).SequenceEqual(CanonicalSorted(StrArray(row.GetProperty("scaffolds")))) || !CanonicalSorted(other.Contigs.Select(c => c.Sequence)).SequenceEqual(CanonicalSorted(StrArray(row.GetProperty("contigs"))))) changed[name]++;
            }

            if (res.Contigs.Count < StrArray(row.GetProperty("beforeRr")).Count) joined++;
            if (row.GetProperty("contigIn").EnumerateArray().Any(c => c.GetProperty("strand").GetInt32() == 1)) rcContig++;
            if (R11.Ks(row).Length > 1) multiK++;
            if (row.GetProperty("libs").GetArrayLength() > 1) twoLibs++;
            if (contigs.Any(c => c.Contains('N'))) withN++;
            if (row.GetProperty("contigIn").EnumerateArray().Any(c => c.GetProperty("edits").GetArrayLength() > 0 && !c.GetProperty("edits")[0][1].GetString()!.StartsWith('N'))) withSubstitution++;
            storages += res.UniqueEdgeStorages.Count;
            string mode = row.GetProperty("mode").GetString()!;
            modes[mode] = modes.GetValueOrDefault(mode) + 1;
            rows++;
        }

        TestContext.Out.WriteLine("rows by mode: " + string.Join(", ", modes.Select(kv => $"{kv.Key} {kv.Value}")) + "; mutations changing the output of real rows: " + string.Join("; ", changed.Select(kv => $"{kv.Key} {kv.Value}/{rows}")) + $"; rows the contigs change {withoutContigs}");
        Assert.That(rows, Is.EqualTo(26));
        Assert.That(joined, Is.GreaterThanOrEqualTo(14), "rows where the contigs joined edges (fewer contigs than before_rr)");
        Assert.That(withoutContigs, Is.GreaterThanOrEqualTo(12), "rows whose before_rr, contigs or scaffolds the contig library changes (the same reads without the library give another result)");
        Assert.That(rcContig, Is.GreaterThanOrEqualTo(8));
        Assert.That(multiK, Is.GreaterThanOrEqualTo(4));
        Assert.That(twoLibs, Is.GreaterThanOrEqualTo(2));
        Assert.That(withN, Is.GreaterThanOrEqualTo(4), "contigs with runs of N (spades.py breaks them)");
        Assert.That(withSubstitution, Is.GreaterThanOrEqualTo(3), "contigs with substituted bases (their (k+1)-mers are not in the reads)");
        Assert.That(storages, Is.EqualTo(52));
        Assert.That(changed["weight priority 1.0 (no dominance)"] + changed["unique edge priority 1.0"] + changed["filtering 1000"] + changed["min significant overlap 100000"] + changed["max repeat length 0"], Is.GreaterThanOrEqualTo(5), "the long-read parameters matter");
        Assert.That(changed["filtering 1000"], Is.GreaterThanOrEqualTo(5), "a minimal weight no contig reaches stops the long-read extender");
    }

    [Test]
    public void ContigLibraries_UntrustedAndSingleCell_AreAccepted_UnknownTypeIsRejected()
    {
        var row = R11.ResourceRows("spades_r19a_longlib_real.jsonl").First();
        var reads = Reads(row);
        var contigs = Contigs(row);
        // R26a (F2400): --untrusted-contigs is ported (GAligner); it does not change the graph construction, so the contig paths are alignment paths of weight >= 1
        var untrusted = AssembleDeBruijnSpadesPairInfo(reads, R11.Ks(row), Libs(row), null, null, false, KmerIndexOptions, contigLibraries: new[] { new SpadesContigLibrary(contigs, SpadesContigLibraryType.Untrusted) });
        Assert.That(untrusted.ContigLibraries.Single().Type, Is.EqualTo(SpadesContigLibraryType.Untrusted));
        Assert.That(untrusted.ContigLibraries.Single().Paths, Is.Not.Empty.And.All.Matches<SpadesContigPath>(p => p.Weight >= 1 && p.Gaps.All(g => g == 0)));
        Assert.DoesNotThrow(() => AssembleDeBruijnSpadesPathExtend(reads, R11.Ks(row), Libs(row), null, null, false, KmerIndexOptions, mode: SpadesAssemblyMode.SingleCell, contigLibraries: new[] { new SpadesContigLibrary(contigs) }));
        Assert.DoesNotThrow(() => AssembleDeBruijnSpadesPathExtend(reads, R11.Ks(row), Libs(row), null, null, false, KmerIndexOptions, mode: SpadesAssemblyMode.SingleCell, contigLibraries: new[] { new SpadesContigLibrary(contigs, SpadesContigLibraryType.Untrusted) }));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpadesPairInfo(reads, R11.Ks(row), Libs(row), null, null, false, KmerIndexOptions, contigLibraries: new[] { new SpadesContigLibrary(contigs, (SpadesContigLibraryType)9) }));
    }

    [Test]
    public void TrustedContigs_ReachTheGraph_WithoutCoverage_AndAreMappedOnTheFinalGraph()
    {
        var row = R11.ResourceRows("spades_r19a_longlib_real.jsonl").First(r => r.GetProperty("source").GetString() == "ll_subst");
        var contigs = Contigs(row);
        var plain = AssembleDeBruijnSpadesPairInfo(Reads(row), R11.Ks(row), Libs(row), null, null, false, KmerIndexOptions);
        var withLib = AssembleDeBruijnSpadesPairInfo(Reads(row), R11.Ks(row), Libs(row), null, null, false, KmerIndexOptions, contigLibraries: new[] { new SpadesContigLibrary(contigs) });
        Assert.That(plain.ContigLibraries, Is.Empty);
        Assert.That(withLib.ContigLibraries, Has.Count.EqualTo(1));
        var paths = withLib.ContigLibraries[0].Paths;
        Assert.That(paths, Is.Not.Empty);
        // every path follows the edges of the final graph: consecutive edges are adjacent unless a gap (a closed or declared one) separates them
        var byId = withLib.Edges.ToDictionary(e => e.Id);
        int k = withLib.Edges[0].Sequence.Length - withLib.Edges[0].Length;
        foreach (var p in paths)
        {
            Assert.That(p.Gaps[0], Is.Zero);
            for (int i = 1; i < p.Edges.Count; i++)
            {
                var a = byId[p.Edges[i - 1]];
                var b = byId[p.Edges[i]];
                if (p.Gaps[i] == 0) Assert.That(a.Sequence[^k..], Is.EqualTo(b.Sequence[..k]), "adjacent edges share the vertex");
            }
        }

        // the contigs add k-mers without coverage: the graph with the library contains edges of coverage 0 or the same edges (the substituted bases are new k-mers)
        Assert.That(withLib.Edges.Count, Is.GreaterThanOrEqualTo(plain.Edges.Count));
    }

    // ------------------------------------------------------------------ mate-pair libraries mapped by BWA-mem
    [Test]
    public void MatePairs_RealBinaryRows_BeforeRrContigsScaffoldsInsertSizesAndStoragesEqual()
    {
        int rows = 0, shortReads = 0, rf = 0, fr = 0, multiK = 0, twoMate = 0, differAsHq = 0, joined = 0, bwaPasses = 0;
        foreach (var row in R11.ResourceRows("spades_r19a_mpbwa_real.jsonl"))
        {
            string id = $"row {row.GetProperty("id").GetInt32()} ({row.GetProperty("source").GetString()})";
            var reads = Reads(row);
            var dist = AssembleDeBruijnSpadesDistances(reads, R11.Ks(row), Libs(row), null, null, false, KmerIndexOptions);
            var res = ExtendSpadesPaths(dist);
            Assert.That(CanonicalSorted(dist.PairInfo.Assembly.Contigs), Is.EqualTo(CanonicalSorted(StrArray(row.GetProperty("beforeRr")))), id + " before_rr");
            Assert.That(CanonicalSorted(res.Contigs.Select(c => c.Sequence)), Is.EqualTo(CanonicalSorted(StrArray(row.GetProperty("contigs")))), id + " contigs.fasta");
            Assert.That(CanonicalSorted(res.Scaffolds.Select(c => c.Sequence)), Is.EqualTo(CanonicalSorted(StrArray(row.GetProperty("scaffolds")))), id + " scaffolds.fasta");
            AssertUniqueStorages(row, res, id);
            var wantLibs = row.GetProperty("libData").EnumerateArray().ToList();
            Assert.That(dist.PairInfo.Libraries, Has.Count.EqualTo(wantLibs.Count), id);
            for (int i = 0; i < wantLibs.Count; i++)
            {
                Assert.That(dist.PairInfo.Libraries[i].Estimate!.Mean, Is.EqualTo(wantLibs[i].GetProperty("mean").GetDouble()).Within(0.01), id + $" lib {i} insert size mean");
                Assert.That(dist.PairInfo.Libraries[i].Estimate!.Deviation, Is.EqualTo(wantLibs[i].GetProperty("deviation").GetDouble()).Within(0.01), id + $" lib {i} deviation");
            }

            var mpLibs = row.GetProperty("libs").EnumerateArray().Where(l => l.GetProperty("type").GetString() == "mp").ToList();
            if (mpLibs.Any(l => l.GetProperty("readLength").GetInt32() < R11.Ks(row)[^1] + 1)) shortReads++;
            if (mpLibs.Any(l => l.GetProperty("orient").GetString() == "rf")) rf++;
            if (mpLibs.Any(l => l.GetProperty("orient").GetString() == "fr")) fr++;
            if (mpLibs.Count > 1) twoMate++;
            if (R11.Ks(row).Length > 1) multiK++;
            if (res.Contigs.Count < StrArray(row.GetProperty("beforeRr")).Count) joined++;
            bwaPasses += mpLibs.Count;

            // the same reads with the library declared hq-mate-pairs: the reads join the graph and the usual mapper maps them (not the real run)
            var asHq = AssembleDeBruijnSpadesPathExtend(reads, R11.Ks(row), Libs(row, SpadesLibraryType.HighQualityMatePairs), null, null, false, KmerIndexOptions);
            if (!CanonicalSorted(asHq.Scaffolds.Select(c => c.Sequence)).SequenceEqual(CanonicalSorted(StrArray(row.GetProperty("scaffolds")))) ||
                !CanonicalSorted(asHq.Distances.PairInfo.Assembly.Contigs).SequenceEqual(CanonicalSorted(StrArray(row.GetProperty("beforeRr"))))) differAsHq++;
            rows++;
        }

        TestContext.Out.WriteLine($"rows {rows}: mate reads shorter than k+1 {shortReads}, rf {rf}, fr {fr}, two mate libraries {twoMate}, several k {multiK}, joined {joined}, as hq-mate-pairs differs {differAsHq}");
        Assert.That(rows, Is.EqualTo(21));
        Assert.That(shortReads, Is.GreaterThanOrEqualTo(3), "reads shorter than k (is_short alignments)");
        Assert.That(rf, Is.GreaterThanOrEqualTo(8));
        Assert.That(fr, Is.GreaterThanOrEqualTo(3));
        Assert.That(twoMate, Is.GreaterThanOrEqualTo(4));
        Assert.That(multiK, Is.GreaterThanOrEqualTo(5));
        Assert.That(joined, Is.GreaterThanOrEqualTo(15), "rows where the mate pairs joined edges");
        Assert.That(bwaPasses, Is.GreaterThanOrEqualTo(25));
        Assert.That(differAsHq, Is.GreaterThanOrEqualTo(10), "mate-pair reads in the graph and the k-mer mapper change the result: the --mp type matters");
    }

    [Test]
    public void PairedEnd_ReadsShorterThanK_AreMappedWithBwa_InsteadOfThrowing()
    {
        // a paired-end library of 20-base reads next to single reads that build the graph (spades.py would use reads of at least k + 1 for the graph): ChooseProperMapper maps the library with the BWA-mem mapper
        var rng = new Random(11);
        string RandomSeq(int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string genome = RandomSeq(6000);
        var reads = new List<string>();
        for (int i = 0; i < 1500; i++) { int s = rng.Next(0, genome.Length - 100); reads.Add(genome.Substring(s, 100)); }
        var pairs = new List<(int, int)>();
        for (int i = 0; i < 1200; i++)
        {
            int ins = 300 + rng.Next(-20, 21);
            int s = rng.Next(0, genome.Length - ins);
            reads.Add(genome.Substring(s, 40));
            reads.Add(Rc(genome.Substring(s + ins - 40, 40)));
            pairs.Add((reads.Count - 2, reads.Count - 1));
        }

        // the 100-base reads are a library of their own (--s1): as the single reads of the paired library (-1 -2 -s) they would make its read length 100 >= k (real spades 3.15.5 then maps 0 pairs)
        var lib = new SpadesPairedLibrary(300, 20, SpadesLibraryOrientation.ForwardReverse, pairs) { SeparateSingleReadLibrary = true };
        var info = AssembleDeBruijnSpadesPairInfo(reads, new[] { 55 }, new[] { lib }, null, null, false, KmerIndexOptions);
        Assert.That(info.Libraries, Has.Count.EqualTo(1));
        Assert.That(info.Libraries[0].TotalPairs, Is.EqualTo(1200));
        // the reads of 40 bases are shorter than k = 55: the pairs map with BWA (PairedEnd, unmerged_read_length < k) and give an insert size near 300
        Assert.That(info.Libraries[0].MappedPairs, Is.GreaterThan(100));
        Assert.That(info.Libraries[0].Estimate!.Mean, Is.EqualTo(300).Within(15));
    }

    // ------------------------------------------------------------------ hand-derived units of the long-read extension chooser
    /// <summary>k = 3; A = TTAGGT enters the vertex GGT, B = GGTCAA and C = GGTACC leave it (edges 0, 2, 4; the odd ids are the conjugates); paths [A, B] twice and [A, C] once (weight 1 each, both strands).</summary>
    private static (SequenceAssembler.PeCore.PeGraph G, SequenceAssembler.PeCore.PeCoverMap Map) ToyGraphWithThreeContigPaths()
    {
        const string a = "TTAGGT", b = "GGTCAA", c = "GGTACC";
        var edges = new[]
        {
            new SpadesGraphEdge(0, 1, a, 3, 10), new SpadesGraphEdge(1, 0, Rc(a), 3, 10),
            new SpadesGraphEdge(2, 3, b, 3, 10), new SpadesGraphEdge(3, 2, Rc(b), 3, 10),
            new SpadesGraphEdge(4, 5, c, 3, 10), new SpadesGraphEdge(5, 4, Rc(c), 3, 10),
        };
        var g = new SequenceAssembler.PeCore.PeGraph(new SequenceAssembler.SpadesDeGraph(edges));
        var container = new SequenceAssembler.PeCore.PeContainer();
        foreach (var path in new[] { new[] { 0, 2 }, new[] { 0, 2 }, new[] { 0, 4 } })
        {
            var p = new SequenceAssembler.PeCore.PePath(g);
            foreach (int e in path) p.PushBack(e);
            container.Add(p);
        }

        var map = new SequenceAssembler.PeCore.PeCoverMap();
        map.AddPaths(container, false);
        return (g, map);
    }

    [Test]
    public void TrustedContigsChooser_HandDerivedWeights_EveryParameterDecides()
    {
        var (g, map) = ToyGraphWithThreeContigPaths();
        List<(int Edge, int Distance, string? Sequence)> Choose(double filtering, double weightPriority, double uniquePriority, long minOverlap = 0, long maxRepeat = 8000)
        {
            var chooser = new SequenceAssembler.PeLong.TrustedContigsChooser(g, map, filtering, weightPriority, uniquePriority, minOverlap, maxRepeat, false);
            var query = new SequenceAssembler.PeCore.PePath(g);
            query.PushBack(0);
            return chooser.Filter(query);
        }

        // A is followed by B in two contig paths and by C in one. LongReadsUniqueEdgeAnalyzer.SignificantlyDiffWeights(2, 1) = false for filtering 0 / unique_edge_priority 2.0 (both weights exceed the filter and
        // 2 > 2 * 1 fails): the paths are inconsistent after A, so A is not unique and the matched prefix has privilege 1: weights B = 2, C = 1.
        Assert.That(Choose(0.0, 1.5, 2.0).Select(x => x.Edge), Is.EqualTo(new[] { 2 }), "2 > 1.5 * 1: B dominates");
        Assert.That(Choose(0.0, 2.5, 2.0).Select(x => x.Edge), Is.EqualTo(new[] { 2, 4 }), "2 <= 2.5 * 1: both stay, no extension");
        // filtering 3 is above both weights: the analyzer treats the branches as clearly different (SignificantlyDiffWeights returns true), A is unique, the privilege of a unique matched edge is 3: weights 6 : 3
        Assert.That(Choose(3.0, 1.5, 2.0).Select(x => x.Edge), Is.EqualTo(new[] { 2 }), "6 >= 3 and 6 > 1.5 * 3");
        Assert.That(Choose(7.0, 1.5, 2.0), Is.Empty, "the best weight 6 is below filtering 7");
        Assert.That(Choose(3.0, 2.5, 2.0).Select(x => x.Edge), Is.EqualTo(new[] { 2, 4 }), "6 <= 2.5 * 3");
        // unique_edge_priority 1.0 with filtering 0: 2 > 1 * 1, A is unique: weights 6 : 3
        Assert.That(Choose(0.0, 2.5, 1.0).Select(x => x.Edge), Is.EqualTo(new[] { 2, 4 }), "6 <= 2.5 * 3");
        Assert.That(Choose(0.0, 1.5, 1.0).Select(x => x.Edge), Is.EqualTo(new[] { 2 }), "6 > 1.5 * 3");
        // min_significant_overlap 4: an edge of length 3 never counts as unique for the privilege: weights 2 : 1 stay below filtering 5
        Assert.That(Choose(5.0, 1.5, 1.0, 4), Is.Empty);
        Assert.That(Choose(5.0, 1.5, 1.0, 3).Select(x => x.Edge), Is.EqualTo(new[] { 2 }), "length 3 >= minimal overlap 3: unique, weights 6 : 3 pass filtering 5");

        // the gap and the gap sequence of the contig path travel with the candidate
        var gapped = new SequenceAssembler.PeCore.PePath(g);
        gapped.PushBack(0);
        gapped.PushBack(4, new SequenceAssembler.PeCore.Gap(12, 0, 0, true, "ACGTACGTACGT"));
        var container = new SequenceAssembler.PeCore.PeContainer();
        container.Add(gapped);
        var map2 = new SequenceAssembler.PeCore.PeCoverMap();
        map2.AddPaths(container, false);
        var chooser2 = new SequenceAssembler.PeLong.TrustedContigsChooser(g, map2, 0.0, 1.5, 2.0, 0, 8000, false);
        var query2 = new SequenceAssembler.PeCore.PePath(g);
        query2.PushBack(0);
        Assert.That(chooser2.Filter(query2), Is.EqualTo(new[] { (4, 12, (string?)"ACGTACGTACGT") }));
    }

    [Test]
    public void LongReadsLibConnectionCondition_HandDerivedWeightsAndMedianGap()
    {
        // three edges A (0), X (2), B (4) of length 3; two contig paths [A, X, B] with a gap of 5 before B and one path [A, X] only
        var (g, _) = ToyGraphWithThreeContigPaths();
        var container = new SequenceAssembler.PeCore.PeContainer();
        for (int i = 0; i < 2; i++)
        {
            var p = new SequenceAssembler.PeCore.PePath(g);
            p.PushBack(0);
            p.PushBack(2);
            p.PushBack(4, new SequenceAssembler.PeCore.Gap(5));
            container.Add(p);
        }

        var map = new SequenceAssembler.PeCore.PeCoverMap();
        map.AddPaths(container, false);
        var storage = new SequenceAssembler.PeMate.UniqueStorage();
        storage.Edges.Add(0);
        storage.Edges.Add(4);
        var condition = new SequenceAssembler.PeLong.LongReadsLibConnectionCondition(2, map);
        // A is connected with B (the first unique edge after it on each path): weight 2 = the two paths; the X edge is not unique and is skipped
        Assert.That(condition.ConnectedWith(0, storage), Is.EqualTo(new SortedDictionary<int, double> { [4] = 2.0 }));
        Assert.That(new SequenceAssembler.PeLong.LongReadsLibConnectionCondition(3, map).ConnectedWith(0, storage), Is.Empty, "min_read_count 3 > the weight 2");
        // median gap: LengthAt(index of A + 1) - LengthAt(index of B) = length of X (3) + gap before B (5)
        Assert.That(condition.GetMedianGap(0, 4), Is.EqualTo(8));
        // the last edge of a path has no continuation
        Assert.That(condition.ConnectedWith(4, storage), Is.Empty);
    }
}
