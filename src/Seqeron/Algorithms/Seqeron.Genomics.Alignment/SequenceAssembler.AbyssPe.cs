using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-SCAFFOLD-001 R25a/R27c: the abyss-pe pipeline of ABySS 2.3.7 (the recipes of the abyss-pe make file for paired-end and mate-pair libraries with
// the single-process ABYSS, np=1 or B=), composed from the ports of every stage; verified byte for byte against real abyss-pe runs.

/// <summary>Parameters of <see cref="SequenceAssembler.AbyssPe"/>: the <c>abyss-pe</c> variables with their defaults.</summary>
/// <param name="K"><c>k</c>.</param>
public sealed record AbyssPeOptions(int K)
{
    /// <summary><c>name</c>: the prefix of the output files.</summary>
    public string Name { get; init; } = "abyss";
    /// <summary>The library name (<c>lib</c>), the prefix of the alignment files.</summary>
    public string Library { get; init; } = "pe";
    /// <summary>The command-line file names of the paired reads (only printed in SAM headers).</summary>
    public string ReadFiles { get; init; } = "p1.fa p2.fa";
    /// <summary><c>graph</c>: the format of the graph files (default dot).</summary>
    public AbyssGraphFormat Graph { get; init; } = AbyssGraphFormat.Dot;
    /// <summary><c>s</c>: minimum seed contig length of DistanceEst, SimpleGraph and MergePaths.</summary>
    public int S { get; init; } = 1000;
    /// <summary><c>n</c>: minimum number of pairs of DistanceEst and SimpleGraph.</summary>
    public int N { get; init; } = 10;
    /// <summary><c>l</c>: minimum alignment length of abyss-map, abyss-fixmate and DistanceEst.</summary>
    public int L { get; init; } = 40;
    /// <summary><c>S</c>: seed length (or range) of abyss-scaffold, as <c>min-max</c>.</summary>
    public string ScaffoldS { get; init; } = "100-5000";
    /// <summary><c>N</c>: number of pairs (or range) of abyss-scaffold.</summary>
    public string ScaffoldN { get; init; } = "15-20";
    /// <summary><c>m</c>: minimum overlap of AdjList (default: 0 = k−1 for k ≤ 50, else 50).</summary>
    public int? M { get; init; }
    /// <summary><c>p</c>: minimum identity of PopBubbles and PathConsensus.</summary>
    public double P { get; init; } = 0.9;
    /// <summary><c>a</c>: maximum number of branches of a bubble (PopBubbles and PathConsensus); null = the binaries' defaults.</summary>
    public int? A { get; init; }
    /// <summary><c>b</c>: bubble length (ABYSS <c>-b</c> and PopBubbles <c>-b</c>); null = the binaries' defaults.</summary>
    public int? B { get; init; }
    /// <summary><c>d</c>: distance error of SimpleGraph.</summary>
    public int D { get; init; } = 6;
    /// <summary><c>xtip=1</c>: <c>abyss-filtergraph -t</c>2k removes the tips shorter than 2k (the make file tests only that <c>xtip</c> is set).</summary>
    public bool XTip { get; init; }
    /// <summary><c>SIMPLEGRAPH_OPTIONS=--max-cost=</c>: <see cref="AbyssSimpleGraphOptions.MaxCost"/> of the pipeline's SimpleGraph (null = the binary's 100000).</summary>
    public uint? SimpleGraphMaxCost { get; init; }
    /// <summary><c>G</c>: expected genome size (statistics and abyss-scaffold), 0 = not given.</summary>
    public long GenomeSize { get; init; }
    /// <summary><c>ss=1</c>: strand-specific library.</summary>
    public bool StrandSpecific { get; init; }
    /// <summary>The <c>ABYSS</c> parameters <c>e E t c kc b</c> (contig order and strand specificity are set by the pipeline).</summary>
    public AbyssAssemblyOptions? Assembly { get; init; }
    /// <summary><c>q</c>: trim bases of quality below this from the ends of FASTQ reads before the assembly (abyss-pe default 3; 0 = off).</summary>
    public int TrimQuality { get; init; } = 3;
    /// <summary><c>Q</c>: mask FASTQ bases of quality below this as <c>N</c> in the assembly reads (default off).</summary>
    public int MaskQuality { get; init; }
    /// <summary>The quality offset of the reads: 33 (FASTQ default) or 64 (<c>ABYSS_OPTIONS=--illumina-quality</c>).</summary>
    public int QualityOffset { get; init; } = 33;
    /// <summary><c>L</c>: minimum alignment length of the mate-pair libraries that are not paired-end libraries (default <c>l</c>).</summary>
    public int? MatePairL { get; init; }
    /// <summary><c>np=1</c>: the unitig assembler is <c>mpirun -np 1 ABYSS-P</c> instead of <c>ABYSS</c> (see <see cref="AbyssAssemblyOptions.MpiOneProcess"/>).
    /// More processes are not offered: the output of <c>ABYSS-P</c> then depends on the message timing and differs from run to run.</summary>
    public bool Np1 { get; init; }
    /// <summary><c>B</c>: the Bloom filter size in bytes; switches to the Bloom filter mode: <c>abyss-bloom-dbg</c> assembles the unitigs and
    /// <c>abyss-rresolver-short</c> resolves short repeats before <c>abyss-filtergraph</c> (see <see cref="SequenceAssembler.ParseAbyssByteSize"/>).</summary>
    public long? BloomSize { get; init; }
    /// <summary><c>H</c>: number of hash functions of <c>abyss-bloom-dbg</c> (with <c>B</c>; default 4).</summary>
    public int? BloomHashes { get; init; }
    /// <summary><c>x</c>: the spaced seed of <c>abyss-bloom-dbg</c> (with <c>B</c>), a symmetric string of 0 and 1 of length k.</summary>
    public string? SpacedSeed { get; init; }
    /// <summary><c>K</c>. With <c>B</c>: <c>abyss-bloom-dbg -K</c>, a paired spaced seed. Without <c>B</c>: the paired de Bruijn graph assembler
    /// <c>abyss-paired-dbg</c> (with <c>np=1</c>: <c>mpirun -np 1 abyss-paired-dbg-mpi</c> and <c>AdjList -K</c>) with pairs of K-mers spanning <c>k</c> ≥ 2K bases,
    /// and <c>abyss-filtergraph --assemble --shim-max-degree=2</c>. Without <c>np</c> the real <c>abyss-pe</c> runs this only when the goals are named.</summary>
    public int SingleKmer { get; init; }
    /// <summary><c>aligner</c>. With <c>ss=1</c> <c>abyss-pe</c> always uses <c>abyss-map</c>.</summary>
    public AbyssPeAligner Aligner { get; init; }
    /// <summary><c>cs=1</c>: the contigs are the <c>Consensus</c> of the <c>KAligner -m</c> alignments of the reads on the merged paths, instead of
    /// <c>PathConsensus</c> (written for colour-space data; on nucleotide reads it calls every base again).</summary>
    public bool Cs { get; init; }
    /// <summary>Stop after the goals <c>contigs contigs-graph</c> (no scaffolding and no statistics; <see cref="AbyssPeResult.Scaffolds"/> is empty). With
    /// <c>cs=1</c> the real pipeline can only reach this goal when <c>Consensus</c> writes several contigs out of id order (<c>DistanceEst</c> then stops).</summary>
    public bool ContigsOnly { get; init; }
    /// <summary>The goals of the run (<see cref="AbyssPeGoal"/>; default: the <c>abyss-pe</c> default for the reads given).</summary>
    public AbyssPeGoal Goal { get; init; }
    /// <summary><c>db=FILE</c>: collect the statistics the tools write to SQLite (<see cref="AbyssPeResult.Database"/>). As in the real pipeline, not with
    /// <c>aligner=kaligner</c>, <c>bwa</c>, <c>bwamem</c>, <c>bwasw</c>, <c>bowtie</c> or <c>bowtie2</c> (their programs or wrappers refuse <c>--db</c>).</summary>
    public bool Db { get; init; }
    /// <summary>The goal <c>scaftigs</c>: <see cref="SequenceAssembler.AbyssFatoAgp"/> of the scaffolds (<c>-scaftigs.fa</c>, <c>-scaftigs.agp</c>); the value is
    /// <c>FATOAGP_OPTIONS</c>.</summary>
    public AbyssFatoAgpOptions? Scaftigs { get; init; }
    /// <summary>The goal <c>seal-scaffolds</c>: <see cref="SequenceAssembler.AbyssSealer"/> on the scaffolds with the reads of the paired-end libraries and
    /// <c>se</c> (<c>-scaffolds-sealed.fa</c>, <c>-8_*</c> files). The value is <c>sealer_ks</c> (<c>abyss-pe</c>: <see cref="AbyssSealerOptions.AbyssPeKmerSizes"/>) and
    /// <c>SEALER_OPTIONS</c>, which must give <c>-b</c> (<see cref="AbyssSealerOptions.BloomSize"/>): <c>abyss-pe</c> passes none.</summary>
    public AbyssSealerOptions? Sealer { get; init; }
    /// <summary>The <c>*_OPTIONS</c> variables: options of single stages, which replace what the pipeline passes.</summary>
    public AbyssPeStageOptions? Stages { get; init; }
    /// <summary><c>SCAFFOLD_DE_S</c>: minimum seed contig length of <c>DistanceEst</c> for the libraries that are only mate-pair (default: the start of <c>S</c>).</summary>
    public int? ScaffoldDeS { get; init; }
    /// <summary><c>SCAFFOLD_DE_N</c>: minimum number of pairs of <c>DistanceEst</c> for the libraries that are only mate-pair (default: <c>N</c>).</summary>
    public int? ScaffoldDeN { get; init; }
}

/// <summary>The goals of an <c>abyss-pe</c> run.</summary>
public enum AbyssPeGoal
{
    /// <summary>No goal named: <c>scaffolds scaffolds-graph stats</c> (and <c>long-scaffs</c> with <c>long=</c>) with paired-end or mate-pair libraries;
    /// with single-end reads only <c>unitigs stats</c> (with <c>long=</c>, <c>stats</c> still needs <c>long-scaffs</c>, so every level is built).</summary>
    Default,
    /// <summary><c>unitigs unitigs-graph</c>: no alignments and no statistics.</summary>
    Unitigs,
    /// <summary><c>contigs contigs-graph</c> (the same as <see cref="AbyssPeOptions.ContigsOnly"/>).</summary>
    Contigs,
    /// <summary><c>scaffolds scaffolds-graph stats</c>, also with single-end reads only (the scaffolding stages then see the contig graph alone).</summary>
    Scaffolds,
}

/// <summary>The <c>aligner</c> variable of <c>abyss-pe</c>.</summary>
public enum AbyssPeAligner
{
    /// <summary><c>aligner=map</c> (default): <c>abyss-map</c> and <c>abyss-fixmate</c>.</summary>
    Map,
    /// <summary><c>aligner=kaligner</c>: <c>KAligner</c> and <c>ParseAligns</c>.</summary>
    KAligner,
    /// <summary><c>aligner=bwamem</c>: <c>bwa mem -k l</c> of the concatenated reads (single-end mode), the wrapper's <c>awk</c> filter and <c>abyss-fixmate</c>.</summary>
    BwaMem,
    /// <summary><c>aligner=bwa</c>: <c>bwa aln</c> and <c>bwa samse</c> of the interleaved reads and <c>abyss-fixmate</c>.</summary>
    Bwa,
    /// <summary><c>aligner=bwasw</c>: <c>bwa bwasw</c> of the interleaved reads, the wrapper's <c>awk</c> filter and <c>abyss-fixmate</c>. The filter keeps only the first of consecutive
    /// records of one name and <c>bwa</c> removes <c>/1</c> and <c>/2</c>, so normally every second read is lost and the pipeline stops (empty fragment-size histogram); only
    /// reads shifted against their mates by discarded unchaste reads can leave pairs.</summary>
    BwaSw,
    /// <summary><c>aligner=bowtie2</c>: <c>bowtie2 --local</c> of the interleaved FASTQ reads (the wrapper's intended command; as shipped it passes positional arguments that
    /// Bowtie 2 2.5 refuses, so the real pipeline always fails).</summary>
    Bowtie2,
    /// <summary><c>aligner=map-ssq</c>: <c>abyss-map-ssq</c>, <c>abyss-map</c> with the read sequences and qualities kept in the alignments, which no output file holds.</summary>
    MapSsq,
    /// <summary><c>aligner=bowtie</c>: <c>bowtie -S</c> (Bowtie 1, <c>-n 2</c> mode) of the interleaved FASTQ reads; FASTA reads make the real pipeline fail.</summary>
    Bowtie,
}

/// <summary>One read of an <see cref="AbyssPeLibrary"/>.</summary>
/// <param name="Sequence">The bases; lower-case (masked) ends are trimmed for the assembly.</param>
/// <param name="Quality">The FASTQ quality string (null = FASTA).</param>
/// <param name="Unchaste">The read failed the chastity filter (a CASAVA comment <c>1:Y:...</c>): <c>ABYSS</c> discards it, the aligner keeps it.</param>
public sealed record AbyssPeRead(string Sequence, string? Quality = null, bool Unchaste = false)
{
    /// <summary>The rest of the header line after the name (a CASAVA comment <c>1:N:0:ACG</c>). Only <c>aligner=bowtie2</c> and <c>aligner=bowtie</c> see it: they seed its random choice among
    /// equally good hits from the whole header line.</summary>
    public string? Comment { get; init; }
}

/// <summary>One library of <c>abyss-pe</c> (<c>NAME='file1 file2'</c>).</summary>
/// <param name="Name">The library name, the prefix of its <c>.hist</c> and <c>.dist</c> files.</param>
/// <param name="Pairs">The read pairs.</param>
public sealed record AbyssPeLibrary(string Name, IReadOnlyList<(AbyssPeRead Read1, AbyssPeRead Read2)> Pairs)
{
    /// <summary>The library is in <c>lib</c> (and therefore <c>pe</c>): its reads are assembled and its pairs join unitigs into contigs.</summary>
    public bool PairedEnd { get; init; } = true;
    /// <summary>The library is in <c>mp</c> (used for scaffolding). When no library sets this, <c>mp</c> is <c>pe</c>, as in <c>abyss-pe</c>.</summary>
    public bool MatePair { get; init; }
    /// <summary>The read names without <c>/1</c> / <c>/2</c> (default <c>NAMEq0</c>, ...).</summary>
    public IReadOnlyList<string>? PairNames { get; init; }
    /// <summary><c>NAME_l</c>: minimum alignment length of this library (default <c>l</c>; mate-pair only: <c>L</c>).</summary>
    public int? L { get; init; }
    /// <summary><c>NAME_s</c>: minimum seed contig length (default <c>s</c>; mate-pair only: the start of <c>S</c>).</summary>
    public int? S { get; init; }
    /// <summary><c>NAME_n</c>: minimum number of pairs (default <c>n</c>; mate-pair only: <c>N</c>, which must then be a single number, as in the real pipeline).</summary>
    public int? N { get; init; }
    /// <summary><c>NAME_de</c>: further <c>DistanceEst</c> options of this library (after <c>DISTANCEEST_OPTIONS</c> / <c>SCAFFOLD_DE_OPTIONS</c>).</summary>
    public AbyssPeDistanceEstStageOptions? DistanceEst { get; init; }
}

/// <summary>One long-sequence library of <c>abyss-pe</c> (<c>long=NAME NAME=file</c>): contigs, long reads or assembled transcripts aligned to the scaffolds.</summary>
/// <param name="Name">The library name, the prefix of its <c>-8.dist.dot</c> file.</param>
/// <param name="Sequences">The sequences (one file: two files would be aligned by <c>bwa mem</c> as read pairs).</param>
public sealed record AbyssPeLongLibrary(string Name, IReadOnlyList<(string Id, string Sequence)> Sequences);

/// <summary>Result of <see cref="SequenceAssembler.AbyssPe"/>.</summary>
/// <param name="Files">Every file the pipeline writes, by file name (the <c>unitigs</c>, <c>contigs</c> and <c>scaffolds</c> names are links to <c>-3</c>, <c>-6</c> and <c>-8</c>).</param>
/// <param name="Unitigs"><c>name-unitigs.fa</c>.</param>
/// <param name="Contigs"><c>name-contigs.fa</c>.</param>
/// <param name="Scaffolds"><c>name-scaffolds.fa</c>.</param>
/// <param name="ScaffoldGraph"><c>name-scaffolds.dot</c> (or the chosen graph format); when the run stops earlier, the graph of the last level built
/// (<c>name-contigs.dot</c> or <c>name-unitigs.dot</c>).</param>
/// <param name="Stats"><c>name-stats.tab</c>.</param>
public sealed record AbyssPeResult(IReadOnlyDictionary<string, string> Files, string Unitigs, string Contigs, string Scaffolds, string ScaffoldGraph, string Stats)
{
    /// <summary><c>name-long-scaffs.fa</c> (null without <c>long=</c> libraries).</summary>
    public string? LongScaffolds { get; init; }
    /// <summary>With <see cref="AbyssPeOptions.Db"/>: the rows of the database, in the order the pipeline runs the tools.</summary>
    public IReadOnlyList<AbyssDbRow> Database { get; init; } = [];
    /// <summary><c>name-scaftigs.fa</c> (null without <see cref="AbyssPeOptions.Scaftigs"/>).</summary>
    public string? Scaftigs { get; init; }
    /// <summary><c>name-scaftigs.agp</c>.</summary>
    public string? ScaftigsAgp { get; init; }
    /// <summary><c>name-scaffolds-sealed.fa</c> (null without <see cref="AbyssPeOptions.Sealer"/>).</summary>
    public string? SealedScaffolds { get; init; }
}

public static partial class SequenceAssembler
{
    /// <summary>
    /// <c>abyss-todot --dist -e CONTIGS DIST...</c>: the estimates of all libraries, per contig in contig order; parallel edges are combined as
    /// <c>BetterDistanceEst</c> does (the estimate with the smaller standard deviation, on a tie the larger distance; the pair counts are added).
    /// </summary>
    private static string AbyssMergeDist(IReadOnlyList<string> distTexts, IReadOnlyList<string> contigNames)
    {
        var index = contigNames.Select((n, i) => (n, i)).ToDictionary(x => x.n, x => x.i, StringComparer.Ordinal);
        var outgoing = new List<(string Node, AbyssEstimate Est)>?[2 * contigNames.Count];
        foreach (string distText in distTexts)
            foreach (var r in ParseAbyssDist(distText))
            {
                int u = 2 * index[r.Name];
                for (int s = 0; s < 2; s++)
                    foreach (var (node, e) in r.Strands[s])
                    {
                        var list = outgoing[u + s] ??= [];
                        int at = list.FindIndex(p => p.Node == node);
                        if (at < 0) { list.Add((node, e)); continue; }
                        var old = list[at].Est;
                        bool keepOld = old.StdDev != e.StdDev ? old.StdDev < e.StdDev : old.Distance > e.Distance;
                        list[at] = (node, (keepOld ? old : e) with { Pairs = old.Pairs + e.Pairs });
                    }
            }

        var sb = new StringBuilder();
        for (int c = 0; c < contigNames.Count; c++)
        {
            if (outgoing[2 * c] == null && outgoing[2 * c + 1] == null) continue;
            sb.Append(contigNames[c]); // in_degree is the out degree of the complement, so both strands are written
            for (int s = 0; s < 2; s++)
            {
                if (s == 1) sb.Append(" ;");
                foreach (var (node, e) in outgoing[2 * c + s] ?? [])
                    sb.Append(' ').Append(node).Append(',').Append(e.Distance).Append(',').Append(e.Pairs).Append(',').Append(e.StdDev.ToString("F1", CultureInfo.InvariantCulture));
            }

            sb.Append('\n');
        }

        return sb.ToString();
    }

    /// <summary><c>DistanceEst --dot</c>: the estimates as edges <c>"u" -&gt; "v" [d=.. e=.. n=..]</c>.</summary>
    private static string FormatAbyssDistancesDot(IEnumerable<AbyssDistanceRecord> records, IReadOnlyList<string> names, int k, int s, int n)
    {
        var sb = new StringBuilder("digraph dist {\ngraph [");
        sb.Append(CultureInfo.InvariantCulture, $"k={k} s={s} n={n}]\n");
        foreach (var r in records)
            for (int sense = 0; sense < 2; sense++)
                foreach (var e in sense == 0 ? r.ForwardStrand : r.ReverseStrand)
                {
                    sb.Append('"').Append(names[r.Contig]).Append(sense == 0 ? '+' : '-').Append("\" -> \"").Append(names[e.Contig])
                      .Append(e.Reverse ^ (sense == 1) ? '-' : '+').Append("\" [d=").Append(e.Distance);
                    if (e.StdDev > 0 || e.Pairs > 0) sb.Append(" e=").Append(e.StdDev.ToString("F1", CultureInfo.InvariantCulture)).Append(" n=").Append(e.Pairs);
                    sb.Append("]\n");
                }

        return sb.Append("}\n").ToString();
    }

    /// <summary><c>abyss-index --fai</c> of a FASTA with one sequence line per record.</summary>
    private static string AbyssFai(string fasta)
    {
        var sb = new StringBuilder();
        foreach (var (id, offset, size) in IndexAbyssFasta(fasta))
            sb.Append(CultureInfo.InvariantCulture, $"{id}\t{size}\t{offset}\t{size}\t{size + 1}\n");
        return sb.ToString();
    }

    /// <summary><c>abyss-map | abyss-fixmate -h | sort -snk3 -k4 | DistanceEst</c>.</summary>
    private static (string Histogram, IReadOnlyList<AbyssDistanceRecord> Records, List<string> Names, int Contigs) AbyssAlignAndEstimate(
        IReadOnlyList<(string Id, string Sequence)> reads, IReadOnlyList<(string? Quality, bool Unchaste, string? Comment)> extra, string targetFasta, AbyssPeOptions o, AbyssDistanceOptions distance,
        AbyssDatabase database)
    {
        var targets = IndexAbyssFasta(targetFasta);
        var names = targets.Select(t => t.Id).ToList();
        var aligner = o.StrandSpecific && o.Aligner != AbyssPeAligner.MapSsq ? AbyssPeAligner.Map : o.Aligner; // other aligners do not support ss=1
        int mapMinAlign = o.Stages?.Map?.MinAlign ?? distance.MinAlign;
        if (o.Stages?.Map?.MinAlign != null && aligner is not (AbyssPeAligner.Map or AbyssPeAligner.MapSsq))
            throw new ArgumentException($"options: MAP_OPTIONS is offered for abyss-map only, not for the {aligner} aligner.", nameof(o));
        if (o.Db && aligner is not (AbyssPeAligner.Map or AbyssPeAligner.MapSsq))
            throw new InvalidOperationException($"db: the {aligner} aligner of abyss-pe does not accept --db, so the pipeline fails as the real one does.");
        IReadOnlyList<string> output;
        string histogram;
        if (aligner == AbyssPeAligner.KAligner)
        {
            var parsed = AbyssParseAligns(AbyssKAligner(reads, targetFasta, distance.MinAlign), distance.MinAlign);
            (output, histogram) = (parsed.Sam, parsed.Histogram);
        }
        else
        {
            var sam = aligner switch
            {
                AbyssPeAligner.BwaMem => AbyssBwaMem(AbyssToFastq(reads, extra, interleave: false), targetFasta, distance.MinAlign),
                AbyssPeAligner.BwaSw => AbyssBwaSw(AbyssToFastq(reads, extra, interleave: true), targetFasta),
                AbyssPeAligner.Bwa => AbyssBwaAln(AbyssToFastq(reads, extra, interleave: true), targetFasta),
                AbyssPeAligner.Bowtie2 => AbyssBowtie2(AbyssToFastq(reads, extra, interleave: true), targetFasta),
                AbyssPeAligner.Bowtie => AbyssBowtieWrapper(AbyssToFastq(reads, extra, interleave: true), targetFasta),
                _ => AbyssMap(reads, targetFasta, new AbyssMapOptions(mapMinAlign, o.StrandSpecific)),
            };
            var fix = AbyssFixMate(sam, new AbyssFixMateOptions(MinAlign: o.Stages?.FixMate?.MinAlign ?? distance.MinAlign, PrintAll: o.Stages?.FixMate?.PrintAll ?? false));
            if (fix.Error != null) throw new InvalidOperationException(fix.Error);
            database.Insert("abyss_map", ("K", mapMinAlign), ("SS", o.StrandSpecific ? 1 : 0), ("readContigs", targets.Count));
            var s = fix.Stats;
            database.Insert("abyss_fixmate", ("read_alignments_initial", sam.Count(l => !l.StartsWith('@'))), ("Mateless", s.Mateless), ("Unaligned", s.Unaligned),
                ("Singleton", s.Singleton), ("FR", s.FR), ("RF", s.RF), ("FF", s.FF), ("Different", s.Different), ("Total", s.Total));
            (output, histogram) = (fix.Output, fix.Histogram.Count == 0 ? "" : FormatAbyssFixMateHistogram(fix.Histogram));
        }

        if (histogram.Length == 0) throw new InvalidOperationException("error: the fragment-size histogram is empty");
        if (names.Count == 1)
        {
            // DistanceEst asserts that the header is all there is (only FIXMATE_OPTIONS=--all passes records on), then exits; with db= before adding a counter
            if (output.Any(l => !l.StartsWith('@'))) throw new InvalidOperationException("DistanceEst: Assertion `in.eof()' failed (one contig, but alignments).");
            if (o.Db) database.Insert("DistanceEst", new AbyssDbCounters());
            return (histogram, [], names, 1);
        }

        var alignments = ParseAbyssFixedAlignments(output, names);

        if (output.All(l => l.StartsWith('@'))) throw new InvalidOperationException("DistanceEst: Assertion `in' failed (no alignments).");
        // the alignments reach DistanceEst sorted by contig name (sort -snk3); it requires the order of the header
        int last = -1;
        foreach (int contig in alignments.Select(a => a.Contig).Distinct().OrderBy(c => long.TryParse(names[c], out long id) ? id : 0))
        {
            if (contig < last) throw new InvalidOperationException($"DistanceEst: error: input must be sorted: saw `{names[last]}' before `{names[contig]}'");
            last = contig;
        }

        var counters = o.Db ? new AbyssDbCounters() : null;
        var records = EstimateAbyssDistances(targets.Select(t => t.Size).ToList(), ParseAbyssHistogram(histogram), alignments, distance with { Db = counters });
        if (counters != null) database.Insert("DistanceEst", counters);
        return (histogram, records, names, names.Count);
    }

    /// <summary>The mapped records of an <c>abyss-fixmate</c> output as <c>DistanceEst</c> reads them; <paramref name="names"/> in <c>@SQ</c> order.</summary>
    private static List<AbyssAlignedRead> ParseAbyssFixedAlignments(IEnumerable<string> output, IReadOnlyList<string> names)
    {
        var index = names.Select((n, i) => (n, i)).ToDictionary(x => x.n, x => x.i, StringComparer.Ordinal);
        var alignments = new List<AbyssAlignedRead>();
        foreach (string line in output)
        {
            if (line.StartsWith('@')) continue;
            var f = line.Split('\t');
            if (f[2] == "*") continue;
            int Contig(string name) => index.TryGetValue(name, out int i) ? i
                : throw new InvalidOperationException($"A SAM record names the contig '{name}', which no @SQ header line declares.");
            int contig = Contig(f[2]);
            int mate = f[6] switch { "=" => contig, "*" => -1, var m => Contig(m) };
            alignments.Add(new AbyssAlignedRead(contig, int.Parse(f[3], CultureInfo.InvariantCulture) - 1, int.Parse(f[1], CultureInfo.InvariantCulture),
                int.Parse(f[4], CultureInfo.InvariantCulture), f[5], mate, int.Parse(f[8], CultureInfo.InvariantCulture)));
        }

        return alignments;
    }

    /// <summary><c>abyss-bwamem -l L</c>: <c>abyss-tofastq</c> (the files one after the other) piped to <c>bwa mem -k L</c>, then the wrapper's <c>awk</c>: of
    /// consecutive lines with one read name only the first is kept.</summary>
    private static IReadOnlyList<string> AbyssBwaMem(IReadOnlyList<AbyssFastqRead> concatenated, string targetFasta, int minSeed)
    {
        var records = ReadAbyssFasta(targetFasta).ToList();
        var bwa = new BwaMemIndex(IndexAbyssFasta(targetFasta).Select(t => t.Id).ToList(), records.Select(r => r.Sequence).ToList());
        var queries = concatenated
            .Select(q => new BwaMemRead(q.Name.EndsWith("/1", StringComparison.Ordinal) || q.Name.EndsWith("/2", StringComparison.Ordinal) ? q.Name[..^2] : q.Name, q.Sequence))
            .ToList();
        var lines = bwa.SamHeader().ToList();
        string? previous = null;
        foreach (var read in bwa.AlignSingleEnd(queries, new BwaMemOptions { MinSeedLength = minSeed }, new BwaMemSamOptions()))
            foreach (var alignment in read)
            {
                string line = alignment.ToSamLine();
                string name = line[..line.IndexOf('\t')];
                if (name != previous) lines.Add(line);
                previous = name;
            }

        return lines;
    }

    private static (int Start, int End) ParseAbyssRange(string text, string what)
    {
        var parts = text.Split('-');
        if (parts.Length is 1 or 2 && int.TryParse(parts[0], NumberStyles.None, CultureInfo.InvariantCulture, out int a))
        {
            if (parts.Length == 1) return (a, -1);
            if (int.TryParse(parts[1], NumberStyles.None, CultureInfo.InvariantCulture, out int b)) return (a, b);
        }

        throw new ArgumentException($"{what} must be a number or a range min-max.", what);
    }

    /// <summary>
    /// ABySS 2.3.7 <c>abyss-pe name=N k=K lib=L L="p1 p2" [se=S] scaffolds scaffolds-graph stats</c> for one forward-reverse paired-end library of FASTA reads; see
    /// <see cref="AbyssPeWithLibraries"/>.
    /// </summary>
    /// <param name="pairs">The read pairs; <c>/1</c> and <c>/2</c> are appended to <paramref name="pairNames"/>.</param>
    /// <param name="options">The pipeline variables.</param>
    /// <param name="singleReads">Unpaired reads (<c>se</c>): used by the k-mer assembly only.</param>
    /// <param name="pairNames">The read names without <c>/1</c> / <c>/2</c> (default <c>q0</c>, <c>q1</c>, ...).</param>
    public static AbyssPeResult AbyssPe(
        IReadOnlyList<(string Read1, string Read2)> pairs, AbyssPeOptions options,
        IReadOnlyList<string>? singleReads = null, IReadOnlyList<string>? pairNames = null)
    {
        ArgumentNullException.ThrowIfNull(pairs);
        ArgumentNullException.ThrowIfNull(options);
        if (pairs.Count == 0 && (singleReads?.Count ?? 0) == 0)
            throw new ArgumentException("pairs: at least one read pair or single-end read is required.", nameof(pairs));
        if (pairNames != null && pairNames.Count != pairs.Count) throw new ArgumentException("pairNames: one name per pair.", nameof(pairNames));
        var library = new AbyssPeLibrary(options.Library, pairs.Select(p => (new AbyssPeRead(p.Read1), new AbyssPeRead(p.Read2))).ToList())
        {
            PairNames = pairNames ?? Enumerable.Range(0, pairs.Count).Select(i => "q" + i.ToString(CultureInfo.InvariantCulture)).ToList(),
        };
        return AbyssPeWithLibraries(pairs.Count == 0 ? [] : [library], options, singleReads?.Select(r => new AbyssPeRead(r)).ToList());
    }

    /// <summary>
    /// ABySS 2.3.7 <c>abyss-pe name=N k=K lib='pe1 pe2' pe1=... pe2=... [mp='mp1' mp1=...] [se=S] scaffolds scaffolds-graph stats</c>, with the single-process <c>ABYSS</c>
    /// or, with <c>B</c>, <c>abyss-bloom-dbg</c> and <c>abyss-rresolver-short</c>: ABYSS (on the reads of the paired-end libraries and <c>se</c>; FASTQ reads are quality trimmed with <c>q</c>), AdjList, abyss-filtergraph,
    /// MergeContigs, PopBubbles, MergeContigs (unitigs); per paired-end library abyss-map, abyss-fixmate, DistanceEst, then abyss-todot (merging the estimates), Overlap,
    /// SimpleGraph, MergePaths, PathOverlap, PathConsensus, MergeContigs, PathOverlap (contigs); per mate-pair library abyss-map, abyss-fixmate, DistanceEst, then abyss-scaffold,
    /// PathConsensus, MergeContigs, PathOverlap (scaffolds); abyss-fac and abyss-tabtomd / pandoc (<c>-stats.tab/.csv/.md/.html</c>). Where the real pipeline stops with an error (an
    /// empty fragment-size histogram, a library that is forward-forward, a range <c>N</c> for a mate-pair library, ...) this method throws. <c>v=-v</c> only adds diagnostics on stderr.
    /// With <paramref name="singleReads"/> only (<c>se=</c> without <c>lib</c>) the default goals are the unitigs and their statistics;
    /// <see cref="AbyssPeOptions.Goal"/> names the others.
    /// </summary>
    /// <param name="libraries">The libraries, in the order of <c>lib</c> / <c>mp</c>.</param>
    /// <param name="options">The pipeline variables.</param>
    /// <param name="singleReads">Unpaired reads (<c>se</c>): used by the k-mer assembly only.</param>
    /// <param name="longLibraries">The <c>long=</c> libraries (goals <c>long-scaffs long-scaffs-graph</c>): <c>bwa mem -a -S -P -k l</c> on the scaffolds,
    /// <c>abyss-longseqdist</c>, <c>abyss-scaffold -n1</c>, PathConsensus, MergeContigs and PathOverlap (<c>-10</c> files, <c>-long-scaffs</c>).</param>
    public static AbyssPeResult AbyssPeWithLibraries(
        IReadOnlyList<AbyssPeLibrary> libraries, AbyssPeOptions options, IReadOnlyList<AbyssPeRead>? singleReads = null,
        IReadOnlyList<AbyssPeLongLibrary>? longLibraries = null)
    {
        ArgumentNullException.ThrowIfNull(libraries);
        ArgumentNullException.ThrowIfNull(options);
        ArgumentOutOfRangeException.ThrowIfLessThan(options.K, 5);
        ArgumentOutOfRangeException.ThrowIfNegative(options.S);
        ArgumentOutOfRangeException.ThrowIfLessThan(options.N, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(options.L, 1);
        if (options.Graph is not (AbyssGraphFormat.Adj or AbyssGraphFormat.Dot or AbyssGraphFormat.Gfa1 or AbyssGraphFormat.Gfa2))
            throw new ArgumentException("options: the graph format must be adj, dot, gfa1 or gfa2 (MergeContigs has no --asqg).", nameof(options));
        if (libraries.Any(l => l?.Pairs == null || l.Pairs.Count == 0 || string.IsNullOrEmpty(l.Name)))
            throw new ArgumentException("libraries: every library needs a name and at least one read pair.", nameof(libraries));
        if (libraries.Select(l => l.Name).Distinct(StringComparer.Ordinal).Count() != libraries.Count) throw new ArgumentException("libraries: library names must be distinct.", nameof(libraries));
        if (libraries.Any(l => !l.PairedEnd && !l.MatePair)) throw new ArgumentException("libraries: a library must be paired-end, mate-pair or both.", nameof(libraries));
        if (libraries.Any(l => l.PairNames != null && l.PairNames.Count != l.Pairs.Count)) throw new ArgumentException("libraries: one pair name per pair.", nameof(libraries));
        if (libraries.Any(l => l.L < 1 || l.S < 0 || l.N < 1)) throw new ArgumentException("libraries: L and N must be positive, S non-negative.", nameof(libraries));
        if (options.QualityOffset is not (33 or 64)) throw new ArgumentOutOfRangeException(nameof(options), "options: the quality offset is 33 or 64.");
        var longs = longLibraries ?? [];
        if (longs.Any(l => l?.Sequences == null || l.Sequences.Count == 0 || string.IsNullOrEmpty(l.Name) || l.Sequences.Any(q => string.IsNullOrEmpty(q.Id) || string.IsNullOrEmpty(q.Sequence)))
            || longs.Select(l => l.Name).Concat(libraries.Select(l => l.Name)).Distinct(StringComparer.Ordinal).Count() != longs.Count + libraries.Count)
            throw new ArgumentException("longLibraries: every library needs a distinct name and at least one named sequence.", nameof(longLibraries));
        var peLibraries = libraries.Where(l => l.PairedEnd).ToList();
        bool mpProvided = libraries.Any(l => l.MatePair);
        var mpLibraries = mpProvided ? libraries.Where(l => l.MatePair).ToList() : peLibraries;
        if (peLibraries.Count == 0 && (singleReads?.Count ?? 0) == 0)
            throw new ArgumentException("libraries: a paired-end library or single-end reads are required.", nameof(libraries));
        int k = options.K;
        var o = options;
        var goal = o.Goal;
        if (goal is < AbyssPeGoal.Default or > AbyssPeGoal.Scaffolds) throw new ArgumentOutOfRangeException(nameof(options), "options: unknown goal.");
        if (o.ContigsOnly)
        {
            if (goal is not (AbyssPeGoal.Default or AbyssPeGoal.Contigs)) throw new ArgumentException("options: contigsOnly contradicts the goal.", nameof(options));
            goal = AbyssPeGoal.Contigs;
        }

        bool stopEarly = goal is AbyssPeGoal.Unitigs or AbyssPeGoal.Contigs;
        if (stopEarly && (o.Scaftigs != null || o.Sealer != null))
            throw new ArgumentException("options: the goals scaftigs and seal-scaffolds need the scaffolds (not with the goals unitigs or contigs).", nameof(options));
        if (stopEarly && longs.Count > 0) throw new ArgumentException("longLibraries: long= libraries need the scaffolding goals.", nameof(longLibraries));
        // abyss-pe without a named goal and without paired or mate-pair reads: unitigs and stats (long=, scaftigs and seal-scaffolds pull in the scaffolds)
        bool unitigStatsOnly = goal == AbyssPeGoal.Default && libraries.Count == 0 && longs.Count == 0 && o.Scaftigs == null && o.Sealer == null;
        var (scaffoldS, scaffoldSEnd) = ParseAbyssRange(o.ScaffoldS, nameof(o.ScaffoldS));
        var (scaffoldN, scaffoldNEnd) = ParseAbyssRange(o.ScaffoldN, nameof(o.ScaffoldN));
        if (o.ScaffoldDeS < 0 || o.ScaffoldDeN < 1) throw new ArgumentException("options: SCAFFOLD_DE_S must be non-negative and SCAFFOLD_DE_N positive.", nameof(options));
        var stages = o.Stages ?? new AbyssPeStageOptions();
        // SCAFFOLD_OPTIONS -n / -s stand after -s$S -n$N (and after -n1 for the long sequences)
        var scaffoldPairs = stages.Scaffold?.N is { } pairsText ? ParseAbyssRange(pairsText, "options: SCAFFOLD_OPTIONS -n") : (Start: scaffoldN, End: scaffoldNEnd);
        var scaffoldSeed = stages.Scaffold?.S is { } seedText ? ParseAbyssRange(seedText, "options: SCAFFOLD_OPTIONS -s") : (Start: scaffoldS, End: scaffoldSEnd);
        string x = o.Name;
        // name= is a make variable used as a file prefix and as a column of the statistics
        if (string.IsNullOrEmpty(x) || x.Any(c => char.IsWhiteSpace(c) || char.IsControl(c)))
            throw new ArgumentException("options: name must not be empty or contain blanks or control characters.", nameof(options));
        string ext = o.Graph switch { AbyssGraphFormat.Gfa1 => "gfa1", AbyssGraphFormat.Gfa2 => "gfa2", AbyssGraphFormat.Adj => "adj", _ => "dot" };
        string graphOption = "--" + ext;
        var files = new Dictionary<string, string>(StringComparer.Ordinal);
        var database = new AbyssDatabase();
        // the rows of the tools that come from their inputs and outputs
        List<int> Degrees(string graph) => AbyssAdjOutDegrees(ConvertAbyssGraph(graph, k, AbyssGraphFormat.Adj, "abyss-pe", "abyss-pe --adj"));
        static int Lines(string text) => text.Split('\n', StringSplitOptions.RemoveEmptyEntries).Length;
        string MergeContigs(string fasta, string graph, string paths, AbyssMergeContigsOptions mergeOptions, out string mergedGraph)
        {
            var merged = AbyssMergeContigs(fasta, graph, paths, mergeOptions);
            mergedGraph = merged.Graph;
            if (o.Db)
            {
                string adjacency = ConvertAbyssGraph(graph, k, AbyssGraphFormat.Adj, "abyss-pe", "abyss-pe --adj");
                var degrees = AbyssAdjOutDegrees(adjacency);
                var vertexNames = adjacency.Split('\n', StringSplitOptions.RemoveEmptyEntries).Select(l => l.Split([' ', '\t'], 2)[0]).ToHashSet(StringComparer.Ordinal);
                database.Insert("MergeContigs", ("K", k), ("Init_vertices", degrees.Count), ("Init_edges", degrees.Sum()),
                    ("Init_seq", ReadAbyssFasta(fasta).Count(r => vertexNames.Contains(r.Id))), ("Init_paths", Lines(paths)));
            }

            return merged.Fasta;
        }

        AbyssPathOverlapResult PathOverlap(string graph, string paths, AbyssPathOverlapMode mode, bool strandSpecific)
        {
            database.Insert("PathOverlap", ("SS", strandSpecific ? 1 : 0), ("K", k));
            return AbyssPathOverlap(graph, paths, new AbyssPathOverlapOptions(mode, strandSpecific, k));
        }

        AbyssPathConsensusResult PathConsensus(string fasta, string graph, string paths)
        {
            var consensus = AbyssPathConsensus(fasta, graph, paths, new AbyssPathConsensusOptions(k, stages.PathConsensus?.DistanceError ?? 6,
                stages.PathConsensus?.Branches ?? o.A ?? 4, stages.PathConsensus?.Identity ?? (float)o.P, WriteGraph: true));
            if (o.Db)
            {
                string report = consensus.Stderr;
                database.Insert("PathConsensus", ("K", k), ("pathRead", Lines(paths)), ("ambg_paths", AbyssReportedCount(report, "Ambiguous paths")),
                    ("merged", AbyssReportedCount(report, "Merged")), ("no_paths", AbyssReportedCount(report, "No paths")),
                    ("too_many_paths", AbyssReportedCount(report, "Too many paths")), ("too_complex", AbyssReportedCount(report, "Too complex")),
                    ("dissimilar", AbyssReportedCount(report, "Dissimilar")));
            }

            return consensus;
        }

        // a stage that removes every contig (POPBUBBLES_OPTIONS=-c) leaves an empty graph: its file holds the header of the format only
        string Graph(string adj) => adj.Length == 0
            ? new PoGraph { K = k }.Write(o.Graph, "abyss-pe", "abyss-pe " + graphOption)
            : ConvertAbyssGraph(adj, k, o.Graph, "abyss-pe", "abyss-pe " + graphOption);
        static string Paths(IEnumerable<(string Id, string Path)> paths) => string.Concat(paths.Select(p => p.Id + "\t" + p.Path + "\n"));

        // the reads of each library in the interleaved order of abyss-map (which neither trims nor filters them)
        var mapped = new Dictionary<string, List<(string Id, string Sequence)>>(StringComparer.Ordinal);
        var extras = new Dictionary<string, List<(string? Quality, bool Unchaste, string? Comment)>>(StringComparer.Ordinal); // what abyss-tofastq also sees
        foreach (var library in libraries)
        {
            var list = new List<(string Id, string Sequence)>(2 * library.Pairs.Count);
            for (int i = 0; i < library.Pairs.Count; i++)
            {
                var (r1, r2) = library.Pairs[i];
                CheckAbyssRead(r1, nameof(libraries));
                CheckAbyssRead(r2, nameof(libraries));
                string name = library.PairNames?[i] ?? library.Name + "q" + i.ToString(CultureInfo.InvariantCulture);
                list.Add((name + "/1", r1.Sequence.ToUpperInvariant()));
                list.Add((name + "/2", r2.Sequence.ToUpperInvariant()));
            }

            mapped[library.Name] = list;
            extras[library.Name] = library.Pairs.SelectMany(p => new[] { (p.Read1.Quality, p.Read1.Unchaste, p.Read1.Comment), (p.Read2.Quality, p.Read2.Unchaste, p.Read2.Comment) }).ToList();
        }

        // ABYSS reads each paired-end library file by file (all first reads, then all second reads), then the single-end reads
        bool chastity = stages.Abyss?.Chastity ?? true, trimMasked = stages.Abyss?.TrimMasked ?? true;
        var assemblyIds = new List<string>();
        var trimmed = new List<string>();
        void Assemble(string id, AbyssPeRead r)
        {
            if (r.Unchaste && chastity) return;
            assemblyIds.Add(AbyssAssemblyId(id, r));
            trimmed.Add(TrimAbyssRead(r.Sequence, r.Quality, o.TrimQuality, o.MaskQuality, o.QualityOffset, trimMasked));
        }

        foreach (var library in peLibraries)
            for (int mate = 0; mate < 2; mate++)
                for (int i = 0; i < library.Pairs.Count; i++)
                    Assemble(mapped[library.Name][2 * i + mate].Id, mate == 0 ? library.Pairs[i].Read1 : library.Pairs[i].Read2);
        for (int i = 0; i < (singleReads?.Count ?? 0); i++)
        {
            CheckAbyssRead(singleReads![i], nameof(singleReads));
            Assemble("s" + i.ToString(CultureInfo.InvariantCulture), singleReads[i]);
        }

        // unitigs
        bool bloom = o.BloomSize != null;
        var assemblyParameters = o.Assembly ?? new AbyssAssemblyOptions();
        string f1;
        string? pairedGraph = null;
        if (bloom)
        {
            if (assemblyParameters.Erode != null || assemblyParameters.ErodeStrand != null || assemblyParameters.Coverage != null)
                throw new ArgumentException("options: abyss-bloom-dbg (B=) has no e, E or c.", nameof(options));
            if (o.Np1) throw new ArgumentException("options: np and B select different assemblers.", nameof(options));
            var bloomOptions = new AbyssBloomDbgOptions(o.BloomSize!.Value)
            {
                Hashes = o.BloomHashes ?? 4,
                Trim = assemblyParameters.TrimLength,
                SingleKmer = o.SingleKmer,
                SpacedSeed = o.SpacedSeed,
            };
            if (assemblyParameters.MinKmerMultiplicity > 0) bloomOptions = bloomOptions with { MinCoverage = assemblyParameters.MinKmerMultiplicity };
            f1 = AssembleAbyssBloomDbg(assemblyIds.Zip(trimmed).ToList(), k, bloomOptions);
            if (f1.Length == 0) throw new InvalidOperationException("error: no contigs assembled");
            files[$"{x}-1.fa"] = f1;
        }
        else
        {
            if (o.BloomHashes != null || o.SpacedSeed != null) throw new ArgumentException("options: H and x need B.", nameof(options));
            var assemblyOptions = assemblyParameters with
            {
                BinaryContigOrder = true, StrandSpecific = o.StrandSpecific, MpiOneProcess = o.Np1,
                SingleKmer = o.SingleKmer, WriteGraph = o.SingleKmer > 0 && !o.Np1, // abyss-paired-dbg writes its own graph (-g)
            };
            if (o.B != null) assemblyOptions = assemblyOptions with { BubbleLength = o.B };
            var counters = o.Db ? new AbyssDbCounters() : null;
            if (counters != null)
            {
                counters.Add("SS", o.StrandSpecific ? 1 : 0);
                counters.Add(o.Np1 ? "K" : "k", k); // ABYSS-P names the column K
                if (!o.Np1) counters.Add("singleK", o.SingleKmer);
                counters.Add("numProc", 1);
                assemblyOptions = assemblyOptions with { Db = counters, DbFirstFile = AbyssFirstFileCounts(
                    peLibraries.Count > 0 ? peLibraries[0].Pairs.Select(p => p.Read1) : singleReads!, o) };
            }

            var assembly = AssembleAbyss(trimmed, k, assemblyOptions,
                assemblyIds);
            if (counters != null) database.Insert("ABYSS_assembly", counters);
            if (assembly.Contigs.Count == 0) throw new InvalidOperationException("error: no contigs assembled");
            f1 = string.Concat(assembly.Contigs.Select((c, i) => $">{i} {c.Sequence.Length} {c.KmerCoverage}\n{c.Sequence}\n"));
            files[$"{x}-1.fa"] = f1;
            files[$"{x}-bubbles.fa"] = assembly.Bubbles;
            files["coverage.hist"] = string.Concat(assembly.CoverageHistogram.Select(h => $"{h.Key}\t{h.Value}\n"));
            if (assemblyOptions.WriteGraph) pairedGraph = assembly.Graph;
        }

        int m = o.M ?? (mpProvided || k <= 50 ? 0 : 50);
        // every tool reads the graph file of the previous one (GFA lists one edge of each pair, so re-reading it changes the edge order)
        string g1;
        if (pairedGraph != null) g1 = pairedGraph;
        else
        {
            string adjacency = AbyssAdjList(f1, new AbyssAdjListOptions(k, m, o.StrandSpecific) { SingleKmer = bloom ? 0 : o.SingleKmer });
            if (o.Db)
            {
                var row = new AbyssDbCounters();
                row.Add("SS", o.StrandSpecific ? 1 : 0);
                row.Add("K", k);
                AddAbyssGraphStats(row, AbyssAdjOutDegrees(adjacency), "V", "E", "degree0pctg", "degree1pctg", "degree234pctg", "degree5pctg", "degree_max");
                database.Insert("AdjList", row);
            }

            g1 = Graph(adjacency);
        }
        files[$"{x}-1.{ext}"] = g1;
        if (bloom)
        {
            // abyss-rresolver-short reads every file of in and se as it stands (no chastity filter, no trimming)
            var readFiles = new List<IReadOnlyList<string>>();
            foreach (var library in peLibraries)
            {
                readFiles.Add(library.Pairs.Select(p => p.Read1.Sequence).ToList());
                readFiles.Add(library.Pairs.Select(p => p.Read2.Sequence).ToList());
            }

            if (singleReads is { Count: > 0 }) readFiles.Add(singleReads.Select(r => r.Sequence).ToList());
            var rresolver = stages.RResolver;
            var rrDefaults = new AbyssRResolverOptions(k, o.BloomSize!.Value);
            var resolved = AbyssRResolver(f1, g1, readFiles, rrDefaults with
            {
                BloomFactor = rresolver?.BloomFactor ?? 0.8, HistogramPrefix = $"{x}-1-rr", GraphFormat = o.Graph,
                Threshold = rresolver?.Threshold ?? rrDefaults.Threshold, Extract = rresolver?.Extract ?? rrDefaults.Extract,
                MinTests = rresolver?.MinTests ?? rrDefaults.MinTests, MaxTests = rresolver?.MaxTests ?? rrDefaults.MaxTests,
                Branching = rresolver?.Branching ?? rrDefaults.Branching, MaxReadSize = rresolver?.MaxReadSize ?? rrDefaults.MaxReadSize,
                RValues = rresolver?.RValues, ApproxFactors = rresolver?.ApproxFactors,
            });
            foreach (var histogram in resolved.Histograms) files[histogram.Key] = histogram.Value;
            f1 = resolved.Fasta;
            g1 = resolved.Graph;
            files[$"{x}-1-rr.fa"] = f1;
            files[$"{x}-1-rr.{ext}"] = g1;
        }

        var filterOptions = new AbyssFilterGraphOptions(k);
        if (!bloom && o.SingleKmer > 0) filterOptions = filterOptions with { Assemble = true, ShimMaxDegree = 2 };
        if (o.XTip) filterOptions = filterOptions with { TipLength = 2 * k };
        if (stages.FilterGraph is { } fg)
            filterOptions = filterOptions with
            {
                MinCoverage = fg.MinCoverage ?? filterOptions.MinCoverage, MaxCoverage = fg.MaxCoverage ?? filterOptions.MaxCoverage,
                MinLength = fg.MinLength ?? filterOptions.MinLength, MaxLength = fg.MaxLength ?? filterOptions.MaxLength,
                MinOverlap = fg.MinOverlap ?? filterOptions.MinOverlap, IslandLength = fg.IslandLength ?? filterOptions.IslandLength,
                TipLength = fg.TipLength ?? filterOptions.TipLength, Shim = fg.Shim ?? filterOptions.Shim,
                ShimMaxDegree = fg.ShimMaxDegree ?? filterOptions.ShimMaxDegree, Assemble = fg.Assemble ?? filterOptions.Assemble,
            };
        var filtered = AbyssFilterGraph(g1, filterOptions, fastaText: f1);
        files[$"{x}-1-rr.path"] = filtered.Stdout;
        string g21 = Graph(filtered.GraphAdj);
        files[$"{x}-2.{ext}1"] = g21;
        string fasta2 = MergeContigs(f1, g21, filtered.Stdout, new AbyssMergeContigsOptions(k, WriteGraph: true, GraphFormat: AbyssGraphFormat.Adj), out string graph2);
        files[$"{x}-2.fa"] = fasta2;
        string g2 = Graph(graph2);
        files[$"{x}-2.{ext}"] = g2;
        var pb = stages.PopBubbles;
        var popped = AbyssPopBubbles(fasta2, g2, new AbyssPopBubblesOptions(k, pb?.MaxBranches ?? o.A ?? 2, pb?.BubbleLength ?? o.B ?? 10000,
            pb?.Identity ?? (float)o.P, pb?.MinCoverage ?? 0f, pb?.Scaffold ?? false, o.StrandSpecific, WriteGraph: true));
        files[$"{x}-2.path"] = popped.Stdout;
        string g3 = Graph(popped.GraphAdj);
        files[$"{x}-3.{ext}"] = g3;
        string unitigs = MergeContigs(fasta2, g2, popped.Stdout, new AbyssMergeContigsOptions(k), out _);
        files[$"{x}-3.fa"] = unitigs;
        files[$"{x}-indel.fa"] = AbyssIndelContigs(popped.Stdout, f1);

        // the statistics of the levels that abyss-fac reads (<name>-stats.tab/.csv/.md/.html)
        string WriteStats(IEnumerable<(string Name, string Fasta)> levels)
        {
            var stats = new StringBuilder();
            foreach (var (name, fasta) in levels)
            {
                int minLength = stages.Fac?.MinLength ?? 500;
                var contiguity = CalculateAbyssContiguity(ReadAbyssFasta(fasta).Select(r => r.Sequence), minLength, stages.Fac?.GenomeSize ?? o.GenomeSize,
                    stages.Fac?.CountAmbiguous ?? false, stages.Fac?.TrimMasked ?? false);
                stats.Append(FormatAbyssContiguity(contiguity, minLength, name, header: stats.Length == 0));
            }

            files[$"{x}-stats.tab"] = stats.ToString();
            files[$"{x}-stats.csv"] = stats.ToString().Replace('\t', ',');
            string markdown = AbyssTabToMd(stats.ToString());
            files[$"{x}-stats.md"] = markdown;
            files[$"{x}-stats.html"] = PandocAbyssTableHtml(stats.ToString(), markdown);
            return stats.ToString();
        }

        if (goal == AbyssPeGoal.Unitigs || unitigStatsOnly)
        {
            string unitigStats = unitigStatsOnly ? WriteStats([($"{x}-unitigs.fa", unitigs)]) : "";
            return new AbyssPeResult(files, unitigs, "", "", g3, unitigStats) { Database = o.Db ? database.Rows : [] };
        }

        // contigs: the estimates of every paired-end library, merged by abyss-todot
        var libraryDists = new List<string>();
        List<string> names3 = [];
        foreach (var library in peLibraries)
        {
            var distance = new AbyssDistanceOptions { Kmer = k, SeedLength = Math.Max(1, library.S ?? o.S), MinPairs = library.N ?? o.N, MinAlign = library.L ?? o.L };
            if (stages.DistanceEst is { } de) distance = de.Apply(distance);
            if (library.DistanceEst is { } own) distance = own.Apply(distance);
            var (hist3, records3, names, _) = AbyssAlignAndEstimate(mapped[library.Name], extras[library.Name], unitigs, o, distance, database);
            names3 = names;
            files[$"{library.Name}-3.hist"] = hist3;
            string libDist = FormatAbyssDistances(records3, names);
            files[$"{library.Name}-3.dist"] = libDist;
            libraryDists.Add(libDist);
        }

        string dist3 = AbyssMergeDist(libraryDists, names3);
        files[$"{x}-3.dist"] = dist3;
        var overlap = AbyssOverlap(unitigs, g3, dist3, new AbyssOverlapOptions(k, stages.Overlap?.MinOverlap ?? 5, stages.Overlap?.Scaffold ?? true,
            stages.Overlap?.MaskRepeat ?? true, o.StrandSpecific));
        files[$"{x}-4.fa"] = overlap.Fasta;
        string g4 = Graph(overlap.Graph);
        files[$"{x}-4.{ext}"] = g4;
        var sg = stages.SimpleGraph;
        var simple = AbyssSimpleGraph(g4, dist3, new AbyssSimpleGraphOptions(k, sg?.MinPairs ?? o.N, sg?.SeedLength ?? o.S, sg?.DistanceError ?? o.D,
            sg?.Scaffold ?? true, sg?.Extend ?? false, o.SimpleGraphMaxCost ?? AbyssMaxCost));
        if (o.Db)
        {
            var degrees = Degrees(g4);
            string report = simple.Stdout;
            long minimum = AbyssReportedCount(report.Replace("estimate is ", "estimate is:", StringComparison.Ordinal), "distance estimate is");
            long minimumUsed = report.Contains("used in a path is ", StringComparison.Ordinal)
                ? AbyssReportedCount(report.Replace("path is ", "path is:", StringComparison.Ordinal), "used in a path is")
                : uint.MaxValue;
            database.Insert("SimpleGraph", ("K", k), ("V", degrees.Count), ("E", degrees.Sum()),
                ("stat_attempted_path_total", AbyssReportedCount(report, "Total paths attempted")), ("stat_unique_path", AbyssReportedCount(report, "Unique path")),
                ("stat_impossible_path", AbyssReportedCount(report, "No possible paths")), ("stat_no_valid_path", AbyssReportedCount(report, "No valid paths")),
                ("stat_repetitive", AbyssReportedCount(report, "Repetitive")), ("stat_multi_valid_path", AbyssReportedCount(report, "Multiple valid paths")),
                ("stat_too_many", AbyssReportedCount(report, "Too many solutions")), ("stat_too_complex", AbyssReportedCount(report, "Too complex")),
                ("minPairNum_DistanceEst", minimum), ("minPairNum_UsedInPath", minimumUsed));
        }
        string path1 = Paths(simple.Paths);
        files[$"{x}-4.path1"] = path1;
        files[$"{x}-3.fa.fai"] = AbyssFai(unitigs);
        files[$"{x}-4.fa.fai"] = overlap.Fasta.Length == 0 ? "" : AbyssFai(overlap.Fasta);
        var pathCounters = o.Db ? new AbyssDbCounters() : null;
        pathCounters?.Add("K", k);
        var mergePaths = AbyssMergePaths(files[$"{x}-3.fa.fai"] + files[$"{x}-4.fa.fai"], path1,
            new AbyssMergePathsOptions(k, stages.MergePaths?.SeedLength ?? o.S, stages.MergePaths?.GenomeSize ?? o.GenomeSize, stages.MergePaths?.Greedy ?? false,
                OutName: $"{x}-4.path2") { Db = pathCounters });
        if (pathCounters != null) database.Insert("MergePaths", pathCounters);
        string path2 = Paths(mergePaths.Paths);
        files[$"{x}-4.path2"] = path2;
        string path3 = Paths(PathOverlap(g4, path2, AbyssPathOverlapMode.Assemble, o.StrandSpecific).Paths);
        files[$"{x}-4.path3"] = path3;
        string contigs, graph6;
        if (o.Cs)
        {
            string merged = MergeContigs(unitigs + overlap.Fasta, g4, path3, new AbyssMergeContigsOptions(k), out _);
            files[$"{x}-cs.fa"] = merged;
            var reads = peLibraries.SelectMany(l => mapped[l.Name])
                .Concat((singleReads ?? []).Select((r, i) => ("s" + i.ToString(CultureInfo.InvariantCulture), r.Sequence))).ToList();
            contigs = AbyssConsensus(merged, AbyssKAligner(reads, merged, o.L, multimap: true, printSequence: true));
            graph6 = Graph(PathOverlap(g4, path3, AbyssPathOverlapMode.Overlap, false).GraphAdj);
        }
        else
        {
            var consensus5 = PathConsensus(unitigs + overlap.Fasta, g4, path3);
            files[$"{x}-5.path"] = consensus5.OutPath;
            files[$"{x}-5.fa"] = consensus5.ConsensusFasta;
            string g5 = Graph(consensus5.GraphAdj);
            files[$"{x}-5.{ext}"] = g5;
            contigs = MergeContigs(unitigs + overlap.Fasta + consensus5.ConsensusFasta, g5, consensus5.OutPath, new AbyssMergeContigsOptions(k), out _);
            graph6 = Graph(PathOverlap(g5, consensus5.OutPath, AbyssPathOverlapMode.Overlap, false).GraphAdj);
        }

        files[$"{x}-6.fa"] = contigs;
        files[$"{x}-6.{ext}"] = graph6;

        if (goal == AbyssPeGoal.Contigs)
        {
            return new AbyssPeResult(files, unitigs, contigs, "", graph6, "") { Database = o.Db ? database.Rows : [] };
        }

        AbyssScaffoldOptions ScaffoldStage(int pairs, int pairsEnd, AbyssDbCounters? counters) =>
            new(k, MinPairs: pairs, MinPairsEnd: pairsEnd, SeedLength: scaffoldSeed.Start, SeedLengthEnd: scaffoldSeed.End, LineSearch: stages.Scaffold?.LineSearch ?? false,
                GenomeSize: o.GenomeSize, MinGap: stages.Scaffold?.MinGap ?? 50, MaxGap: stages.Scaffold?.MaxGap ?? -1, Complex: stages.Scaffold?.Complex ?? false,
                StrandSpecific: o.StrandSpecific, WriteGraph: true) { Db = counters };

        // scaffolds
        var dots = new List<string> { graph6 };
        foreach (var library in mpLibraries)
        {
            bool alsoPaired = library.PairedEnd; // make sets NAME_l/_s/_n from pe first, so a library in both keeps the paired-end values
            if (library.N == null && !alsoPaired && o.ScaffoldDeN == null && scaffoldNEnd >= 0)
                throw new InvalidOperationException($"DistanceEst: invalid option: `-n{o.ScaffoldN}' (a mate-pair library needs a single number N)");
            int minPairs = library.N ?? (alsoPaired ? o.N : o.ScaffoldDeN ?? scaffoldN);
            int seed = library.S ?? (alsoPaired ? o.S : o.ScaffoldDeS ?? scaffoldS);
            var distance = new AbyssDistanceOptions
            {
                Kmer = k, SeedLength = Math.Max(1, seed), MinPairs = minPairs, MinAlign = library.L ?? (alsoPaired ? null : o.MatePairL) ?? o.L,
                Method = AbyssDistanceMethod.Median,
            };
            if ((stages.ScaffoldDistanceEst ?? stages.DistanceEst) is { } de) distance = de.Apply(distance);
            if (library.DistanceEst is { } own) distance = own.Apply(distance);
            var (hist6, records6, names6, n6) = AbyssAlignAndEstimate(mapped[library.Name], extras[library.Name], contigs, o, distance, database);
            files[$"{library.Name}-6.hist"] = hist6;
            string dot = n6 == 1 ? "" : FormatAbyssDistancesDot(records6, names6, k, seed, minPairs); // DistanceEst calls exit() before its header is flushed
            files[$"{library.Name}-6.dist.dot"] = dot;
            dots.Add(dot);
        }

        var scaffoldCounters = o.Db ? new AbyssDbCounters() : null;
        var scaffold = AbyssScaffold(dots, ScaffoldStage(scaffoldPairs.Start, scaffoldPairs.End, scaffoldCounters));
        if (scaffoldCounters != null) database.Insert("abyss_scaffold", scaffoldCounters);
        string path6 = Paths(scaffold.Paths);
        files[$"{x}-6.path"] = path6;
        files[$"{x}-6.path.dot"] = scaffold.GraphDot;
        var consensus7 = PathConsensus(contigs, graph6, path6);
        files[$"{x}-7.path"] = consensus7.OutPath;
        files[$"{x}-7.fa"] = consensus7.ConsensusFasta;
        string g7 = Graph(consensus7.GraphAdj);
        files[$"{x}-7.{ext}"] = g7;
        string scaffolds = MergeContigs(contigs + consensus7.ConsensusFasta, g7, consensus7.OutPath, new AbyssMergeContigsOptions(k), out _);
        files[$"{x}-8.fa"] = scaffolds;
        string graph8 = Graph(PathOverlap(g7, consensus7.OutPath, AbyssPathOverlapMode.Overlap, false).GraphAdj);
        // the graph goals (scaffolds-graph, long-scaffs-graph) are default goals only with mp; long= needs -8 for abyss-scaffold
        bool graphGoals = goal == AbyssPeGoal.Scaffolds || libraries.Count > 0;
        if (graphGoals || longs.Count > 0) files[$"{x}-8.{ext}"] = graph8;

        // long sequence scaffolding
        // stats depends on the contigs only with paired-end input and on the scaffolds only with mp (which is pe unless given)
        var levels = new List<(string Name, string Fasta)> { ($"{x}-unitigs.fa", unitigs) };
        if (peLibraries.Count > 0) levels.Add(($"{x}-contigs.fa", contigs));
        if (mpLibraries.Count > 0) levels.Add(($"{x}-scaffolds.fa", scaffolds));
        string longScaffolds = "";
        if (longs.Count > 0)
        {
            var targets = IndexAbyssFasta(scaffolds);
            var records = ReadAbyssFasta(scaffolds).Select(r => r.Sequence).ToList();
            var bwa = new BwaMemIndex(targets.Select(t => t.Id).ToList(), records);
            var dists = new List<string> { graph8 };
            foreach (var library in longs)
            {
                var queries = library.Sequences.Select(q => new BwaMemRead(q.Id, q.Sequence)).ToList();
                var alignments = bwa.AlignSingleEnd(queries, new BwaMemOptions { MinSeedLength = o.L },
                    new BwaMemSamOptions { AllAlignments = true, NoPairing = true, NoRescue = true });
                var sam = bwa.SamHeader().Concat(alignments.SelectMany(a => a).Select(a => a.ToSamLine()));
                string dot = string.Concat(AbyssLongSeqDist(sam, k, stages.LongSeqDist?.MinGap ?? 200).Split('\n', StringSplitOptions.RemoveEmptyEntries)
                    .Where(line => !line.Contains("l=", StringComparison.Ordinal)).Select(line => line + "\n"));
                files[$"{library.Name}-8.dist.dot"] = dot;
                dists.Add(dot);
            }

            var longCounters = o.Db ? new AbyssDbCounters() : null;
            var longPairs = stages.Scaffold?.N != null ? scaffoldPairs : (Start: 1, End: -1);
            var longScaffold = AbyssScaffold(dists, ScaffoldStage(longPairs.Start, longPairs.End, longCounters));
            if (longCounters != null) database.Insert("abyss_scaffold", longCounters);
            string path8 = Paths(longScaffold.Paths);
            files[$"{x}-8.path"] = path8;
            files[$"{x}-8.path.{ext}"] = longScaffold.GraphDot;
            var consensus9 = PathConsensus(scaffolds, graph8, path8);
            files[$"{x}-9.path"] = consensus9.OutPath;
            files[$"{x}-9.fa"] = consensus9.ConsensusFasta;
            string g9 = Graph(consensus9.GraphAdj);
            files[$"{x}-9.{ext}"] = g9;
            longScaffolds = MergeContigs(scaffolds + consensus9.ConsensusFasta, g9, consensus9.OutPath, new AbyssMergeContigsOptions(k), out _);
            files[$"{x}-10.fa"] = longScaffolds;
            if (graphGoals) files[$"{x}-10.{ext}"] = Graph(PathOverlap(g9, consensus9.OutPath, AbyssPathOverlapMode.Overlap, false).GraphAdj);
            levels.Add(($"{x}-long-scaffs.fa", longScaffolds));
        }

        string statsTab = WriteStats(levels);

        AbyssFatoAgpResult? scaftigs = null;
        if (o.Scaftigs is { } agpOptions)
        {
            scaftigs = AbyssFatoAgp(scaffolds, agpOptions);
            files[$"{x}-scaffolds-agp.fa"] = files[$"{x}-scaftigs.fa"] = scaftigs.Contigs;
            files[$"{x}-scaffolds.agp"] = files[$"{x}-scaftigs.agp"] = scaftigs.Agp;
        }

        string? sealedScaffolds = null;
        if (o.Sealer is { } sealerOptions)
        {
            // abyss-pe: $(in) $(se) - the files of lib (not of mp), then the single-end reads
            var reads = peLibraries.SelectMany(l => l.Pairs.Select(p => p.Read1).Concat(l.Pairs.Select(p => p.Read2))).Concat(singleReads ?? []).ToList();
            var sealing = AbyssSealer(scaffolds, reads, sealerOptions);
            files[$"{x}-8_scaffold.fa"] = files[$"{x}-scaffolds-sealed.fa"] = sealedScaffolds = sealing.Scaffolds;
            files[$"{x}-8_merged.fa"] = sealing.Merged;
            files[$"{x}-8_log.txt"] = sealing.Log;
            files[$"{x}-8_flanks_1.fa"] = sealing.Flanks1;
            files[$"{x}-8_flanks_2.fa"] = sealing.Flanks2;
        }

        return new AbyssPeResult(files, unitigs, contigs, scaffolds, graph8, statsTab)
        {
            LongScaffolds = longs.Count > 0 ? longScaffolds : null,
            Database = o.Db ? database.Rows : [],
            Scaftigs = scaftigs?.Contigs,
            ScaftigsAgp = scaftigs?.Agp,
            SealedScaffolds = sealedScaffolds,
        };
    }

    /// <summary>The reads of the first file <c>ABYSS</c> loads (the first reads of the first paired-end library, else the single-end reads): those reverse complemented by <c>--SS</c>, and
    /// those discarded: unchaste, shorter than k after trimming, or without a k-mer of A, C, G and T only.</summary>
    private static (int Reversed, int Discarded) AbyssFirstFileCounts(IEnumerable<AbyssPeRead> firstFile, AbyssPeOptions o)
    {
        int reversed = 0, discarded = 0;
        foreach (var read in firstFile)
        {
            if (read.Unchaste && (o.Stages?.Abyss?.Chastity ?? true)) { discarded++; continue; }
            string s = TrimAbyssRead(read.Sequence, read.Quality, o.TrimQuality, o.MaskQuality, o.QualityOffset, o.Stages?.Abyss?.TrimMasked ?? true);
            if (s.Length < o.K) { discarded++; continue; }
            if (o.StrandSpecific) reversed++; // the names of the first reads end in /1
            int run = 0, longest = 0;
            foreach (char c in s)
            {
                run = c is 'A' or 'C' or 'G' or 'T' ? run + 1 : 0;
                longest = Math.Max(longest, run);
            }
            if (longest < o.K) discarded++;
        }

        return (reversed, discarded);
    }

    /// <summary>The <c>awk</c> recipe that writes <c>-indel.fa</c>: the records of <c>-1.fa</c> whose id is named in the popped-bubble file.</summary>
    private static string AbyssIndelContigs(string poppedText, string fasta)
    {
        var ids = poppedText.Split('\n', StringSplitOptions.RemoveEmptyEntries).Select(l => l.Split([' ', '\t'], StringSplitOptions.RemoveEmptyEntries)[0]).ToHashSet(StringComparer.Ordinal);
        var sb = new StringBuilder();
        var lines = fasta.Split('\n');
        for (int i = 0; i + 1 < lines.Length; i++)
        {
            if (!lines[i].StartsWith('>')) continue;
            string id = lines[i][1..].Split(' ')[0];
            if (ids.Contains(id)) sb.Append(lines[i]).Append('\n').Append(lines[i + 1]).Append('\n');
        }

        return sb.ToString();
    }

    /// <summary>The name <c>ABYSS</c> knows a read by: its FASTA reader appends <c>/1</c> or <c>/2</c> of a CASAVA comment (<c>1:N:0:...</c>; an unchaste read without
    /// <see cref="AbyssPeRead.Comment"/> is a first read) to a name of more than two characters that has neither.</summary>
    private static string AbyssAssemblyId(string id, AbyssPeRead r)
    {
        if (id.Length <= 2 || id[^2] == '/') return id;
        if (r.Comment is { Length: >= 4 } comment && comment[1] == ':' && comment[3] == ':') return id + "/" + comment[0];
        return r.Unchaste ? id + "/1" : id;
    }

    private static void CheckAbyssRead(AbyssPeRead? read, string parameter)
    {
        if (string.IsNullOrEmpty(read?.Sequence)) throw new ArgumentException(parameter + ": empty read.", parameter);
        if (read.Quality != null && read.Quality.Length != read.Sequence.Length)
            throw new ArgumentException(parameter + ": sequence and quality must be the same length.", parameter);
    }

    /// <summary>
    /// The read as the ABySS 2.3.7 <c>FastaReader</c> hands it to <c>ABYSS</c>: lower-case (masked) ends are removed, the rest is upper-cased, then, for a read with
    /// qualities, the ends are trimmed to the first and last base of quality at least <paramref name="trimQuality"/> (a read with no such base keeps only its first base)
    /// and bases of quality below <paramref name="maskQuality"/> become <c>N</c>.
    /// </summary>
    /// <param name="sequence">The bases.</param>
    /// <param name="quality">The quality string, or null (FASTA).</param>
    /// <param name="trimQuality"><c>-q</c> (0 = off).</param>
    /// <param name="maskQuality"><c>-Q</c> (0 = off).</param>
    /// <param name="qualityOffset">33, or 64 for <c>--illumina-quality</c>.</param>
    /// <param name="trimMasked">Remove the lower-case ends (false = <c>--no-trim-masked</c>).</param>
    public static string TrimAbyssRead(string sequence, string? quality = null, int trimQuality = 3, int maskQuality = 0, int qualityOffset = 33,
        bool trimMasked = true)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        if (quality != null && quality.Length != sequence.Length) throw new ArgumentException("sequence and quality must be the same length.", nameof(quality));
        int start = 0, end = sequence.Length;
        while (trimMasked && start < end && char.IsAsciiLetterLower(sequence[start])) start++;
        while (trimMasked && end > start && char.IsAsciiLetterLower(sequence[end - 1])) end--;
        string s = sequence[start..end].ToUpperInvariant();
        if (quality == null || s.Length == 0) return s;
        string q = quality[start..end];
        bool Good(char c, int threshold) => c >= qualityOffset + threshold && c <= '~';
        if (trimQuality > 0)
        {
            int first = 0;
            while (first < q.Length && !Good(q[first], trimQuality)) first++;
            int last = q.Length;
            while (last > first && !Good(q[last - 1], trimQuality)) last--;
            if (first == q.Length) { s = s[..1]; q = q[..1]; }
            else { s = s[first..last]; q = q[first..last]; }
        }

        if (maskQuality <= 0) return s;
        var masked = s.ToCharArray();
        for (int i = 0; i < masked.Length; i++)
            if (!Good(q[i], maskQuality)) masked[i] = 'N';
        return new string(masked);
    }

    /// <summary><c>abyss-tabtomd</c>: the table with <c>|</c> before every column after the first and a <c>---</c> row, aligned by <c>column -t</c> (two spaces).</summary>
    private static string AbyssTabToMd(string tab)
    {
        var rows = tab.Split('\n', StringSplitOptions.RemoveEmptyEntries)
            .Select(line => line.Split('\t').Select((f, i) => i == 0 ? f : "|" + f).ToArray()).ToList();
        rows.Insert(1, rows[0].Select((_, i) => i == 0 ? "---" : "|---").ToArray());
        var width = Enumerable.Range(0, rows[0].Length).Select(i => rows.Max(r => r[i].Length)).ToArray();
        var sb = new StringBuilder();
        foreach (var r in rows)
        {
            for (int i = 0; i < r.Length - 1; i++) sb.Append(r[i].PadRight(width[i] + 2));
            sb.Append(r[^1]).Append('\n');
        }

        return sb.ToString();
    }

    /// <summary>
    /// The HTML that pandoc 3.1 writes for that table: relative column widths (all separator cells have three dashes) because the lines are longer than 72 columns,
    /// one <c>thead</c> row and numbered-parity body rows.
    /// </summary>
    private static string PandocAbyssTableHtml(string tab, string markdown)
    {
        var rows = tab.Split('\n', StringSplitOptions.RemoveEmptyEntries).Select(line => line.Split('\t')).ToList();
        static string Escape(string s) => s.Replace("&", "&amp;").Replace("<", "&lt;").Replace(">", "&gt;").Replace("\"", "&quot;");
        bool relative = markdown.Split('\n').Max(l => l.Length) > 72;
        // pandoc adds the table width when the relative widths sum to less than 1 (floating point: e.g. 13 columns)
        double total = 0;
        for (int i = 0; i < rows[0].Length; i++) total += 1.0 / rows[0].Length;
        var sb = new StringBuilder(relative && total < 1 ? "<table style=\"width:100%;\">\n" : "<table>\n");
        if (relative)
        {
            sb.Append("<colgroup>\n");
            for (int i = 0; i < rows[0].Length; i++) sb.Append(CultureInfo.InvariantCulture, $"<col style=\"width: {100 / rows[0].Length}%\" />\n");
            sb.Append("</colgroup>\n");
        }

        sb.Append("<thead>\n<tr class=\"header\">\n");
        foreach (var cell in rows[0]) sb.Append("<th>").Append(Escape(cell)).Append("</th>\n");
        sb.Append("</tr>\n</thead>\n<tbody>\n");
        for (int r = 1; r < rows.Count; r++)
        {
            sb.Append(r % 2 == 1 ? "<tr class=\"odd\">\n" : "<tr class=\"even\">\n");
            foreach (var cell in rows[r]) sb.Append("<td>").Append(Escape(cell)).Append("</td>\n");
            sb.Append("</tr>\n");
        }

        return sb.Append("</tbody>\n</table>\n").ToString();
    }
}
