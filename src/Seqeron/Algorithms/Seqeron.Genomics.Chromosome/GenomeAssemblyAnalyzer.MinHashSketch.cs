namespace Seqeron.Genomics.Chromosome;

// Mash bottom-s sketch comparison of two assemblies (A13-6).
// Sources opened: Ondov et al. 2016 Genome Biol 17:132 (eqs. 1, 4); Mash src/mash/CommandDistance.cpp / Sketch.cpp /
// hash.cpp (the pipeline itself lives in KmerAnalyzer.CreateMinHashSketch / CompareMinHashSketches / MurmurHash3X64_128).
public static partial class GenomeAssemblyAnalyzer
{
    /// <summary>
    /// Mash sketch comparison of two assemblies (<c>mash sketch -s</c> + <c>mash dist</c>).
    /// </summary>
    /// <param name="Assembly1Name">Label of assembly 1.</param>
    /// <param name="Assembly2Name">Label of assembly 2.</param>
    /// <param name="KmerSize">k (1..32).</param>
    /// <param name="SketchSize">Requested sketch size s.</param>
    /// <param name="Seed">MurmurHash3 seed.</param>
    /// <param name="Length1">Mash reference length of assembly 1 (sum of the contigs of length ≥ k).</param>
    /// <param name="Length2">Same for assembly 2.</param>
    /// <param name="SketchHashes1">Hashes held by sketch 1 (min(s, distinct k-mers)).</param>
    /// <param name="SketchHashes2">Hashes held by sketch 2.</param>
    /// <param name="SharedHashes">x of Mash's "x/s" column.</param>
    /// <param name="Denominator">Union hashes visited (s unless a sketch is smaller).</param>
    /// <param name="JaccardEstimate">x / denominator.</param>
    /// <param name="MashDistance">D = −(1/k)·ln(2j/(1+j)) (0 when x = denominator, 1 when x = 0).</param>
    /// <param name="PValue">Mash binomial p-value of at least x shared hashes by chance.</param>
    public readonly record struct AssemblySketchComparison(
        string Assembly1Name,
        string Assembly2Name,
        int KmerSize,
        int SketchSize,
        uint Seed,
        long Length1,
        long Length2,
        int SketchHashes1,
        int SketchHashes2,
        int SharedHashes,
        int Denominator,
        double JaccardEstimate,
        double MashDistance,
        double PValue);

    /// <summary>
    /// Compares two assemblies through Mash bottom-s MinHash sketches (opt-in estimator; the exact comparison of
    /// <see cref="CompareAssemblies"/> stays the default).
    /// </summary>
    /// <remarks>
    /// All contigs of an assembly form one sketch (a multi-FASTA is one genome for <c>mash sketch</c>), k-mers are canonical
    /// (<c>min(w, RC(w))</c>), windows with a non-ACGT symbol are skipped, the hash is MurmurHash3_x64_128 (seed 42 by default;
    /// h1 for k ≥ 17, its low 32 bits otherwise) and the sketch keeps the s smallest distinct hashes. The Jaccard index is
    /// estimated from the merged bottom-s sketches, Mash distance D = −(1/k)·ln(2j/(1+j)) (Ondov et al. 2016, eq. 4). The
    /// sketch pipeline is the canonical <see cref="KmerAnalyzer.CreateMinHashSketch(IEnumerable{string}, int, int, bool, uint)"/>
    /// / <see cref="KmerAnalyzer.CompareMinHashSketches"/> — no private copy of the hash or the merge.
    /// </remarks>
    /// <param name="assembly1">Assembly 1 (id, sequence) records.</param>
    /// <param name="assembly2">Assembly 2 records.</param>
    /// <param name="name1">Label of assembly 1.</param>
    /// <param name="name2">Label of assembly 2.</param>
    /// <param name="kmerSize">k, 1..32 (Mash default 21).</param>
    /// <param name="sketchSize">s ≥ 1 (Mash default 1000).</param>
    /// <param name="seed">Hash seed (Mash default 42).</param>
    /// <returns>The sketch comparison.</returns>
    /// <exception cref="ArgumentNullException">An assembly is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="kmerSize"/> outside 1..32 or <paramref name="sketchSize"/> &lt; 1.</exception>
    public static AssemblySketchComparison CompareAssembliesMinHash(
        IEnumerable<(string Id, string Sequence)> assembly1,
        IEnumerable<(string Id, string Sequence)> assembly2,
        string name1 = "Assembly1",
        string name2 = "Assembly2",
        int kmerSize = 21,
        int sketchSize = KmerAnalyzer.DefaultMashSketchSize,
        uint seed = KmerAnalyzer.DefaultMashSeed)
    {
        ArgumentNullException.ThrowIfNull(assembly1);
        ArgumentNullException.ThrowIfNull(assembly2);

        var s1 = KmerAnalyzer.CreateMinHashSketch(assembly1.Select(a => a.Sequence), kmerSize, sketchSize, canonical: true, seed);
        var s2 = KmerAnalyzer.CreateMinHashSketch(assembly2.Select(a => a.Sequence), kmerSize, sketchSize, canonical: true, seed);
        var c = KmerAnalyzer.CompareMinHashSketches(s1, s2);
        return new AssemblySketchComparison(
            name1, name2, kmerSize, sketchSize, seed, s1.Length, s2.Length, s1.Hashes.Count, s2.Hashes.Count,
            c.SharedHashes, c.Denominator, c.Jaccard, c.Distance, c.PValue);
    }
}
