// Usage: repeatlib_driver <library path> <query.fa> <out.tsv> [minScore] [seedLength] [minSeedHits]
// Writes one TSV row per hit: name, class/family, start0, end0excl, strand, score, identity, libStart0, libEnd0excl, libLen.
using System.Diagnostics;
using System.Globalization;
using System.Text;
using Seqeron.Genomics.Annotation;

var sw = Stopwatch.StartNew();
var lib = RepeatLibrary.Load(args[0]);
Console.Error.WriteLine($"library: {lib.Count} consensuses, {lib.Sum(c => (long)c.Sequence.Length)} bp, loaded in {sw.Elapsed.TotalSeconds:F1}s");

var seq = new StringBuilder();
foreach (var line in File.ReadLines(args[1])) if (!line.StartsWith('>')) seq.Append(line.Trim());

var opts = new RepeatAnnotationOptions
{
    MinScore = args.Length > 3 ? int.Parse(args[3], CultureInfo.InvariantCulture) : 225,
    SeedLength = args.Length > 4 ? int.Parse(args[4], CultureInfo.InvariantCulture) : 11,
    MinSeedHits = args.Length > 5 ? int.Parse(args[5], CultureInfo.InvariantCulture) : 2,
    PruneDominated = Environment.GetEnvironmentVariable("NO_PRUNE") is null,
    DominanceMargin = double.Parse(Environment.GetEnvironmentVariable("MARGIN") ?? "1.5", CultureInfo.InvariantCulture),
};
sw.Restart();
if (args.Length > 6) lib = lib.Take(int.Parse(args[6], CultureInfo.InvariantCulture)).ToList();
var hits = RepeatLibraryAnnotator.AnnotateRepeats(seq.ToString(), lib, opts);
Console.Error.WriteLine($"{hits.Count} hits for {seq.Length} bp in {sw.Elapsed.TotalSeconds:F1}s");
using var w = new StreamWriter(args[2]);
foreach (var h in hits)
    w.WriteLine(string.Join('\t', h.Name, h.Label, h.Start, h.End, h.Strand, h.Score,
        h.PercentIdentity.ToString("F1", CultureInfo.InvariantCulture), h.LibraryStart, h.LibraryEnd, h.LibraryLength));
