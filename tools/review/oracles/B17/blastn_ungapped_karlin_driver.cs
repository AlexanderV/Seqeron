// Driver of blastn_ungapped_karlin_oracle.py: prints [lambda, K, H] (or null) of every "reward penalty query" line.
using System.Text.Json;
using Seqeron.Genomics.Alignment;

foreach (var line in File.ReadLines(args[0]))
{
    var f = line.Split(' ');
    var block = BlastUngappedKarlin.ComputeNucleotide(f[2], int.Parse(f[0]), int.Parse(f[1]));
    Console.WriteLine(block is { } b ? JsonSerializer.Serialize(new[] { b.Lambda, b.K, b.H }) : "null");
}
