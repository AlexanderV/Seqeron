// S3.9, row R12 (a): the plain console program of the package (see S39Probe.csproj). It prints the line S39-MEM of the memory cell and nothing that names a path of the machine.
using SuffixTree.Esa.Tests.S3.Chaining;

namespace S39Probe;

internal static class Program
{
    private const double LimitMb = 320.0;

    private static int Main(string[] args)
    {
        if (args.Length != 2 || args[0] != "memory" || args[1] is not ("i" or "ii" or "iii" or "iv"))
        {
            Console.WriteLine("usage: S39Probe memory <i|ii|iii|iv>");
            return 2;
        }

        ChainMemoryProbe.Result result = ChainMemoryProbe.Run(args[1], LimitMb, "plain");
        Console.WriteLine(result.Line);
        bool met = result.DeltaMb <= LimitMb && result.Clusters > result.Anchors / 100;
        Console.WriteLine($"S39-MEM-VERDICT cell={args[1]} host=plain {(met ? "met" : "NOT MET")}");
        return met ? 0 : 1;
    }
}
