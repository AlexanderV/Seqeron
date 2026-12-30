using System.Security.Cryptography;
using SuffixTree.Esa;
// hb <dir> <outdir>: containers WITHOUT the new options for 12 option combinations a case; prints sha256 of every container (compiled against the S3.7 head and the S3.8 head with no change)
string dir = args[0], tmp = args[1]; Directory.CreateDirectory(tmp);
foreach (string line in File.ReadLines(Path.Combine(dir, "manifest.tsv")))
{
    var f = line.Split('\t'); string id = f[0]; char sep = f[1][0]; string fa = Path.Combine(dir, f[2]);
    foreach (var (name, fo) in new[] { ("sep", new FastaOptions { Separator = sep }), ("rec", new FastaOptions()), ("norec", new FastaOptions { RecordTable = false }) })
        foreach (bool psi in new[] { true, false })
            foreach (bool rmq in new[] { false, true })
            {
                string target = Path.Combine(tmp, "t.sesa"); if (File.Exists(target)) File.Delete(target);
                try
                {
                    EsaIndexBuilder.Build(IIndexInput.FromFasta(fa, fo), target, new EsaBuildOptions { Fsync = false, Threads = 2, IncludePsi = psi, IncludeRmq = rmq });
                    Console.WriteLine($"{id}\t{name}\t{psi}\t{rmq}\t{Convert.ToHexString(SHA256.HashData(File.ReadAllBytes(target)))}");
                }
                catch (Exception e) { Console.WriteLine($"{id}\t{name}\t{psi}\t{rmq}\tEX:{e.GetType().Name}"); }
            }
}
