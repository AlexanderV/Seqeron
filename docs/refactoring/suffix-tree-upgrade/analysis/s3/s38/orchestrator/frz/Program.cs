using SuffixTree.Esa.FrozenS2;
// frz <dir>: every container c<id>.<tag>.sesa is opened with the frozen S2 reader at levels 0,1,2 and asked the forward count of each pattern of c<id>.q (patterns without the separator)
string dir = args[0];
foreach (string line in File.ReadLines(Path.Combine(dir, "manifest.tsv")))
{
    var f = line.Split('\t'); string id = f[0]; char sep = f[1][0];
    string[] pats = File.ReadAllLines(Path.Combine(dir, $"c{id}.q")).Where(p => !p.Contains(sep)).ToArray();
    foreach (string path in Directory.GetFiles(dir, $"c{id}.*.sesa").OrderBy(x => x))
    {
        for (int level = 0; level <= 2; level++)
        {
            string tag = Path.GetFileName(path);
            try
            {
                var (len, counts) = FrozenS2Reader.Open(path, level, pats);
                Console.WriteLine($"{tag}\t{level}\tOK\t{FrozenS2Reader.Version(path)}\t{len}\t{string.Join(",", counts)}");
            }
            catch (Exception e) { Console.WriteLine($"{tag}\t{level}\tEX\t{e.GetType().Name}\t{e.Message.Replace('\n', ' ')}"); }
        }
    }
}
