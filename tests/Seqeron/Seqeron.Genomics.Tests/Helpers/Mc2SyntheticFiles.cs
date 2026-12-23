using System.Globalization;
using System.IO.Compression;
using System.Reflection;
using System.Text;

namespace Seqeron.Genomics.Tests.Helpers;

/// <summary>
/// Synthetic MoRFchibi 2.0 (MC2) parameter files of the exact shape and format of the real ones (the real weights are not
/// redistributable and 29 MB), shared by the library and MCP tests; see DisorderPredictor_MoRFchibi_Tests for the formulas.
/// </summary>
internal static class Mc2SyntheticFiles
{
    internal const string AA = "ACDEFGHIKLMNPQRSTVWY";
    private static readonly int[] Div = { 400, 2000, 600, 2000, 800, 2000, 2500, 2000, 60, 2000 };
    private static readonly int[] Size = { 13 * 7 * 7, 13, 19 * 13 * 7, 19, 25 * 19 * 7, 25, 150 * 12000, 150, 10 * 150, 10 };

    internal static byte[] ResourceBytes(string name)
    {
        var asm = typeof(Mc2SyntheticFiles).Assembly;
        string resource = asm.GetManifestResourceNames().Single(n => n.EndsWith(name, StringComparison.Ordinal));
        using var s = asm.GetManifestResourceStream(resource)!;
        using var ms = new MemoryStream();
        s.CopyTo(ms);
        return ms.ToArray();
    }

    internal static MemoryStream ModelZip(int model, byte[]? pickleOverride = null)
    {
        var ms = new MemoryStream();
        using (var zip = new ZipArchive(ms, ZipArchiveMode.Create, leaveOpen: true))
        {
            void Add(string name, byte[] bytes)
            {
                using var s = zip.CreateEntry($"MM{model}/{name}", CompressionLevel.NoCompression).Open();
                s.Write(bytes);
            }
            Add("data.pkl", pickleOverride ?? ResourceBytes("mc2_synth_data.pkl"));
            for (int s = 0; s < 10; s++)
            {
                var floats = new float[Size[s]];
                for (int i = 0; i < floats.Length; i++)
                    floats[i] = (float)((((i * 37L + s * 101L + model * 53L) % 211) - 105) / (double)Div[s]);
                var bytes = new byte[floats.Length * 4];
                Buffer.BlockCopy(floats, 0, bytes, 0, bytes.Length);
                Add($"data/{s}", bytes);
            }
        }
        ms.Position = 0;
        return ms;
    }

    internal static string PotentialTable()
    {
        var sb = new StringBuilder(".\t" + string.Join('\t', AA.Select(c => c.ToString())) + "\n");
        for (int i = 0; i < 20; i++)
            sb.Append(AA[i]).Append('\t')
              .Append(string.Join('\t', Enumerable.Range(0, 20).Select(j => (((i * 3 + j * 5) % 17 - 8) / 3.0).ToString("F2", CultureInfo.InvariantCulture)))).Append('\n');
        return sb.ToString();
    }

    internal static string CountTable()
    {
        var sb = new StringBuilder();
        var tracks = new[] { "Linker", "IDR", "PDB", "P_bind", "N_bind" };
        for (int t = 0; t < tracks.Length; t++)
            for (int r = 0; r < 20; r++)
            {
                if (tracks[t] == "IDR" && AA[r] == 'W') continue;
                sb.Append(tracks[t]).Append('\t').Append(AA[r]).Append('\t')
                  .Append((((t * 7 + r * 11) % 23 + 20) * 3.1).ToString("F4", CultureInfo.InvariantCulture)).Append('\n');
            }
        return sb.ToString();
    }

    internal const string PriorTable = "0\t0.1485\n1\t0.1728\n2\t0.1662\n3\t0.1670\n";

    /// <summary>Writes Models/MM0..3.cnn and Stuff/{P,LNPPI,priors}.tsv, the layout of a clone of the MC2 repository.</summary>
    internal static void WriteDirectory(string directory)
    {
        Directory.CreateDirectory(Path.Combine(directory, "Models"));
        Directory.CreateDirectory(Path.Combine(directory, "Stuff"));
        for (int m = 0; m < 4; m++)
        {
            using var zip = ModelZip(m);
            File.WriteAllBytes(Path.Combine(directory, "Models", $"MM{m}.cnn"), zip.ToArray());
        }
        File.WriteAllText(Path.Combine(directory, "Stuff", "P.tsv"), PotentialTable());
        File.WriteAllText(Path.Combine(directory, "Stuff", "LNPPI.tsv"), CountTable());
        File.WriteAllText(Path.Combine(directory, "Stuff", "priors.tsv"), PriorTable);
    }
}
