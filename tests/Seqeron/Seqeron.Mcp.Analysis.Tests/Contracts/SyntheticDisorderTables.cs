using System.Globalization;
using System.Text;
using Seqeron.Genomics.Tests.Helpers;
using Seqeron.Genomics.Tests.Unit.Analysis;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// Synthetic stand-ins for the third-party licensed parameter files of the disorder tools (IUPred2A/ANCHOR2, IUPred 1.0,
/// DisEMBL 1.4, MoRFchibi 2.0): files of the real formats with arbitrary consistent numbers. They exercise the real tool path
/// (file loading, scoring, serialization) but are not the licensed values; real-file parity is in the Evidence of DISORDER-REGION-001.
/// </summary>
internal sealed class SyntheticDisorderTables : IDisposable
{
    private const string AA = "ACDEFGHIKLMNPQRSTVWY";

    private readonly string _root = Path.Combine(Path.GetTempPath(), "seqeron-disorder-tables-" + Guid.NewGuid().ToString("N"));

    public SyntheticDisorderTables()
    {
        Directory.CreateDirectory(Iupred2a);
        Directory.CreateDirectory(Iupred1);
        Directory.CreateDirectory(DisEmbl);
        WriteIupred2a();
        Mc2SyntheticFiles.WriteDirectory(Mc2);
        WriteMetapredict();
        WriteIupred1();
        WriteDisEmbl();
        WriteEspritz();
        PsipredSyntheticWeights.Write(Psipred);
        WriteDisopred3();
    }

    public string Iupred2a => Path.Combine(_root, "iupred2a");

    public string Mc2 => Path.Combine(_root, "mc2");

    /// <summary>Directory holding the synthetic metapredict V1/V2/V3 networks and pLDDT V1/V2 networks under their PyPI file names.</summary>
    public string Metapredict => Path.Combine(_root, "metapredict");

    public string Iupred1 => Path.Combine(_root, "iupred1");

    /// <summary>ESpritz directory layout (model_definition/ensembleD|N|X, models, atchley) built from the synthetic BRNN 3.01 networks of the test data.</summary>
    public string Espritz => Path.Combine(_root, "espritz");

    /// <summary>Synthetic PSIPRED networks (weights.dat, .dat2, .dat3, weights_p2.dat) of the real topology.</summary>
    public string Psipred => Path.Combine(_root, "psipred");

    /// <summary>Synthetic DISOPRED 3.1 data/ directory (the committed test data of DISORDER-PRED-001) and its dso_lib library.</summary>
    public string Disopred3Data => Path.Combine(_root, "disopred3", "data");

    public string Disopred3Library => Path.Combine(_root, "disopred3", "data", "dso_lib");

    public string DisEmbl => Path.Combine(_root, "disembl");

    public void Dispose() => Directory.Delete(_root, recursive: true);

    private void WriteMetapredict()
    {
        Directory.CreateDirectory(Metapredict);
        File.WriteAllBytes(Path.Combine(Metapredict, "meta_predict_disorder_100e_v1.pt"), Mc2SyntheticFiles.ResourceBytes("metapredict_synth_v1.pt"));
        File.WriteAllBytes(Path.Combine(Metapredict, "metameta_2_7_22_nl2_hs20_b32_V3.pt"), Mc2SyntheticFiles.ResourceBytes("metapredict_synth_v2.pt"));
        File.WriteAllBytes(Path.Combine(Metapredict, "epoch099_val_loss1107.08.ckpt"), Mc2SyntheticFiles.ResourceBytes("metapredict_synth_v3.ckpt"));
        File.WriteAllBytes(Path.Combine(Metapredict, "alpha_fold_networkV7_hs100_nL2_200e_all_prot.pt"), Mc2SyntheticFiles.ResourceBytes("metapredict_synth_plddt_v1.pt"));
        File.WriteAllBytes(Path.Combine(Metapredict, "epoch019_val_loss1477.45.ckpt"), Mc2SyntheticFiles.ResourceBytes("metapredict_synth_plddt_v2.ckpt"));
    }

    private void WriteDisopred3()
    {
        string src = Path.Combine(AppContext.BaseDirectory, "TestData", "Disorder", "Disopred3", "data");
        foreach (string file in Directory.EnumerateFiles(src, "*", SearchOption.AllDirectories))
        {
            string target = Path.Combine(Disopred3Data, Path.GetRelativePath(src, file));
            Directory.CreateDirectory(Path.GetDirectoryName(target)!);
            File.Copy(file, target);
        }
    }

    private void WriteEspritz()
    {
        string src = Path.Combine(AppContext.BaseDirectory, "TestData", "Disorder", "espritz");
        Directory.CreateDirectory(Path.Combine(Espritz, "model_definition"));
        File.Copy(Path.Combine(src, "synA.model"), Path.Combine(Espritz, "a.model"));
        File.Copy(Path.Combine(src, "synB.model"), Path.Combine(Espritz, "b.model"));
        File.Copy(Path.Combine(src, "atchley.txt"), Path.Combine(Espritz, "atchley"));
        foreach (var f in new[] { "D", "N", "X" })
            File.WriteAllText(Path.Combine(Espritz, "model_definition", "ensemble" + f), "2\n./a.model\n./b.model\n");
    }

    private static string R(double v) => v.ToString("R", CultureInfo.InvariantCulture);

    private static string Matrix(Func<int, int, double> f)
    {
        var sb = new StringBuilder();
        for (int i = 0; i < AA.Length; i++)
            for (int j = 0; j < AA.Length; j++)
                sb.Append(AA[i]).Append(' ').Append(AA[j]).Append(' ').Append(R(f(i, j))).Append('\n');
        return sb.ToString();
    }

    private static string Histogram(int bins, double origin, double step) =>
        "#  synthetic\n" + string.Concat(Enumerable.Range(0, bins).Select(r => $"{r} {R(origin + r * step)} 0.0 0.0 {R((bins - 1 - r) / (double)(bins - 1))}\n"));

    private void WriteIupred2a()
    {
        var composition = string.Concat(Enumerable.Range(0, AA.Length).Select(k => $"{k + 1}\t{AA[k]}\t{R((k + 3) / 250.0)}\n"));
        File.WriteAllText(Path.Combine(Iupred2a, "iupred2_long_energy_matrix"), Matrix((i, j) => ((i * 7 + j * 13) % 41 - 20) / 9.0));
        File.WriteAllText(Path.Combine(Iupred2a, "iupred2_short_energy_matrix"), Matrix((i, j) => ((i * 5 + j * 3) % 43 - 21) / 7.0));
        File.WriteAllText(Path.Combine(Iupred2a, "anchor2_energy_matrix"), Matrix((i, j) => ((i * 11 + j * 5) % 37 - 18) / 1.0));
        File.WriteAllText(Path.Combine(Iupred2a, "anchor2_interface_comp"), composition);
        File.WriteAllText(Path.Combine(Iupred2a, "long_histogram"), Histogram(120, -0.6, 0.01));
        File.WriteAllText(Path.Combine(Iupred2a, "short_histogram"), Histogram(108, -0.95, 0.05));
    }

    private void WriteIupred1()
    {
        const string order = "GAVLIFPSTCMWYNQDEKRH";
        foreach (var (name, mul) in new[] { ("ss", 7), ("ss_casp", 5) })
        {
            var sb = new StringBuilder();
            for (int i = 0; i < 20; i++)
                for (int j = 0; j < 20; j++)
                    sb.Append($"{i,5} {order[i]} {j,5} {order[j]}    ").Append(((i * mul + j * 11) % 29 - 14) / 6.0 > 0 ? " " : "").Append((((i * mul + j * 11) % 29 - 14) / 6.0).ToString("F8", CultureInfo.InvariantCulture)).Append(" \n");
            File.WriteAllText(Path.Combine(Iupred1, name), sb.ToString());
        }
        foreach (var name in new[] { "histo", "histo_casp" })
        {
            var sb = new StringBuilder("#  -0.8000    0.8000   160\n");
            for (int r = 0; r < 160; r++)
                sb.Append($"{r,5} {-0.8 + r * 0.01,9:F4} {0.0179,10:F4} {0.0,10:F4} {1 - r / 159.0,10:F4} \n");
            File.WriteAllText(Path.Combine(Iupred1, name), sb.ToString());
        }
    }

    // Same construction as DisorderPredictor_MobiDbLite_Tests.SyntheticDisEmbl, split into the three headers of the DisEMBL source.
    private void WriteDisEmbl()
    {
        var files = new Dictionary<string, StringBuilder>
        {
            ["russel.h"] = new(),
            ["bfactor.h"] = new(),
            ["missing.h"] = new(),
        };
        int a = 0;
        foreach (var (prefix, window, hidden, file) in new[] { ("r19_", 19, 30, "russel.h"), ("b41_", 41, 5, "bfactor.h"), ("m9_", 9, 30, "missing.h"), ("m21_", 21, 30, "missing.h") })
            for (int k = 1; k <= 5; k++)
            {
                a++;
                int n = (21 * window + 1) * hidden + (hidden + 1) * 2;
                var texts = files[file];
                texts.Append($"float const {prefix}{k}[(na*{window}+1)*{hidden}+({hidden}+1)*2] = {{\n");
                for (int i = 0; i < n; i++)
                {
                    double v = (((i * 7919L + a * 104729L) % 2003) - 1000) / 700.0;
                    texts.Append(v.ToString("F5", CultureInfo.InvariantCulture));
                    texts.Append(i + 1 < n ? ", " : "\n");
                }
                texts.Append("};\n\n");
            }
        foreach (var (name, text) in files)
            File.WriteAllText(Path.Combine(DisEmbl, name), text.ToString());
    }
}
