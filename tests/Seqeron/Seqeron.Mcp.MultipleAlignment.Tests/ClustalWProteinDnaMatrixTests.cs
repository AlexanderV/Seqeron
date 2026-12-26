// SPDX-License-Identifier: GPL-3.0-or-later
// Wrappers of the copyleft multiple-alignment assemblies (Kalign 3.3.5, GPL-3.0-or-later and others).
// Part of Seqeron.Mcp.MultipleAlignment, licensed under the GNU General Public License, version 3 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using NUnit.Framework;
using System.IO.Compression;
using System.Text.Json;
using Seqeron.Mcp.Alignment.Tools;
using Seqeron.Mcp.MultipleAlignment.Tools;

namespace Seqeron.Mcp.MultipleAlignment.Tests;

/// <summary>
/// B09 WP110e (F436, R15-6e): the typed tool <c>multiple_align_clustalw</c> on a PROTEIN run with the nucleotide-matrix files of <c>-DNAMATRIX=file</c> / <c>-PWDNAMATRIX=file</c> (<c>userDnaMatrixUse = "commandline"</c>) reproduces the defect of
/// <c>CommandLineParser</c> through the same code as <c>clustalw_command</c> (<c>ClustalWCommandLine.RegisterDnaMatrixFileAsProteinMatrix</c> / <c>RegisterPairwiseDnaMatrixFileAsProteinMatrix</c>): the file NAME becomes the protein matrix. The rows are
/// the protein <c>-ALIGN</c> runs of the groups <c>crossed</c> and <c>typed</c> of the installed clustalw 2.1 (clustalw_matrix_files_oracle.jsonl.gz, every run done twice by the program), translated into the typed parameters; the aligned rows of the output file must be equal,
/// and a run the program refuses must be refused by the tool.
/// </summary>
[TestFixture]
public class ClustalWProteinDnaMatrixTests
{
    private sealed record Row(string Id, string[] Args, Dictionary<string, string> Files, int Rc, Dictionary<string, string> Out);

    private static List<Row> Load()
    {
        using var stream = typeof(ClustalWProteinDnaMatrixTests).Assembly.GetManifestResourceStream("clustalw_matrix_files_oracle.jsonl.gz") ?? throw new InvalidOperationException("Embedded oracle not found.");
        using var gz = new GZipStream(stream, CompressionMode.Decompress);
        using var reader = new StreamReader(gz);
        var rows = new List<Row>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0)
                continue;
            using var doc = JsonDocument.Parse(line);
            var e = doc.RootElement;
            if (e.GetProperty("group").GetString() is not ("crossed" or "typed"))
                continue;
            static Dictionary<string, string> Map(JsonElement x) => x.EnumerateObject().ToDictionary(p => p.Name, p => p.Value.GetString()!, StringComparer.Ordinal);
            rows.Add(new Row(e.GetProperty("id").GetString()!, [.. e.GetProperty("args").EnumerateArray().Select(a => a.GetString()!)], Map(e.GetProperty("files")), e.GetProperty("rc").GetInt32(), Map(e.GetProperty("out"))));
        }

        return rows;
    }

    private static readonly string[] Builtin = ["gonnet", "blosum", "pam", "id"];

    private static readonly HashSet<string> Mapped = ["infile", "type", "align", "matrix", "pwmatrix", "dnamatrix", "pwdnamatrix", "output", "gapopen", "pwgapopen", "negative", "noweights", "maxdiv", "quiet"];

    private static List<(string Name, string Residues)> ReadFasta(string text)
    {
        var list = new List<(string, string)>();
        foreach (string raw in text.Split('\n'))
        {
            string line = raw.TrimEnd('\r');
            if (line.StartsWith('>'))
                list.Add((line[1..].Split((char[])[' ', '\t'])[0], ""));
            else if (line.Length > 0 && list.Count > 0)
                list[^1] = (list[^1].Item1, list[^1].Item2 + line.Trim());
        }

        return list;
    }

    private static Dictionary<string, string> ReadAlignment(string text, bool clustal)
    {
        if (!clustal)
            return ReadFasta(text).ToDictionary(x => x.Name, x => x.Residues, StringComparer.Ordinal);
        var d = new Dictionary<string, string>(StringComparer.Ordinal);
        foreach (string raw in text.Split('\n'))
        {
            string line = raw.TrimEnd('\r');
            if (line.Length == 0 || line.StartsWith(' ') || line.StartsWith("CLUSTAL", StringComparison.Ordinal))
                continue;
            var tokens = line.Split(' ', StringSplitOptions.RemoveEmptyEntries);
            d[tokens[0]] = d.GetValueOrDefault(tokens[0], "") + tokens[1];
        }

        return d;
    }

    [Test]
    public void Protein_DnaMatrixFiles_OnTheCommandLineForm_EqualTheInstalledProgram_ProteinRowsOfTheCrossedGroup()
    {
        var failures = new List<string>();
        int compared = 0, refused = 0, zeroMatrix = 0, builtinName = 0, withFile = 0;
        foreach (var row in Load())
        {
            var flags = new Dictionary<string, string>();
            foreach (string a in row.Args)
            {
                string t = a.TrimStart('-', '/');
                int eq = t.IndexOf('=');
                flags[(eq < 0 ? t : t[..eq]).ToLowerInvariant()] = eq < 0 ? "" : t[(eq + 1)..];
            }

            if (!flags.TryGetValue("type", out string? type) || !type.Equals("protein", StringComparison.OrdinalIgnoreCase) || !flags.ContainsKey("align") || flags.Keys.Any(k => !Mapped.Contains(k)))
                continue;
            // the format of the alignment file the program wrote (the last -OUTPUT of the line decides; the rows with another format are not compared)
            string output = row.Out.Keys.Any(k => k.EndsWith(".fasta", StringComparison.Ordinal)) ? "FASTA" : row.Out.Keys.Any(k => k.EndsWith(".aln", StringComparison.Ordinal)) ? "CLUSTAL" : "";
            if (flags.GetValueOrDefault("output", "CLUSTAL").ToUpperInvariant() is not ("CLUSTAL" or "FASTA") || !(flags.ContainsKey("dnamatrix") || flags.ContainsKey("pwdnamatrix")))
                continue;
            var input = ReadFasta(row.Files[flags["infile"]]);
            string[] sequences = [.. input.Select(x => x.Residues)];

            string? matrix = null, pwMatrix = null, matrixFile = null, pwMatrixFile = null, dnaFile = null, pwDnaFile = null, dnaName = null, pwDnaName = null, dnaBuiltin = null, pwDnaBuiltin = null;
            Dictionary<string, string>? matrixFiles = null;
            if (flags.TryGetValue("matrix", out string? m))
            {
                if (Builtin.Contains(m.ToLowerInvariant())) matrix = m.ToLowerInvariant();
                else { matrixFile = row.Files[m]; matrixFiles = row.Files; }
            }

            if (flags.TryGetValue("pwmatrix", out string? pm))
            {
                if (Builtin.Contains(pm.ToLowerInvariant())) pwMatrix = pm.ToLowerInvariant();
                else pwMatrixFile = row.Files[pm];
            }

            if (flags.TryGetValue("dnamatrix", out string? dm))
            {
                if (dm.ToLowerInvariant() is "iub" or "clustalw") dnaBuiltin = dm;
                else { dnaFile = row.Files[dm]; dnaName = dm; }
            }

            if (flags.TryGetValue("pwdnamatrix", out string? pd))
            {
                if (pd.ToLowerInvariant() is "iub" or "clustalw") pwDnaBuiltin = pd;
                else { pwDnaFile = row.Files[pd]; pwDnaName = pd; }
            }

            double? gapOpen = flags.TryGetValue("gapopen", out string? go) ? double.Parse(go, System.Globalization.CultureInfo.InvariantCulture) : null;
            double? pwGapOpen = flags.TryGetValue("pwgapopen", out string? pg) ? double.Parse(pg, System.Globalization.CultureInfo.InvariantCulture) : null;
            int maxDiv = flags.TryGetValue("maxdiv", out string? md) ? int.Parse(md, System.Globalization.CultureInfo.InvariantCulture) : 30;

            MultipleAlignmentResultDto? got = null;
            Exception? thrown = null;
            try
            {
                got = MultipleAlignmentTools.MultipleAlignClustalW(sequences, gapOpen, null, "clustalw", pwGapOpen, null, 0.5f, maxDiv, flags.ContainsKey("noweights"), flags.ContainsKey("negative"),
                    type: "protein", matrix: matrix, pwMatrix: pwMatrix, matrixFile: matrixFile, matrixFiles: matrixFiles, pwMatrixFile: pwMatrixFile, dnaMatrix: dnaBuiltin, pwDnaMatrix: pwDnaBuiltin,
                    dnaMatrixFile: dnaFile, pwDnaMatrixFile: pwDnaFile, userDnaMatrixUse: "commandline", dnaMatrixFileName: dnaName, pwDnaMatrixFileName: pwDnaName);
            }
            catch (Exception e) when (e is ArgumentException or InvalidOperationException or FormatException)
            {
                thrown = e;
            }

            if (row.Rc != 0)
            {
                if (thrown is null)
                    failures.Add($"{row.Id}: the program stops (status {row.Rc}), the tool returned");
                else
                    refused++;
                continue;
            }

            if (thrown is not null)
            {
                failures.Add($"{row.Id}: {thrown.GetType().Name}: {thrown.Message}");
                continue;
            }

            string file = row.Out.Keys.First(k => k.EndsWith(output == "FASTA" ? ".fasta" : ".aln", StringComparison.Ordinal));
            var expected = ReadAlignment(row.Out[file], output == "CLUSTAL");
            for (int i = 0; i < input.Count; i++)
            {
                if (!expected.TryGetValue(input[i].Name, out string? want) || !string.Equals(want, got!.AlignedSequences[i], StringComparison.Ordinal))
                {
                    failures.Add($"{row.Id} ({string.Join(' ', row.Args)}): row {input[i].Name}: '{got!.AlignedSequences[i]}' expected '{want}'");
                    break;
                }
            }

            compared++;
            if (dnaFile is not null || pwDnaFile is not null)
                withFile++;
            if ((dnaName is not null && Builtin.Contains(dnaName)) || (pwDnaName is not null && Builtin.Contains(pwDnaName)))
                builtinName++;
            if (matrix is null && matrixFile is null && pwMatrix is null && pwMatrixFile is null && (dnaFile is not null || pwDnaFile is not null))
                zeroMatrix++;
        }

        Assert.That(failures, Is.Empty, $"{failures.Count}:\n{string.Join("\n", failures.Take(6))}");
        Assert.Multiple(() =>
        {
            Assert.That(compared, Is.GreaterThanOrEqualTo(300), "protein runs compared with the alignment file of the program");
            Assert.That(withFile, Is.GreaterThanOrEqualTo(300), "runs with a nucleotide-matrix file");
            Assert.That(zeroMatrix, Is.GreaterThanOrEqualTo(10), "runs whose protein matrix is the never-read zero matrix");
            Assert.That(builtinName, Is.GreaterThanOrEqualTo(8), "runs with a file called blosum / pam / gonnet / id");
        });
        TestContext.Out.WriteLine($"compared {compared}, refused {refused}, with file {withFile}, zero matrix {zeroMatrix}, built-in name {builtinName}");
    }

    [Test]
    public void Protein_DnaMatrixFile_Applied_IsIgnored_AndTheCommandLineFormZeroesTheMatrix()
    {
        string[] seqs = ["MKVLAAGIVGLLLAQPSFAKK", "MKVLAAGIVGLLLAQPSFAKR", "MKVLTAGIVGLLLAQPSAAKK", "MQVLAAGIVGLLWAQPSFAKK"];
        const string dna = "# DNA matrix\n A T G C S W R Y K M B V H D N U *\nA 1 -9 1 -9 -9 -1 -1 -9 -9 -1 -9 -1 -1 -1 -1 -9 -4\nT -9 1 -9 1 -9 -1 -9 -1 -1 -9 -1 -9 -1 -1 -1 1 -4\nG 1 -9 1 -9 -1 -9 -1 -9 -1 -9 -1 -1 -9 -1 -1 -9 -4\nC -9 1 -9 1 -1 -9 -9 -1 -9 -1 -1 -1 -1 -9 -1 1 -4\nS -9 -9 -1 -1 -1 -9 -9 -9 -9 -9 -1 -1 -9 -9 -1 -9 -4\nW -1 -1 -9 -9 -9 -1 -9 -9 -9 -9 -9 -9 -1 -1 -1 -1 -4\nR -1 -9 -1 -9 -9 -9 -1 -9 -9 -9 -9 -1 -9 -1 -1 -9 -4\nY -9 -1 -9 -1 -9 -9 -9 -1 -9 -9 -1 -9 -1 -9 -1 -1 -4\nK -9 -1 -1 -9 -9 -9 -9 -9 -1 -9 -1 -9 -9 -1 -1 -1 -4\nM -1 -9 -9 -1 -9 -9 -9 -9 -9 -1 -9 -1 -1 -9 -1 -9 -4\nB -9 -1 -1 -1 -1 -9 -9 -1 -1 -9 -1 -9 -9 -9 -1 -1 -4\nV -1 -9 -1 -1 -1 -9 -1 -9 -9 -1 -9 -1 -9 -9 -1 -9 -4\nH -1 -1 -9 -1 -9 -1 -9 -1 -9 -1 -9 -9 -1 -9 -1 -1 -4\nD -1 -1 -1 -9 -9 -1 -1 -9 -1 -9 -9 -9 -9 -1 -1 -1 -4\nN -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -4\nU -9 1 -9 1 -9 -1 -9 -1 -1 -9 -1 -9 -1 -1 -1 1 -4\n* -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 1\n";
        var plain = MultipleAlignmentTools.MultipleAlignClustalW(seqs, type: "protein");
        var applied = MultipleAlignmentTools.MultipleAlignClustalW(seqs, type: "protein", dnaMatrixFile: dna, pwDnaMatrixFile: dna);
        var viaFile = MultipleAlignmentTools.MultipleAlignClustalW(seqs, type: "protein", dnaMatrixFile: dna, pwDnaMatrixFile: dna, userDnaMatrixUse: "commandline");
        var viaBuiltin = MultipleAlignmentTools.MultipleAlignClustalW(seqs, type: "protein", dnaMatrixFile: dna, pwDnaMatrixFile: dna, userDnaMatrixUse: "commandline", dnaMatrixFileName: "gonnet", pwDnaMatrixFileName: "gonnet");
        // the same command line through clustalw_command
        var files = new Dictionary<string, string> { ["in.fa"] = string.Concat(seqs.Select((s, i) => $">s{i}\n{s}\n")), ["d.mat"] = dna };
        var command = MultipleAlignmentTools.ClustalWCommand(["-INFILE=in.fa", "-TYPE=PROTEIN", "-ALIGN", "-DNAMATRIX=d.mat", "-PWDNAMATRIX=d.mat", "-OUTPUT=FASTA", "-OUTORDER=INPUT"], files);
        var expected = ReadFasta(command.Files["in.fasta"]).Select(x => x.Residues).ToArray();
        Assert.Multiple(() =>
        {
            Assert.That(applied.AlignedSequences, Is.EqualTo(plain.AlignedSequences), "'applied' (the interactive menu) has no effect on a protein run");
            Assert.That(viaFile.AlignedSequences, Is.EqualTo(expected), "the command-line form equals clustalw_command (the zero matrix)");
            Assert.That(viaBuiltin.AlignedSequences, Is.EqualTo(plain.AlignedSequences), "a file called gonnet is the built-in GONNET series, the default");
        });
    }
}
