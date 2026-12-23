// MHC-MATRIX-001 — opt-in ([Explicit]) test of LoadIedbSmmMatrix / PredictIc50Smm on REAL IEDB SMM / SMMPMBEC matrices.
// Evidence: docs/Evidence/ONCO-MHC-001-Evidence.md (section "IEDB SMM / SMMPMBEC matrices: licence reading, dump tool and opt-in test")
// TestSpec: tests/TestSpecs/MHC-MATRIX-001.md
//
// The IEDB MHC-I package (IEDB_MHC_I-3.1.7) ships its matrices under the Non-Profit Open Software License 3.0 (copyleft), so
// they are not embedded in the MIT-licensed assembly; the user dumps them from their own copy of the package:
//   python3 -I tools/review/oracles/B26/iedb_smm_dump.py --package IEDB_MHC_I-3.1.7.tar.gz --method smm      --out DIR
//   python3 -I tools/review/oracles/B26/iedb_smm_dump.py --package IEDB_MHC_I-3.1.7.tar.gz --method smmpmbec --out DIR
//   SEQERON_IEDB_SMM_DIR=DIR dotnet test ... --filter "FullyQualifiedName~OncologyAnalyzer_IedbSmmDump_Tests"
// The dump script writes, per matrix, <method>__<stem>.matrix.txt (the IEDB text layout LoadIedbSmmMatrix reads) and
// <method>__<stem>.expected.tsv (three peptides per matrix with IC50 = math.pow(10, offset + sum), the logic of seqpredictor.py
// SMMMatrix.predict_peptide_list). For HLA-A-0201-9 the expected file also holds SLYNTVATL, SYFPEITHI and GILGFVFTL, whose IC50s
// were read from the live IEDB web API (https://tools-cluster-interface.iedb.org/tools_api/mhci/, 2026-12-23, HLA-A*02:01, length 9):
//   smm       50.95 / 2931.64 / 48.65        smmpmbec  51.46 / 2880.25 / 45.75   (SLYNTVATL / SYFPEITHI / GILGFVFTL)
// Review run (2026-12-23): all 268 smm and all 270 smmpmbec matrices of the package, worst relative difference to seqpredictor.py < 1e-12.

using System.Globalization;
using PmhcScoringMatrix = Seqeron.Genomics.Oncology.OncologyAnalyzer.PmhcScoringMatrix;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_IedbSmmDump_Tests
{
    private const string DirectoryVariable = "SEQERON_IEDB_SMM_DIR";
    private const string NeedsDump = "Needs matrices dumped by tools/review/oracles/B26/iedb_smm_dump.py from the user's own IEDB MHC-I package: set SEQERON_IEDB_SMM_DIR to that folder.";

    private static string DumpDirectory()
    {
        string? directory = Environment.GetEnvironmentVariable(DirectoryVariable);
        Assert.That(directory, Is.Not.Null.And.Not.Empty, DirectoryVariable + " is not set");
        Assert.That(Directory.Exists(directory), Is.True, directory);
        return directory!;
    }

    private static IEnumerable<(string Name, PmhcScoringMatrix Matrix, List<(string Peptide, double Ic50)> Expected)> DumpedMatrices(string directory)
    {
        foreach (string file in Directory.GetFiles(directory, "*.matrix.txt").OrderBy(f => f, StringComparer.Ordinal))
        {
            string name = Path.GetFileName(file)[..^".matrix.txt".Length];
            string expectedFile = Path.Combine(directory, name + ".expected.tsv");
            Assert.That(File.Exists(expectedFile), Is.True, expectedFile);

            var expected = new List<(string, double)>();
            foreach (string line in File.ReadLines(expectedFile))
            {
                if (line.Length == 0 || line[0] == '#')
                {
                    continue;
                }

                string[] f = line.Split('\t');
                expected.Add((f[0], double.Parse(f[1], NumberStyles.Float, CultureInfo.InvariantCulture)));
            }

            yield return (name, OncologyAnalyzer.LoadIedbSmmMatrix(File.ReadLines(file)), expected);
        }
    }

    // Every dumped matrix loads, has the length of its file name, and PredictIc50Smm equals the seqpredictor.py number
    // (strongest, weakest and one pseudo-random peptide per matrix) to a relative 1e-12.
    [Explicit(NeedsDump)]
    [Test]
    public void LoadIedbSmmMatrix_EveryDumpedMatrix_PredictIc50MatchesSeqpredictor()
    {
        int matrices = 0;
        foreach (var (name, matrix, expected) in DumpedMatrices(DumpDirectory()))
        {
            int length = int.Parse(name[(name.LastIndexOf('-') + 1)..], CultureInfo.InvariantCulture);
            Assert.That(matrix.Rows, Has.Count.EqualTo(length), name);
            Assert.That(expected, Has.Count.GreaterThanOrEqualTo(3), name);

            foreach (var (peptide, ic50) in expected)
            {
                Assert.That(OncologyAnalyzer.PredictIc50Smm(peptide, matrix), Is.EqualTo(ic50).Within(Math.Abs(ic50) * 1e-12),
                    $"{name} {peptide}");
            }

            matrices++;
        }

        Assert.That(matrices, Is.GreaterThan(0), "no *.matrix.txt in " + DirectoryVariable);
    }

    // HLA-A*02:01 9-mer: the three IEDB web API values reproduce (SMM and, if dumped, SMMPMBEC).
    [Explicit(NeedsDump)]
    [TestCase("smm", "SLYNTVATL", 50.95)]
    [TestCase("smm", "SYFPEITHI", 2931.64)]
    [TestCase("smm", "GILGFVFTL", 48.65)]
    [TestCase("smmpmbec", "SLYNTVATL", 51.46)]
    [TestCase("smmpmbec", "SYFPEITHI", 2880.25)]
    [TestCase("smmpmbec", "GILGFVFTL", 45.75)]
    public void LoadIedbSmmMatrix_HlaA0201NineMer_ReproducesIedbWebApi(string method, string peptide, double iedbIc50)
    {
        string file = Path.Combine(DumpDirectory(), method + "__HLA-A-0201-9.matrix.txt");
        Assert.That(File.Exists(file), Is.True, file + " (dump HLA-A*02:01, length 9, method " + method + ")");

        PmhcScoringMatrix matrix = OncologyAnalyzer.LoadIedbSmmMatrix(File.ReadLines(file));

        Assert.That(OncologyAnalyzer.PredictIc50Smm(peptide, matrix), Is.EqualTo(iedbIc50).Within(0.005), $"{method} {peptide}");
    }
}
