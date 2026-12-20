using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;
namespace Seqeron.Genomics.Tests.Unit.Alignment;
[TestFixture]
public class Tmp_Diag_R16
{
    [Test]
    public void Diag()
    {
        var row = OracleData.ReadRows("spades_r16_modes_real.jsonl").Where(r => r.GetProperty("kind").GetString() == "preset").ElementAt(6);
        var reads = SequenceAssembler_DeBruijnSpadesR11_Tests.Reads(row);
        var libs = SequenceAssembler_DeBruijnSpadesR11_Tests.Libraries(row);
        var ks = new[] { 21, 33 };
        var o = SpadesSimplificationOptions.ForMode(SpadesAssemblyMode.SingleCell, true);
        var lines = new List<string>();
        void Run(string n, bool careful, SpadesSimplificationOptions op) => lines.Add($"{n}: {AssembleDeBruijnSpades(reads, ks, null, null, careful, 0, op, libs[0], null, SpadesAssemblyMode.SingleCell).Contigs.Count}");
        Run("sc", false, SpadesSimplificationOptions.ForMode(SpadesAssemblyMode.SingleCell));
        Run("scc", true, o);
        Run("scc+ftc", true, o with { FinalTipClipperCondition = "{ tc_lb 3.5, cb 100000, rctc 10000 }" });
        Run("scc+fbr", true, o with { FinalBulgeRemover = true });
        Run("scc+cbr", true, o with { ComplexBulgeRemover = true });
        Run("scc-rcc", true, o with { RelativeCoverageComponentRemover = false });
        Run("scc-her", true, o with { HiddenEcRemover = false });
        Run("scc-topo", true, o with { Topology = null });
        Run("sc-nocareful-with-scc-options", false, o);
        File.WriteAllLines("/tmp/claude-0/-home-user-Seqeron/9d046af5-c103-5b50-908f-c76c62434cfd/scratchpad/exp/diag.txt", lines);
    }
}
