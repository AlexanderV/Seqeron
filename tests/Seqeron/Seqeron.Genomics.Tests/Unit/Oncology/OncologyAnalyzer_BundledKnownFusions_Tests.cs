using System.Security.Cryptography;
using System.Text;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

/// <summary>
/// ONCO-FUSION-002 (B23 A1-32): the known-fusion lists of the Arriba v2.5.1 release (Mitelman Database).
/// Expected counts, checksums and lines were read from the release files with zcat / awk / sha256sum, not from the library.
/// </summary>
[TestFixture]
[Category("ONCO-FUSION-002")]
public class OncologyAnalyzer_BundledKnownFusions_Tests
{
    [TestCase(OncologyAnalyzer.HumanAssembly.GRCh38, 542, 624, "675d25284b0cab512b727ea883c1b12da7d8327626587780e43313ed67d70789")]
    [TestCase(OncologyAnalyzer.HumanAssembly.GRCh37, 545, 606, "53da96f6bcb5901837a0ff1c7c01403b5a8eefd82a04e72b5425e823793865c1")]
    public void Lines_AreTheUnmodifiedReleaseFile(OncologyAnalyzer.HumanAssembly assembly, int pairs, int ranges, string sha256)
    {
        IReadOnlyList<string> lines = OncologyAnalyzer.GetBundledArribaKnownFusionLines(assembly);
        Assert.Multiple(() =>
        {
            Assert.That(lines.Count(l => l.StartsWith('#')), Is.EqualTo(pairs));
            Assert.That(lines.Count(l => !l.StartsWith('#')), Is.EqualTo(ranges));
            byte[] text = Encoding.UTF8.GetBytes(string.Concat(lines.Select(l => l + "\n")));
            Assert.That(Convert.ToHexStringLower(SHA256.HashData(text)), Is.EqualTo(sha256));
        });
    }

    [Test]
    public void Lines_UnknownAssembly_Throws() =>
        Assert.Throws<ArgumentOutOfRangeException>(
            () => OncologyAnalyzer.GetBundledArribaKnownFusionLines((OncologyAnalyzer.HumanAssembly)7));

    [Test]
    public void MitelmanFusions_AreTheUnionOfBothFiles()
    {
        IReadOnlyDictionary<string, string> known = OncologyAnalyzer.GetBundledMitelmanFusions();
        Assert.Multiple(() =>
        {
            Assert.That(known, Has.Count.EqualTo(545));
            Assert.That(known.Values, Is.All.EqualTo("Mitelman"));
            foreach (string pair in new[] { "BCR::ABL1", "EML4::ALK", "TMPRSS2::ERG", "CD74::ROS1", "KIF5B::RET", "ETV6::NTRK3", "PML::RARA", "EWSR1::FLI1", "NUP98::WHSC1L1" })
            {
                Assert.That(known.ContainsKey(pair), pair);
            }
        });
    }

    [Test]
    public void MitelmanFusions_WithMatchKnownFusions_AreDirectional()
    {
        IReadOnlyDictionary<string, string> known = OncologyAnalyzer.GetBundledMitelmanFusions();
        OncologyAnalyzer.FusionCall Call(string g5, string g3) => new(g5, g3, 5, 4, 9, OncologyAnalyzer.FusionReadingFrame.InFrame);
        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.MatchKnownFusions(Call("eml4", "alk"), known).Annotation, Is.EqualTo("Mitelman"));
            Assert.That(OncologyAnalyzer.MatchKnownFusions(Call("ALK", "EML4"), known).IsKnown, Is.False);
            Assert.That(OncologyAnalyzer.MatchKnownFusions(Call("ALK", "EML4"), known, orientationAmbiguous: true).IsReciprocalMatch);
            Assert.That(OncologyAnalyzer.MatchKnownFusions(Call("GAPDH", "ACTB"), known).IsKnown, Is.False);
        });
    }

    // A2-4: Arriba calls a deletion shorter than 400 kb "deletion/read-through" (output_fusions.cpp): the flag leaves open whether a fusion gene or a read-through transcript was found.
    // Every Mitelman pair whose genes lie within 400 kb on the bundled coordinates must be found with the geometry, without it, and with the flag set.
    [TestCase(OncologyAnalyzer.HumanAssembly.GRCh38)]
    [TestCase(OncologyAnalyzer.HumanAssembly.GRCh37)]
    public void MitelmanFusions_WithinReadThroughDistance_AreFoundWithAndWithoutGeometry(OncologyAnalyzer.HumanAssembly assembly)
    {
        IReadOnlyDictionary<string, string> known = OncologyAnalyzer.GetBundledMitelmanFusions();
        var flagged = new SortedSet<string>(StringComparer.Ordinal);
        var tested = new HashSet<string>();
        Assert.Multiple(() =>
        {
            foreach (var (gene5, gene3, geometry) in PairsWithinReadThroughDistance(assembly))
            {
                string designation = gene5 + "::" + gene3;
                var candidate = new OncologyAnalyzer.FusionCandidate(gene5, gene3, 3, 3, 4);
                OncologyAnalyzer.FusionCall with = OncologyAnalyzer.DetectFusions([candidate with { Geometry = geometry }]).Single();
                OncologyAnalyzer.FusionCall without = OncologyAnalyzer.DetectFusions([candidate]).Single();
                var expected = new OncologyAnalyzer.KnownFusionMatch(designation, true, "Mitelman");
                Assert.That(OncologyAnalyzer.MatchKnownFusions(with, known), Is.EqualTo(expected), $"{designation} with geometry");
                Assert.That(OncologyAnalyzer.MatchKnownFusions(without, known), Is.EqualTo(expected), $"{designation} without geometry");
                Assert.That(OncologyAnalyzer.MatchKnownFusions(without with { IsReadThrough = true }, known), Is.EqualTo(expected), $"{designation} flagged");
                tested.Add(designation);
                if (with.IsReadThrough)
                {
                    flagged.Add(designation);
                }
            }

            // Counted with a script on the release files; the other pairs lie on opposite strands or in the reverse order (inversion, duplication).
            Assert.That(tested, Has.Count.EqualTo(55));
            Assert.That(flagged, Is.EqualTo(new[] { "DNAJB1::PRKACA", "EIF3E::RSPO2", "GOPC::ROS1", "MTAP::CDKN2B-AS1", "P2RY8::CRLF2", "STIL::TAL1" }));
        });
    }

    // The 5' gene is transcribed towards the breakpoint, the 3' gene away from it; gene1 is the one with the lower breakpoint (Arriba). The breakpoints are the facing ends of the two gene ranges.
    private static IEnumerable<(string Gene5, string Gene3, OncologyAnalyzer.FusionBreakpointGeometry Geometry)> PairsWithinReadThroughDistance(OncologyAnalyzer.HumanAssembly assembly)
    {
        string[] pair = [];
        foreach (string line in OncologyAnalyzer.GetBundledArribaKnownFusionLines(assembly))
        {
            if (line.StartsWith('#'))
            {
                pair = line[1..].Split('\t');
                continue;
            }

            string[] columns = line.Split('\t');
            var five = Range(columns[0]);
            var three = Range(columns[1]);
            if (five.Contig != three.Contig)
            {
                continue;
            }

            bool fiveIsLower = five.Start <= three.Start;
            var (low, high) = fiveIsLower ? (five, three) : (three, five);
            if (high.Start - low.End >= 400_000)
            {
                continue;
            }

            var direction5 = five.Forward ? OncologyAnalyzer.BreakpointDirection.Downstream : OncologyAnalyzer.BreakpointDirection.Upstream;
            var direction3 = three.Forward ? OncologyAnalyzer.BreakpointDirection.Upstream : OncologyAnalyzer.BreakpointDirection.Downstream;
            yield return (pair[0], pair[1], new OncologyAnalyzer.FusionBreakpointGeometry(
                low.Contig, Math.Min(low.End, high.Start), fiveIsLower ? direction5 : direction3, low.Start, low.End, low.Forward,
                high.Contig, Math.Max(low.End, high.Start), fiveIsLower ? direction3 : direction5, high.Start, high.End, high.Forward));
        }

        static (bool Forward, string Contig, long Start, long End) Range(string text) // "+7:151085831-151144436", or one position
        {
            string[] parts = text[1..].Split(':');
            string[] bounds = parts[1].Split('-');
            return (text[0] == '+', parts[0], long.Parse(bounds[0]), long.Parse(bounds[^1]));
        }
    }

    // Every range of the bundled files parses with the Arriba range syntax, on every human contig.
    [TestCase(OncologyAnalyzer.HumanAssembly.GRCh38)]
    [TestCase(OncologyAnalyzer.HumanAssembly.GRCh37)]
    public void Lines_ParseAsArribaRanges(OncologyAnalyzer.HumanAssembly assembly)
    {
        var contigs = Enumerable.Range(1, 22).Select(i => i.ToString()).Concat(["X", "Y", "MT"])
            .Select((name, index) => (name, index)).ToDictionary(c => c.name, c => c.index);
        var genes = new Dictionary<string, OncologyAnalyzer.ArribaGene>();
        Assert.Multiple(() =>
        {
            foreach (string line in OncologyAnalyzer.GetBundledArribaKnownFusionLines(assembly).Where(l => !l.StartsWith('#')))
            {
                string[] columns = line.Split('\t');
                Assert.That(columns, Has.Length.EqualTo(3), line);
                Assert.That(OncologyAnalyzer.ParseArribaBlacklistItem(columns[0], contigs, genes, false), Is.Not.Null, line);
                Assert.That(OncologyAnalyzer.ParseArribaBlacklistItem(columns[1], contigs, genes, false), Is.Not.Null, line);
            }
        });
    }
}
