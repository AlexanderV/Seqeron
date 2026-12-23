// PROTMOTIF-PROSITE-001 — ps_scan options -b, -a, -f and the FTREP post-processing
// Oracle: ps_scan.pl 1.93 with pfscan 2.3 on synthetic data (tools/review/oracles/B14/prosite_postprocessing_options_oracle.py).
using System.Globalization;
using Seqeron.Genomics.Tests.Helpers;
using static Seqeron.Genomics.Analysis.ProteinMotifFinder;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class ProteinMotifFinder_PrositeOptions_Tests
{
    private static IReadOnlyList<PrositeEntry> Read(string resource) =>
        ReadPrositeEntries(new StringReader(OracleData.ReadAllText(resource))).ToList();

    private static readonly IReadOnlyList<PrositeEntry> Entries = Read("prosite_options_synthetic.dat");

    private static readonly PrositeEvaluator Evaluator = new(Read("prosite_options_evaluator.dat"));

    private static readonly (string Name, string Sequence)[] Sequences = OracleData.ReadAllText("prosite_options_sequences.fa")
        .Split('>', StringSplitOptions.RemoveEmptyEntries)
        .Select(record => record.Split('\n'))
        .Select(lines => (lines[0].Trim(), string.Concat(lines.Skip(1).Select(l => l.Trim()))))
        .ToArray();

    private static string[] Expected(string options) => OracleData.ReadLines("prosite_options_ps_scan_oracle.tsv")
        .Where(line => line.StartsWith(options + "\t", StringComparison.Ordinal)).ToArray();

    [TestCase("-m", 0, true, false, "", "")]
    [TestCase("-m -l -1", -1, true, false, "", "")]
    [TestCase("-m -l -2", -2, true, false, "", "")]
    [TestCase("-m --nopp -l -1", -1, false, false, "", "")]
    [TestCase("-m -a", 0, true, true, "", "")]
    [TestCase("-m -a -l -1", -1, true, true, "", "")]
    [TestCase("-m -f SYN00051", 0, true, false, "SYN00051", "")]
    [TestCase("-m -f SYN00052 -l -1", -1, true, false, "SYN00052", "")]
    [TestCase("-m -f SYN00056", 0, true, false, "SYN00056", "")]
    [TestCase("-m -f SYN00053 -p SYN00041", 0, true, false, "SYN00053", "SYN00041")]
    public void ProfileScan_Options_EqualPsScan(
        string options, int level, bool postProcess, bool repeatRulesForAll, string follow, string accessions)
    {
        var scanOptions = new PrositeProfileDatabaseScanOptions(level, postProcess, Accessions: accessions.Length > 0 ? [accessions] : null)
        {
            RepeatRulesForAllProfiles = repeatRulesForAll,
            PostProcessingAccessions = follow.Length > 0 ? [follow] : null,
        };

        var actual = Sequences.SelectMany(s => FindPrositeProfileMatches(s.Sequence, Entries, scanOptions)
            .Select(h => string.Create(CultureInfo.InvariantCulture,
                $"{options}\t{s.Name}\t{h.Accession}\t{h.Match.Start + 1}\t{h.Match.End + 1}\t{h.Level}\t{h.LevelTag}\t{h.Match.NormalizedScore:F3}")))
            .ToList();

        Assert.That(actual, Is.EquivalentTo(Expected(options)).And.Not.Empty);
    }

    [TestCase("-r -b", 0, false)]
    [TestCase("-r -b -l -1", -1, false)]
    [TestCase("-r -b -l 1", 1, false)]
    [TestCase("-r -b -s", 0, true)]
    public void PatternScan_Evaluator_EqualsPsScanB(string options, int level, bool skip)
    {
        var scanOptions = new PrositeDatabaseScanOptions(SkipFrequentMotifs: skip) { Evaluator = Evaluator, EvaluatorLevel = level };

        var actual = Sequences.SelectMany(s => FindPrositeEntryMatches(s.Sequence, Entries, scanOptions)
            .Select(m => $"{options}\t{s.Name}\t{m.Pattern}\t{m.Start + 1}\t{m.End + 1}\t\t{m.LevelTag}\t"))
            .ToList();

        Assert.That(actual, Is.EqualTo(Expected(options)).And.Not.Empty);
    }

    [Test]
    public void Oracle_CoversEveryPostProcessingTag()
    {
        var tags = OracleData.ReadLines("prosite_options_ps_scan_oracle.tsv").Select(line => line.Split('\t')[6]).ToHashSet();

        Assert.That(tags, Is.SupersetOf(new[]
        {
            "PROMOTED_FTREP", "DEMOTED_FTREP", "?R", "?r", "PROMOTED_BY_SYN00052", "PROMOTED_BY_SYN00054", "(0)", "(-1)",
        }));
    }

    // Without -b no hit is tagged; skip-flagged patterns are never evaluated (ps_scan).
    [Test]
    public void PatternScan_LevelTag_OnlyForEvaluatedPatterns()
    {
        const string protein = "MKAGWDEHCKLMPPPTTNASGGHHKPPPGKS";

        var plain = FindPrositeEntryMatches(protein, Entries).ToList();
        var evaluated = FindPrositeEntryMatches(protein, Entries, new PrositeDatabaseScanOptions { Evaluator = Evaluator }).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(plain.Select(m => m.LevelTag), Is.All.Null);
            Assert.That(evaluated.Select(m => (m.Pattern, m.LevelTag)), Is.EqualTo(new (string, string?)[]
            {
                ("PS90001", "(0)"), ("PS90003", null), ("PS90004", null),
            }));
            Assert.That(evaluated.Select(m => m with { LevelTag = null }), Is.EqualTo(plain));
        });
    }

    [Test]
    public void PostProcessingGroup_FollowsLinksInBothDirectionsTransitively() =>
        Assert.Multiple(() =>
        {
            Assert.That(FindPrositePostProcessingGroup(Entries, ["SYN00053"]),
                Is.EqualTo(new[] { "SYN00051", "SYN00052", "SYN00053" }));
            Assert.That(FindPrositePostProcessingGroup(Entries, ["SYN00055", "SYN00041"]),
                Is.EqualTo(new[] { "SYN00041", "SYN00054", "SYN00055", "SYN00056" }));
        });

    [Test]
    public void FollowedAccessions_SelectPatternsAndRejectUnknownOnes()
    {
        var onlyProfiles = new PrositeDatabaseScanOptions { PostProcessingAccessions = ["SYN00051"] };
        var pattern = new PrositeDatabaseScanOptions { PostProcessingAccessions = ["PS90001"] };
        var unknown = new PrositeDatabaseScanOptions { PostProcessingAccessions = ["PS99999"] };

        Assert.Multiple(() =>
        {
            Assert.That(SelectPrositePatterns(Entries, onlyProfiles), Is.Empty);
            Assert.That(SelectPrositePatterns(Entries, pattern).Select(e => e.Accession), Is.EqualTo(new[] { "PS90001" }));
            Assert.That(() => SelectPrositePatterns(Entries, unknown), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => FindPrositeProfileMatches("MKV", Entries,
                new PrositeProfileDatabaseScanOptions { PostProcessingAccessions = ["PS99999"] }), NUnit.Framework.Throws.ArgumentException);
        });
    }

    [Test]
    public void Evaluator_WithoutProfiles_Throws() =>
        Assert.That(() => new PrositeEvaluator(Entries.Where(e => e.Type == PrositeEntryType.Pattern)), NUnit.Framework.Throws.ArgumentException);

    [Test]
    public void Ftrep_WithoutMaximalScore_Throws()
    {
        var broken = Entries.Where(e => e.Accession == "SYN00031")
            .Select(e => e with { PostProcessing = "/FTREP: SYN00031(0|1|11|3);" }).ToList();
        string repeats = Sequences.First(s => s.Name == "SYN00031_0").Sequence;

        Assert.That(() => FindPrositeProfileMatches(repeats, broken), NUnit.Framework.Throws.TypeOf<FormatException>());
    }
}
