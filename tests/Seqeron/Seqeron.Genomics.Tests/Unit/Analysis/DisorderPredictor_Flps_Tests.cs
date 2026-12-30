// DISORDER-LC-001 — fLPS compositional-bias detector (audit R6-A2, F204)
// Evidence: docs/Evidence/DISORDER-LC-001-Evidence.md (section fLPS); TestSpec: tests/TestSpecs/DISORDER-LC-001.md
// Source: Harrison PM (2017) BMC Bioinformatics 18:476; fLPS.c / tables.h of github.com/pmharrison/flps (BSD-3-clause).
// Locked values: TestData/Disorder/flps_oracle.txt.gz = the UNMODIFIED fLPS.c built with gcc -O2 (glibc 2.39) and run once per sequence on
// 30 real yeast proteins + 100 seeded random sequences for 17 option sets, plus the package's own published example outputs for the 30 real
// sequences (tools/review/oracles/B15/flps/gen_flps_oracle.py). The small cases below are outputs of the same binary.

using System.IO.Compression;
using System.Text;
using Seqeron.Genomics.Analysis;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class DisorderPredictor_Flps_Tests
{
    private sealed record Section(string Name, string Args, string Body);

    private static readonly Lazy<(List<Section> Configs, List<Section> Published, string Composition)> Bundle = new(LoadBundle);

    private static void Resource(string suffix, out Stream stream)
    {
        var asm = typeof(DisorderPredictor_Flps_Tests).Assembly;
        string name = asm.GetManifestResourceNames().Single(n => n.EndsWith(suffix, StringComparison.Ordinal));
        stream = asm.GetManifestResourceStream(name)!;
    }

    private static string InputFasta()
    {
        Resource("flps_oracle_input.fasta", out var s);
        using var r = new StreamReader(s);
        return r.ReadToEnd();
    }

    private static (List<Section>, List<Section>, string) LoadBundle()
    {
        Resource("flps_oracle.txt.gz", out var s);
        using var gz = new GZipStream(s, CompressionMode.Decompress);
        using var r = new StreamReader(gz, Encoding.Latin1);
        string text = r.ReadToEnd();
        var configs = new List<Section>();
        var published = new List<Section>();
        string composition = string.Empty;
        foreach (string part in text.Split("@@", StringSplitOptions.RemoveEmptyEntries))
        {
            int nl = part.IndexOf('\n');
            string[] head = part[..nl].Split('\t');
            string body = part[(nl + 1)..];
            if (head[0] == "COMPOSITION") composition = body;
            else if (head[0] == "CONFIG") configs.Add(new Section(head[1], head[2], body));
            else published.Add(new Section(head[1], head[2], body));
        }
        return (configs, published, composition);
    }

    private static IEnumerable<string> ConfigNames() => Bundle.Value.Configs.Select(c => c.Name);

    private static IEnumerable<string> PublishedNames() => Bundle.Value.Published.Select(c => c.Name);

    private static (DisorderPredictor.FlpsOptions Options, DisorderPredictor.CompositionalBiasFormat Format, bool HeaderFooter) Parse(string args)
    {
        string[] t = args.Length == 0 ? [] : args.Split(' ');
        int m = 15, M = 500;
        double thr = 1e-3;
        var bg = DisorderPredictor.CompositionalBiasBackground.Domains;
        IReadOnlyDictionary<char, double>? user = null;
        bool single = false, d = false;
        var fmt = DisorderPredictor.CompositionalBiasFormat.Short;
        var queue = new Queue<string>(t);
        while (queue.Count > 0)
        {
            string a = queue.Dequeue();
            switch (a)
            {
                case "-o": fmt = Enum.Parse<DisorderPredictor.CompositionalBiasFormat>(queue.Dequeue(), true); break;
                case "-m": m = int.Parse(queue.Dequeue()); break;
                case "-M": M = int.Parse(queue.Dequeue()); break;
                case "-t": thr = double.Parse(queue.Dequeue(), System.Globalization.CultureInfo.InvariantCulture); break;
                case "-t1e-05": thr = 1e-5; break;
                case "-s": single = true; break;
                case "-d": d = true; break;
                case "-c":
                    string c = queue.Dequeue();
                    if (c == "equal") bg = DisorderPredictor.CompositionalBiasBackground.Equal;
                    else { bg = DisorderPredictor.CompositionalBiasBackground.User; user = DisorderPredictor.ParseCompositionalBiasComposition(Bundle.Value.Composition); }
                    break;
                default: throw new InvalidOperationException(a);
            }
        }
        return (new DisorderPredictor.FlpsOptions(m, M, thr, bg, user, single), fmt, d);
    }

    [TestCaseSource(nameof(ConfigNames))]
    public void Oracle_ReproducesTheProgramOutput_ByteForByte(string name)
    {
        var cfg = Bundle.Value.Configs.Single(c => c.Name == name);
        var (options, format, d) = Parse(cfg.Args);
        var results = DisorderPredictor.DetectCompositionalBiasFasta(InputFasta(), options);
        Assert.That(results, Has.Count.EqualTo(130));
        string actual = DisorderPredictor.FormatCompositionalBias(results, format, d);
        Assert.That(actual, Is.EqualTo(cfg.Body));
    }

    [Test]
    public void Oracle_Covers_SingleMultipleAndWhole_AndTheOutputFormats()
    {
        string all = string.Join("\n", Bundle.Value.Configs.Select(c => c.Body));
        Assert.That(all, Does.Contain("\tSINGLE\t").And.Contain("\tMULTIPLE\t").And.Contain("\tWHOLE\t"));
        Assert.That(Bundle.Value.Configs.Single(c => c.Name == "default_masked").Body, Does.Contain("X"));
        Assert.That(Bundle.Value.Configs.Single(c => c.Name == "d_long").Body, Does.Contain("\n<").And.Contain("#MULTIPLE="));
        Assert.That(Bundle.Value.Configs.Count(c => c.Body.Contains("MULTIPLE")), Is.GreaterThanOrEqualTo(8));
    }

    private static string RowKey(string line)
    {
        // The rank column and the order of rows with equal P-values depend on the sort of the platform (the published outputs come from macOS).
        var f = line.Split('\t');
        return string.Join('\t', f.Take(2).Concat(f.Skip(3)));
    }

    [TestCaseSource(nameof(PublishedNames))]
    public void PublishedExampleOutputs_AreReproduced_UpToTheRankColumn(string name)
    {
        var pub = Bundle.Value.Published.Single(c => c.Name == name);
        var (options, format, _) = Parse(pub.Args);
        string[] names = pub.Body.Split('\n').Where(l => l.Length > 0 && (format != DisorderPredictor.CompositionalBiasFormat.Masked || l[0] == '>'))
            .Select(l => format == DisorderPredictor.CompositionalBiasFormat.Masked ? l[1..].Split('\t')[0] : l.Split('\t')[0]).Distinct().ToArray();
        Assert.That(names, Has.Length.GreaterThanOrEqualTo(20));

        var results = DisorderPredictor.DetectCompositionalBiasFasta(InputFasta(), options)
            .Where(r => names.Contains(r.Name.Split(' ')[0])).ToList();
        string actual = DisorderPredictor.FormatCompositionalBias(results, format);
        if (format == DisorderPredictor.CompositionalBiasFormat.Masked)
        {
            // header entries are listed in P-value order; equal P-values may be swapped between platforms
            static string[] Norm(string text) => text.Split('\n').Where(l => l.Length > 0)
                .Select(l => l[0] == '>' ? string.Join(' ', l.Split(' ').OrderBy(x => x, StringComparer.Ordinal)) : l).ToArray();
            Assert.That(Norm(actual), Is.EqualTo(Norm(pub.Body)));
        }
        else
        {
            var expected = pub.Body.Split('\n').Where(l => l.Length > 0).Select(RowKey).OrderBy(x => x, StringComparer.Ordinal).ToArray();
            var got = actual.Split('\n').Where(l => l.Length > 0).Select(RowKey).OrderBy(x => x, StringComparer.Ordinal).ToArray();
            Assert.That(got, Is.EqualTo(expected));
        }
    }

    // ---- tables.h as data ------------------------------------------------------------------------------------------------------------

    [Test]
    public void EmbeddedTables_AreTheFlpsTables()
    {
        Assert.That(DisorderPredictor.FlpsLogFactorial(0), Is.EqualTo(0.0));
        Assert.That(DisorderPredictor.FlpsLogFactorial(2), Is.EqualTo(0.30103));
        Assert.That(DisorderPredictor.FlpsLogFactorial(20000), Is.EqualTo(77337.3));
        // default_threshold_table row 5 (window size 5) and row 1000
        Assert.That(Enumerable.Range(0, 21).Select(r => DisorderPredictor.FlpsEmbeddedThreshold(false, 5, r)),
            Is.EqualTo(new[] { 4, 3, 4, 4, 3, 4, 3, 4, 4, 4, 3, 3, 3, 3, 3, 4, 4, 4, 3, 2, 3 }));
        Assert.That(Enumerable.Range(0, 21).Select(r => DisorderPredictor.FlpsEmbeddedThreshold(false, 1000, r)),
            Is.EqualTo(new[] { 103, 30, 77, 88, 58, 90, 37, 70, 84, 118, 37, 63, 67, 63, 68, 96, 85, 88, 28, 5, 56 }));
        Assert.That(Enumerable.Range(0, 21).Select(r => DisorderPredictor.FlpsEmbeddedThreshold(true, 5, r)), Is.All.EqualTo(4));
        // the initialiser lists 1000 rows of the [1001][21] array: row 1001 is zero
        Assert.That(Enumerable.Range(0, 21).Select(r => DisorderPredictor.FlpsEmbeddedThreshold(false, 1001, r)), Is.All.EqualTo(0));
    }

    // ---- small cases, outputs of the unmodified program ------------------------------------------------------------------------------

    private const string PolyS50 = "polyS\tSINGLE\t1\t1\t50\t50\t7.884e-58\t{S}\npolyS\tWHOLE\t1\t1\t50\t50\t7.884e-58\t{S}\n";

    [Test]
    public void PolyS50_ShortLongMasked_AsTheProgramPrints()
    {
        var r = DisorderPredictor.DetectCompositionalBias("polyS", new string('S', 50));
        Assert.That(DisorderPredictor.FormatCompositionalBias([r]), Is.EqualTo(PolyS50));
        Assert.That(DisorderPredictor.FormatCompositionalBias([r], DisorderPredictor.CompositionalBiasFormat.Long),
            Is.EqualTo("polyS\tSINGLE\t1\t1\t50\t50\t7.884e-58\t{S}\t-57.103\t1\t15\tSSSSSSSSSSSSSSS\t|\t" + new string('S', 50) + "\t|\n"
                       + "polyS\tWHOLE\t1\t1\t50\t50\t7.884e-58\t{S}\n"));
        Assert.That(DisorderPredictor.FormatCompositionalBias([r], DisorderPredictor.CompositionalBiasFormat.Masked),
            Is.EqualTo(">polyS\t1{S}50=7.884e-58 \n" + new string('X', 50) + "\n"));
    }

    [Test]
    public void PolyS50_ClosedForm_BinomialAllSuccesses()
    {
        // k = n: log10 P = n x log10(f); fLPS's log10 n! cancels exactly. f(S) = 0.0721 (SCOP domains background).
        var region = DisorderPredictor.DetectCompositionalBias("p", new string('S', 50)).Single.Single();
        Assert.That(region.Log10PValue, Is.EqualTo(50 * Math.Log10(0.0721)).Within(1e-12));
        Assert.That((region.Start, region.End, region.ResidueCount, region.Signature), Is.EqualTo((1, 50, 50, "S")));
        Assert.That(region.CoreStart, Is.EqualTo(1));
        Assert.That(region.Core, Is.EqualTo(new string('S', 15)));
    }

    [Test]
    public void UnderflowingPValue_IsPrintedAsZero_AsCPrintf()
    {
        var r = DisorderPredictor.DetectCompositionalBias("s400", new string('S', 400));
        Assert.That(DisorderPredictor.FormatCompositionalBias([r]),
            Is.EqualTo("s400\tSINGLE\t1\t1\t400\t400\t0.000e+00\t{S}\ns400\tWHOLE\t1\t1\t400\t400\t0.000e+00\t{S}\n"));
    }

    [Test]
    public void Fasta_ReadsTheProgramWay_PreHeaderLinesJoinTheFirstRecord_FirstWordIsTheName()
    {
        const string fasta = "SSSSSSSSSSSSSSSSSSSS\n>a b\nAAAAAAAAAAAAAAAAAAAA\nAAAAAAAAAAAAAAAAAAAAAAAA\n>\nPPPPPPPPPPPPPPPPPPPPPPPPPPP\n> empty\n>last\nggggggggggggggggggggg\n";
        var results = DisorderPredictor.DetectCompositionalBiasFasta(fasta);
        Assert.That(results.Select(r => r.Name), Is.EqualTo(new[] { "a", "", "", "last" }));
        Assert.That(DisorderPredictor.FormatCompositionalBias(results), Is.EqualTo(
            "a\tSINGLE\t1\t21\t64\t44\t2.238e-49\t{A}\na\tSINGLE\t2\t1\t20\t20\t1.441e-23\t{S}\n"
            + "a\tWHOLE\t1\t1\t64\t44\t8.579e-34\t{A}\na\tWHOLE\t2\t1\t64\t20\t1.051e-08\t{S}\n"
            + "\tSINGLE\t1\t1\t27\t27\t1.179e-36\t{P}\n\tWHOLE\t1\t1\t27\t27\t1.179e-36\t{P}\n"
            + "last\tSINGLE\t1\t1\t21\t21\t1.786e-25\t{G}\nlast\tWHOLE\t1\t1\t21\t21\t1.786e-25\t{G}\n"));
        Assert.That(DisorderPredictor.FormatCompositionalBias(results, DisorderPredictor.CompositionalBiasFormat.Masked), Is.EqualTo(
            ">a\t21{A}64=2.238e-49 1{S}20=1.441e-23 \n" + new string('X', 64) + "\n"
            + ">\t1{P}27=1.179e-36 \n" + new string('X', 27) + "\n"
            + ">\t\n\n"
            + ">last\t1{G}21=1.786e-25 \n" + new string('X', 21) + "\n"));
    }

    [Test]
    public void TextWithoutHeader_IsOneRecordWithTheEmptyName_AndEmptyTextAnEmptyMaskedRecord()
    {
        var r = DisorderPredictor.DetectCompositionalBiasFasta("SSSSSSSSSSSSSSSSSSSSSSSS");
        Assert.That(DisorderPredictor.FormatCompositionalBias(r), Is.EqualTo("\tSINGLE\t1\t1\t24\t24\t3.894e-28\t{S}\n\tWHOLE\t1\t1\t24\t24\t3.894e-28\t{S}\n"));
        Assert.That(DisorderPredictor.FormatCompositionalBias(r, DisorderPredictor.CompositionalBiasFormat.Masked), Is.EqualTo(">\t1{S}24=3.894e-28 \n" + new string('X', 24) + "\n"));

        var empty = DisorderPredictor.DetectCompositionalBiasFasta(string.Empty);
        Assert.That(empty, Has.Count.EqualTo(1));
        Assert.That(DisorderPredictor.FormatCompositionalBias(empty), Is.Empty);
        Assert.That(DisorderPredictor.FormatCompositionalBias(empty, DisorderPredictor.CompositionalBiasFormat.Masked), Is.EqualTo(">\t\n\n"));
    }

    [Test]
    public void MaskedSequence_IsPrintedInLinesOf80_WithTheFinalPartialLine_EvenWhenEmpty()
    {
        string s = "YKNTARICGENSIPVEWIAHQKGPGDFYYRFFAAHHGGLMHVHGHPLANQGFKDMLYWAYMDLNLSMGSSGCKANPAVQNPWARCGYHEIRNTNTKREWNLCQDHMTYNFMKVDLMLGDFLSGCDYVPCIYNKRQFCCSMHFWFQEGQNFCQLFRYGTRS";
        var r = DisorderPredictor.DetectCompositionalBias("len160", s);
        Assert.That(DisorderPredictor.FormatCompositionalBias([r], DisorderPredictor.CompositionalBiasFormat.Masked), Is.EqualTo(
            ">len160\t31{H}45=1.186e-05 72{C}151=3.900e-05 136{F}154=6.080e-04 102{CF}151=1.103e-05 \n"
            + "YKNTARICGENSIPVEWIAHQKGPGDFYYRFFAAXXGGLMXVXGXPLANQGFKDMLYWAYMDLNLSMGSSGXKANPAVQN\n"
            + "PWARXGYHEIRNTNTKREWNLXQDHMTYNXMKVDLMLGDXLSGXDYVPXIYNKRQXXXSMHXWXQEGQNXXQLXRYGTRS\n\n"));
    }

    [Test]
    public void OtherCharacters_AreDropped_AndLowerCaseCounts()
    {
        var clean = DisorderPredictor.DetectCompositionalBias("x", "SSSSSSSSSSSSSSSSSSSS" + "ssssssssssssssssss");
        var dirty = DisorderPredictor.DetectCompositionalBias("x", "SSSSSSSSSSSSSSSSSSSSBZ*-ssssssssssssssssss1234 \u017F");
        Assert.That(dirty.Length, Is.EqualTo(38));
        Assert.That(dirty.CleanSequence, Is.EqualTo(clean.CleanSequence));
        Assert.That(DisorderPredictor.FormatCompositionalBias([dirty], DisorderPredictor.CompositionalBiasFormat.Long, true), Is.EqualTo(
            "## long format\n## footer begins < and lists numbers of each bias type\n##\n"
            + "##SEQUENCE_NAME\tBIAS_TYPE\tLPS#\tSTART\tEND\tRESIDUE_COUNT\tBINOMIALP\tSIGNATURE\tSUMLOGP\tCORE_START\tCORE_END\tCORE_SEQUENCE\tNTERM_CONTEXT\tLPS_SEQUENCE\tCTERM_CONTEXT\n"
            + "x\tSINGLE\t1\t1\t38\t38\t3.995e-44\t{S}\t-43.398\t1\t15\tSSSSSSSSSSSSSSS\t|\t" + new string('S', 38) + "\t|\n"
            + "x\tWHOLE\t1\t1\t38\t38\t3.995e-44\t{S}\n"
            + "<x\tlength=38\t#SINGLE=1\t#WHOLE=1\t\n"));
    }

    [Test]
    public void HeaderAndFooter_SingleOnly_AsTheProgram()
    {
        var r = DisorderPredictor.DetectCompositionalBias("polyS", new string('S', 50), new DisorderPredictor.FlpsOptions(SingleResidueOnly: true));
        Assert.That(r.Whole, Is.Empty);
        Assert.That(r.Multiple, Is.Empty);
        Assert.That(DisorderPredictor.FormatCompositionalBias([r], DisorderPredictor.CompositionalBiasFormat.Long, true), Does.EndWith(
            "polyS\tSINGLE\t1\t1\t50\t50\t7.884e-58\t{S}\t-57.103\t1\t15\tSSSSSSSSSSSSSSS\t|\t" + new string('S', 50) + "\t|\n<polyS\tlength=50\t#SINGLE=1\t\n"));
    }

    [Test]
    public void LongInput_IsCurtailedAsTheProgramCurtailsIt_NewlinesCountTowardsTheLimit()
    {
        // A cycle of the 20 amino acids has exactly the equal-background composition: no bias, only the length is visible (and the run is fast).
        var equal = new DisorderPredictor.FlpsOptions(Background: DisorderPredictor.CompositionalBiasBackground.Equal);
        string cycle = string.Concat(Enumerable.Repeat("ACDEFGHIKLMNPQRSTVWY", 1250));
        Assert.That(DisorderPredictor.DetectCompositionalBias("big", cycle, equal).Length, Is.EqualTo(19999)); // one long line: chunks of 19,998 + 1
        // The same text wrapped at 60 columns: the line feeds use up the limit (the program printed WHOLE ... 19672 for the same layout).
        string wrapped = ">wrap\n" + string.Join('\n', Enumerable.Range(0, 400).Select(i => cycle.Substring(i * 60, 60))) + "\n";
        Assert.That(DisorderPredictor.DetectCompositionalBiasFasta(wrapped, equal).Single().Length, Is.EqualTo(19672));
    }

    [Test]
    public void OutOfRangeOptions_AreReplacedByTheDefaults_AsTheProgramDoes()
    {
        string s = new('S', 60);
        string baseline = DisorderPredictor.FormatCompositionalBias([DisorderPredictor.DetectCompositionalBias("a", s)]);
        foreach (var o in new[] { new DisorderPredictor.FlpsOptions(MinimumWindow: 3), new DisorderPredictor.FlpsOptions(MaximumWindow: 2000),
                     new DisorderPredictor.FlpsOptions(MinimumWindow: 600, MaximumWindow: 500), new DisorderPredictor.FlpsOptions(PValueThreshold: 0.5) })
            Assert.That(DisorderPredictor.FormatCompositionalBias([DisorderPredictor.DetectCompositionalBias("a", s, o)]), Is.EqualTo(baseline));
    }

    [Test]
    public void ParseComposition_ReadsResidueFrequencyLines()
    {
        var c = DisorderPredictor.ParseCompositionalBiasComposition("A\t0.0547\nC 0.0128\nbad line\nX\t0.0000\n");
        Assert.That(c, Has.Count.EqualTo(3));
        Assert.That(c['A'], Is.EqualTo(0.0547));
        Assert.That(c['X'], Is.EqualTo(0.0));
    }

    [Test]
    public void UserComposition_OverridesTheListedResiduesOnly()
    {
        // all-S window: only the S frequency matters; the closed form is n x log10(f)
        var o = new DisorderPredictor.FlpsOptions(Background: DisorderPredictor.CompositionalBiasBackground.User,
            UserComposition: new Dictionary<char, double> { ['S'] = 0.2 });
        var region = DisorderPredictor.DetectCompositionalBias("p", new string('S', 30), o).Single.Single();
        Assert.That(region.Log10PValue, Is.EqualTo(30 * Math.Log10(0.2)).Within(1e-12));
        var eq = DisorderPredictor.DetectCompositionalBias("p", new string('S', 30), new DisorderPredictor.FlpsOptions(Background: DisorderPredictor.CompositionalBiasBackground.Equal)).Single.Single();
        Assert.That(eq.Log10PValue, Is.EqualTo(30 * Math.Log10(0.05)).Within(1e-12));
    }

    [Test]
    public void Guards()
    {
        Assert.Throws<ArgumentNullException>(() => DisorderPredictor.DetectCompositionalBias(null!, "S"));
        Assert.Throws<ArgumentNullException>(() => DisorderPredictor.DetectCompositionalBias("a", null!));
        Assert.Throws<ArgumentNullException>(() => DisorderPredictor.DetectCompositionalBiasFasta(null!));
        Assert.Throws<ArgumentNullException>(() => DisorderPredictor.FormatCompositionalBias(null!));
        Assert.Throws<ArgumentNullException>(() => DisorderPredictor.ParseCompositionalBiasComposition(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => DisorderPredictor.DetectCompositionalBias("a", "S", new DisorderPredictor.FlpsOptions(PValueThreshold: 0)));
        Assert.Throws<ArgumentException>(() => DisorderPredictor.DetectCompositionalBias("a", "S", new DisorderPredictor.FlpsOptions(Background: DisorderPredictor.CompositionalBiasBackground.User)));
    }
}
