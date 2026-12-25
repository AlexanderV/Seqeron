using System.Reflection;
using System.Text.Json;
using System.Text.Json.Serialization;
using ModelContextProtocol.Server;
using NUnit.Framework;
using Seqeron.Genomics.Core;
using Seqeron.Mcp.Annotation.Tools;
using static Seqeron.Genomics.Annotation.MiRnaAnalyzer;
using Lib = Seqeron.Genomics.Annotation.MiRnaAnalyzer;

namespace Seqeron.Mcp.Annotation.Tests;

/// <summary>
/// Heavy tier (B13 round 5, WP7): for seeded random inputs every miRNA tool returns exactly the values of the direct
/// canonical <c>MiRnaAnalyzer</c> call (compared as JSON of the tool's result record), and every tool given random junk
/// arguments either returns or throws an <see cref="ArgumentException"/> (never another exception type).
/// </summary>
[TestFixture]
[Category("Fuzzing")]
public class MiRnaToolDelegationTests
{
    private static readonly JsonSerializerOptions Json = new()
    {
        NumberHandling = JsonNumberHandling.AllowNamedFloatingPointLiterals
    };

    private static void Same<T>(T actual, T expected, string context) =>
        Assert.That(JsonSerializer.Serialize(actual, Json), Is.EqualTo(JsonSerializer.Serialize(expected, Json)), context);

    private static string Seq(Random r, int min, int max, string alphabet = "ACGU")
    {
        int n = r.Next(min, max + 1);
        var c = new char[n];
        for (int i = 0; i < n; i++) c[i] = alphabet[r.Next(alphabet.Length)];
        return new string(c);
    }

    private const string Mixed = "ACGUacguTtN";

    private static string Mirna(Random r) => r.Next(3) == 0 ? MiRnaTestSequences.Let7a : Seq(r, 18, 24);

    /// <summary>mRNA with a few canonical seed-complement sites of the miRNA between random spacers.</summary>
    private static string Mrna(Random r, string miRna)
    {
        string site = Lib.GetReverseComplement(miRna.Substring(1, 7));
        var parts = new List<string> { Seq(r, 15, 40) };
        for (int i = r.Next(1, 4); i > 0; i--)
        {
            parts.Add((r.Next(3) == 0 ? site.Substring(1) : site) + (r.Next(2) == 0 ? "A" : ""));
            parts.Add(Seq(r, 5, 35));
        }
        return string.Concat(parts);
    }

    private static string Hairpin(Random r)
    {
        string arm = Seq(r, 24, 34);
        var other = Lib.GetReverseComplement(arm).ToCharArray();
        for (int m = r.Next(0, 3); m > 0; m--) other[r.Next(other.Length)] = "ACGU"[r.Next(4)];
        return Seq(r, 0, 8) + arm + Seq(r, 4, 10) + new string(other) + Seq(r, 0, 8);
    }

    private static MiRnaDto Dto(MiRna m) => new(m.Name, m.Sequence, m.SeedSequence, m.SeedStart, m.SeedEnd);
    private static MiRna Record(string name, string sequence) => CreateMiRna(name, sequence);

    private static TargetSiteDto Dto(TargetSite s) =>
        new(s.Start, s.End, s.TargetSequence, s.MiRnaName, s.Type.ToString(), s.SeedMatchLength, s.Score, s.FreeEnergy, s.Alignment);

    private static PreMiRnaHairpinDto Dto(PreMiRna p) =>
        new(p.Start, p.End, p.Sequence, p.MatureSequence, p.StarSequence, p.Structure, p.FreeEnergy);

    private static PreMiRnaMfeDto Dto(PreMiRnaMfe h) =>
        new(h.Start, h.End, h.Sequence, h.DotBracket, h.StemBasePairs, h.TerminalLoopStart, h.TerminalLoopSize, h.FreeEnergy, h.Amfe, h.Mfei);

    private static TargetScanAlignedSiteDto Dto(TargetScanAlignedSite s) =>
        new(s.Species, s.MsaStart, s.MsaEnd, s.UtrStart, s.UtrEnd, s.SiteType.ToString(), s.OrfOverlap);

    private static TargetScanSiteGroupDto Dto(TargetScanSiteGroup g) =>
        new(g.GroupNumber, g.GroupType, g.SiteTypes.Select(t => t.ToString()).ToList(), g.Species.ToList(),
            g.Sites.Select(Dto).ToList(),
            Enum.GetValues<TargetSiteType>()
                .Select(t => new TargetScanSiteTypeSpeciesDto(t.ToString(), g.GetSpeciesWithSiteType(t).ToList()))
                .Where(x => x.Species.Count > 0).ToList());

    // ── 1. Seeds, pairing, records ─────────────────────────────────────────────────────────
    [Test]
    public void SeedPairingAndRecordTools_DelegateToLibrary()
    {
        var r = new Random(2101);
        for (int k = 0; k < 300; k++)
        {
            string s = Seq(r, 8, 30, Mixed), t = Seq(r, 8, 30, Mixed);
            Same(AnnotationTools.MiRnaSeedSequence(s), new MiRnaSeedResult(GetSeedSequence(s)), s);
            Same(AnnotationTools.CreateMiRna("m" + k, s), new CreateMiRnaResult(Dto(Record("m" + k, s))), s);
            MiRna a = Record("a", s), b = Record("b", r.Next(3) == 0 ? s : t);
            var cmp = CompareSeedRegions(a, b);
            Same(AnnotationTools.CompareSeedRegions(Dto(a), Dto(b)), new CompareSeedRegionsResult(cmp.Matches, cmp.Mismatches, cmp.IsSameFamily), s + " " + t);
            Same(AnnotationTools.RnaReverseComplement(s), new RnaReverseComplementResult(GetReverseComplement(s)), s);
            char x = Mixed[r.Next(Mixed.Length)], y = Mixed[r.Next(Mixed.Length)];
            Same(AnnotationTools.CanPair($"{x}", $"{y}"), new CanPairResult(Lib.CanPair(x, y)), $"{x}{y}");
            Same(AnnotationTools.IsWobblePair($"{x}", $"{y}"), new IsWobblePairResult(Lib.IsWobblePair(x, y)), $"{x}{y}");
            var d = Lib.AlignMiRnaToTarget(s, t);
            Same(AnnotationTools.AlignMiRnaToTarget(s, t),
                new AlignMiRnaToTargetResult(d.MiRnaSequence, d.TargetSequence, d.AlignmentString, d.Matches, d.Mismatches, d.GUWobbles, d.Gaps, d.FreeEnergy),
                s + " " + t);
            string seed = s.Substring(1, 7);
            Same(AnnotationTools.GenerateSeedVariants(seed), new GenerateSeedVariantsResult(Lib.GenerateSeedVariants(seed).ToList()), seed);
        }
    }

    [Test]
    public void SeedFamilyAndSimilarityTools_DelegateToLibrary()
    {
        var r = new Random(2102);
        for (int k = 0; k < 120; k++)
        {
            var seeds = Enumerable.Range(0, 3).Select(_ => Seq(r, 7, 7)).ToArray();
            var db = Enumerable.Range(0, r.Next(0, 10))
                .Select(i => Record("m" + i, "U" + seeds[r.Next(seeds.Length)] + Seq(r, 10, 15))).ToList();
            var query = Record("q", "U" + seeds[0] + Seq(r, 10, 15));
            int mm = r.Next(0, 5);
            Same(AnnotationTools.GroupBySeedFamily(db.Select(Dto).ToList()),
                new GroupBySeedFamilyResult(Lib.GroupBySeedFamily(db)
                    .Select(g => new SeedFamilyDto(g.SeedFamily, g.Members.Select(Dto).ToList())).ToList()), $"case {k}");
            Same(AnnotationTools.FindSimilarMiRnas(Dto(query), db.Select(Dto).ToList(), mm),
                new FindSimilarMiRnasResult(FindSimilarMiRnas(query, db, mm).Select(Dto).ToList()), $"case {k}");
        }
    }

    // ── 2. Target sites, context, accessibility, duplex ────────────────────────────────────
    [Test, CancelAfter(180_000)]
    public void TargetSiteTools_DelegateToLibrary()
    {
        var r = new Random(2103);
        int sites = 0, grimson = 0;
        for (int k = 0; k < 40; k++)
        {
            string m = Mirna(r), mrna = Mrna(r, m);
            var rec = Record("miR", m);
            double minScore = r.Next(2) == 0 ? 0 : r.NextDouble() / 2;
            var found = FindTargetSites(mrna, rec, minScore).ToList();
            sites += found.Count;
            Same(AnnotationTools.FindMiRnaTargetSites(mrna, Dto(rec), minScore), new FindMiRnaTargetSitesResult(found.Select(Dto).ToList()), mrna);
            Same(AnnotationTools.FindCenteredSites(mrna, Dto(rec)),
                new FindCenteredSitesResult(Lib.FindCenteredSites(mrna, rec).Select(Dto).ToList()), mrna);
            Same(AnnotationTools.FindThreePrimeCompensatorySites(mrna, Dto(rec)),
                new FindThreePrimeCompensatorySitesResult(Lib.FindThreePrimeCompensatorySites(mrna, rec).Select(Dto).ToList(), null), mrna);

            int start = r.Next(mrna.Length - 8), end = start + r.Next(5, 8), window = r.Next(0, 40);
            var ctx = Lib.AnalyzeTargetContext(mrna, start, end, window);
            Same(AnnotationTools.AnalyzeTargetContext(mrna, start, end, window),
                new AnalyzeTargetContextResult(ctx.AuContent, ctx.NearStart, ctx.NearEnd, ctx.ContextScore), mrna);
            Same(AnnotationTools.SiteAccessibility(mrna, start, end),
                new SiteAccessibilityResult(CalculateSiteAccessibility(mrna, start, end)), mrna);

            foreach (var s in found.Take(2))
            {
                var g = Lib.ScoreTargetSiteGrimson(mrna, m, s.Start, s.End, s.Type);
                if (g is not null) grimson++;
                Same(AnnotationTools.ScoreTargetSiteGrimson(mrna, m, s.Start, s.End, s.Type.ToString()),
                    g is { } v
                        ? new ScoreTargetSiteGrimsonResult(true, new GrimsonContextScoreDto(v.Type.ToString(), v.SiteTypeContribution,
                            v.ThreePrimePairingContribution, v.LocalAuContribution, v.PositionContribution, v.ThreePrimePairingScore,
                            v.LocalAuFraction, v.ContextScore))
                        : new ScoreTargetSiteGrimsonResult(false, null), mrna);
            }

            string target = Seq(r, 8, 40, Mixed);
            int loop = r.Next(0, 31);
            var fold = Lib.FoldMiRnaDuplex(m, target, loop);
            Same(AnnotationTools.FoldMiRnaDuplex(m, target, loop),
                fold is { } f
                    ? new FoldMiRnaDuplexResult(true, new MiRnaDuplexStructureDto(f.MiRnaSequence, f.TargetSequence, f.MiRnaStart, f.MiRnaEnd,
                        f.TargetStart, f.TargetEnd, f.Structure, f.BasePairs.Select(p => new DuplexBasePairDto(p.MiRnaIndex, p.TargetIndex)).ToList(), f.FreeEnergy))
                    : new FoldMiRnaDuplexResult(false, null), target);
        }
        Assert.That(sites, Is.GreaterThan(30));
        Assert.That(grimson, Is.GreaterThan(10));
    }

    [Test, CancelAfter(180_000)]
    public void ContextPlusPlusAndTaTools_DelegateToLibrary()
    {
        using var mode = LimitationPolicy.UsePermissive(); // the partial context++ score is gated in Strict mode
        var r = new Random(2104);
        int scored = 0;
        for (int k = 0; k < 40; k++)
        {
            string m = Mirna(r), mrna = Mrna(r, m);
            var rec = Record("miRNA", m);
            var utrs = Enumerable.Range(0, r.Next(0, 6)).Select(_ => Mrna(r, m)).ToList();
            Same(AnnotationTools.ComputeTa3Utr(m, utrs),
                new ComputeTa3UtrResult(CountSeedSites3Utr(rec, utrs), ComputeTa3Utr(rec, utrs), utrs.Count), m);

            foreach (var s in FindTargetSites(mrna, rec, 0).Where(s => s.Type is TargetSiteType.Seed8mer or TargetSiteType.Seed7merM8
                         or TargetSiteType.Seed7merA1 or TargetSiteType.Seed6mer).Take(1))
            {
                double? sps = r.Next(2) == 0 ? r.NextDouble() * -10 : null;
                double? ta = r.Next(2) == 0 ? r.NextDouble() * 4 : null;
                string? orf = r.Next(2) == 0 ? Seq(r, 30, 200) : null;
                double? orfLength = orf is null && r.Next(2) == 0 ? r.Next(100, 3000) : null;
                int? orf8 = orf is null && r.Next(2) == 0 ? r.Next(0, 4) : null;
                double? pl = r.Next(2) == 0 ? r.NextDouble() : null;
                ContextConservationInputDto? cons = null;
                PctConservation? pct = null;
                if (r.Next(2) == 0)
                {
                    int bin = r.Next(1, 11);
                    var species = new List<string> { "9606", "10090", "9615" }.Take(r.Next(1, 4)).ToList();
                    cons = new ContextConservationInputDto(null, bin, species, null);
                    pct = new PctConservation(GetTargetScanBinTree(bin), species, null);
                }
                var site = new TargetSite(s.Start, s.End, mrna.Substring(s.Start, s.End - s.Start + 1), rec.Name, s.Type,
                    s.End - s.Start + 1, 0, 0, "");
                var c = ScoreTargetSiteContextPlusPlus(mrna, rec, site, new ContextPlusPlusInputs(
                    Sps: sps, Ta: ta, OrfLength: orfLength, Orf8mCount: orf8, Conservation: pct,
                    PlfoldUnpairedProbability: pl, OrfSequence: orf));
                Same(AnnotationTools.ScoreTargetSiteContextPlusPlus(mrna, m, s.Start, s.End, s.Type.ToString(), null,
                        sps, ta, orfLength, orf8, orf, pl, cons),
                    new ScoreTargetSiteContextPlusPlusResult(new ContextPlusPlusScoreDto(c.SiteType.ToString(), c.Intercept,
                        c.LocalAuContribution, c.SRna1Contribution, c.SRna8Contribution, c.Site8Contribution, c.SaContribution,
                        c.ThreePrimePairingContribution, c.MinDistContribution, c.Len3UtrContribution, c.Off6mContribution,
                        c.SpsContribution, c.TaContribution, c.LenOrfContribution, c.Orf8mContribution, c.PctContribution,
                        c.BranchLengthScore, c.Pct, c.PctIsNa, c.ContextScorePartial, c.ContextScore, c.OmittedFeatures.ToList())), mrna);
                scored++;
            }
        }
        Assert.That(scored, Is.GreaterThan(20));
    }

    // ── 3. TargetScan conservation pipeline and tables ─────────────────────────────────────
    [Test, CancelAfter(180_000)]
    public void TargetScanConservationTools_DelegateToLibrary()
    {
        var r = new Random(2105);
        string[] species = { "9606", "9598", "10090", "10116", "9615", "9913" };
        var thresholds = new[]
        {
            ("TargetScanHuman7", BranchLengthConservationThresholds.TargetScanHuman7),
            ("TargetScanMouse7", BranchLengthConservationThresholds.TargetScanMouse7)
        };
        int grouped = 0;
        for (int k = 0; k < 30; k++)
        {
            string m = Mirna(r);
            string reference = Mrna(r, m);
            var utrs = species.Take(r.Next(1, species.Length + 1)).ToDictionary(x => x, x => x == "9606"
                ? reference
                : new string(reference.Select(ch => r.Next(25) == 0 ? "ACGU-"[r.Next(5)] : ch).ToArray()));
            List<string>? withMirna = r.Next(2) == 0 ? null : utrs.Keys.Take(r.Next(1, utrs.Count + 1)).ToList();

            var groups = Lib.FindTargetScanSiteGroups(m, utrs, withMirna);
            grouped += groups.Count;
            Same(AnnotationTools.FindTargetScanSiteGroups(m, utrs, withMirna),
                new FindTargetScanSiteGroupsResult(groups.Select(Dto).ToList()), reference);

            var (name, th) = thresholds[r.Next(2)];
            int? utrBin = r.Next(2) == 0 ? r.Next(1, 11) : null;
            var sc = Lib.ScoreTargetScanConservation(m, utrs, withMirna, "9606", utrBin, th);
            Same(AnnotationTools.ScoreTargetScanConservation(m, utrs, withMirna, "9606", utrBin, name),
                new ScoreTargetScanConservationResult(sc.UtrBin.Bin,
                    double.IsNaN(sc.UtrBin.MedianBranchLength) ? null : sc.UtrBin.MedianBranchLength,
                    sc.Groups.Select(Dto).ToList(),
                    sc.Sites.Select(s => new TargetScanSiteConservationDto(Dto(s.Site), s.GroupNumber, s.SpeciesWithSite.ToList(),
                        s.BranchLength, s.Pct, s.Conserved)).ToList()), reference);

            var bin = AssignTargetScanUtrBin(utrs, "9606", null);
            Same(AnnotationTools.AssignTargetScanUtrBin(utrs),
                new AssignTargetScanUtrBinResult(bin.Bin, double.IsNaN(bin.MedianBranchLength) ? null : bin.MedianBranchLength,
                    TargetScanUtrBinThresholds.ToList()), reference);

            var with = species.Where(_ => r.Next(2) == 0).ToList();
            int treeBin = r.Next(1, 11);
            Same(AnnotationTools.ComputeBranchLengthScore(with, null, treeBin),
                new ComputeBranchLengthScoreResult(Lib.ComputeBranchLengthScore(GetTargetScanBinTree(treeBin), with), $"targetScanBin {treeBin}"),
                string.Join(",", with));
            string newick = $"((9606:{r.Next(1, 9)},9598:2):1,(10090:{r.Next(1, 9)},10116:1e-1):0.5);";
            Same(AnnotationTools.ComputeBranchLengthScore(with, newick),
                new ComputeBranchLengthScoreResult(Lib.ComputeBranchLengthScore(
                    Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.ParseNewick(newick), with), "newick"), newick);
        }
        Assert.That(grouped, Is.GreaterThan(10));
    }

    [Test]
    public void PctThresholdAndParameterTools_DelegateToLibrary()
    {
        var r = new Random(2106);
        TargetSiteType[] pctTypes = { TargetSiteType.Seed8mer, TargetSiteType.Seed7merM8, TargetSiteType.Seed7merA1 };
        string[] known = { "GAGGUAG", "AGCUUAU", "GGAAUGU", "AAAGUGC" };
        int rows = 0;
        for (int k = 0; k < 400; k++)
        {
            string seed = r.Next(2) == 0 ? known[r.Next(known.Length)] : Seq(r, 7, 7, "ACGUTacgu");
            var type = pctTypes[r.Next(pctTypes.Length)];
            double bls = r.NextDouble() * 8;

            bool hasRow = TryGetTargetScanPctParameters(seed, type, out var row);
            if (hasRow) rows++;
            var rowDto = hasRow ? new PctSigmoidParametersDto(row.B0, row.B1, row.B2, row.B3) : null;
            Same(AnnotationTools.PctFromBranchLength(bls, type.ToString(), seed),
                new PctFromBranchLengthResult(hasRow ? Lib.PctFromBranchLength(bls, row, type) : null, !hasRow, rowDto), seed);

            var p = new PctSigmoidParameters(r.NextDouble() - 0.5, r.NextDouble(), r.NextDouble() * 3, r.NextDouble() * 4);
            Same(AnnotationTools.PctFromBranchLength(bls, null, null, p.B0, p.B1, p.B2, p.B3),
                new PctFromBranchLengthResult(Lib.PctFromBranchLength(bls, p), false, new PctSigmoidParametersDto(p.B0, p.B1, p.B2, p.B3)), "explicit");

            var anyType = (TargetSiteType)r.Next(Enum.GetValues<TargetSiteType>().Length);
            var th = BranchLengthConservationThresholds.TargetScanMouse7;
            double? limit = anyType switch
            {
                TargetSiteType.Seed8mer => th.Seed8mer,
                TargetSiteType.Seed7merM8 => th.Seed7merM8,
                TargetSiteType.Seed7merA1 => th.Seed7merA1,
                _ => null
            };
            Same(AnnotationTools.IsConservedByBranchLength(bls, anyType.ToString(), "TargetScanMouse7"),
                new IsConservedByBranchLengthResult(IsConservedByBranchLength(bls, anyType, th), limit), anyType.ToString());

            bool hasTa = TryGetTargetScanTaSps(seed, TargetSiteType.Seed8mer, out double ta, out _);
            double? sps = hasTa && TryGetTargetScanTaSps(seed, type, out _, out double v) ? v : null;
            Same(AnnotationTools.GetTargetScanParameters(seed, type.ToString()),
                new GetTargetScanParametersResult(seed, IsTargetScanPctSeedFamily(seed), rowDto, hasTa, hasTa ? ta : null, sps), seed);

            string orf = Seq(r, 0, 60, "ACGUacgTt-.") + (r.Next(2) == 0 ? GetReverseComplement(seed) + "A" : "");
            Same(AnnotationTools.CountTargetScanOrf8merSites(orf, seed),
                new CountTargetScanOrf8merSitesResult(CountTargetScanOrf8merSites(orf, seed)), orf);
        }
        Assert.That(rows, Is.GreaterThan(100));
    }

    // ── 4. Pre-miRNA detection ─────────────────────────────────────────────────────────────
    [Test, CancelAfter(300_000)]
    public void HairpinDetectionTools_DelegateToLibrary()
    {
        var r = new Random(2107);
        int found = 0;
        for (int k = 0; k < 8; k++)
        {
            string s = Hairpin(r);
            bool screen = r.Next(2) == 0;
            double mfei = r.Next(2) == 0 ? 0.85 : r.NextDouble();
            var list = Lib.FindPreMiRnaHairpins(s, 55, 70, 22, screen, mfei).ToList();
            found += list.Count;
            Same(AnnotationTools.FindPreMiRnaHairpins(s, 55, 70, 22, screen, mfei),
                new FindPreMiRnaHairpinsResult(list.Select(Dto).ToList()), s);
            Same(AnnotationTools.FindPreMiRnaHairpinsByMfe(s, 55, 70, mfei),
                new FindPreMiRnaHairpinsByMfeResult(Lib.FindPreMiRnaHairpinsByMfe(s, 55, 70, mfei, 3).Select(Dto).ToList()), s);
            var one = Lib.AssessHairpinByMfe(s, mfei, 3);
            Same(AnnotationTools.AssessHairpinByMfe(s, mfei),
                one is { } h ? new AssessHairpinByMfeResult(true, Dto(h)) : new AssessHairpinByMfeResult(false, null), s);

            var c = Lib.ClassifyPreMiRna(s, 0.5, 3)!.Value;
            var f = c.Features;
            Same(AnnotationTools.ClassifyPreMiRna(s),
                new ClassifyPreMiRnaResult(true, new PreMiRnaFeaturesDto(f.FreeEnergy, f.Amfe, f.Mfei, f.GcContent, f.PairedFraction,
                    f.StemBasePairs, f.LoopSize, f.Length, f.BasePairingPropensity), c.NaturalProbability, c.IsNatural), s);
            Same(AnnotationTools.ScorePreMiRnaFeatures(f.FreeEnergy, f.Amfe, f.Mfei, f.GcContent, f.PairedFraction),
                new ScorePreMiRnaFeaturesResult(Lib.ScorePreMiRnaFeatures(f)), s);
            double gc = 1 + r.NextDouble() * 99, dg = -r.NextDouble() * 60;
            Same(AnnotationTools.CalculateMfeIndex(dg, s.Length, gc), new CalculateMfeIndexResult(Lib.CalculateMfeIndex(dg, s.Length, gc)), s);
        }
        Assert.That(found, Is.GreaterThan(0));
    }

    [Test, CancelAfter(300_000)]
    public void ShuffleRandfoldAndClassifierTools_DelegateToLibrary()
    {
        var r = new Random(2108);
        int features = 0;
        for (int k = 0; k < 6; k++)
        {
            string s = Hairpin(r);
            int seed = r.Next(), count = r.Next(1, 6);
            var rng = new Random(seed);
            Same(AnnotationTools.DinucleotideShuffle(s, seed, count),
                new DinucleotideShuffleResult(Enumerable.Range(0, count).Select(_ => Lib.DinucleotideShuffle(s, rng)).ToList(), seed, count), s);

            var rf = Lib.CalculateRandfoldPValue(s, 9, new Random(seed), 3)!.Value;
            Same(AnnotationTools.CalculateRandfoldPValue(s, 9, seed),
                new CalculateRandfoldPValueResult(true, rf.FreeEnergy, rf.PValue, rf.Iterations, rf.LowerOrEqualCount, seed), s);

            var svm = Lib.ClassifyPreMiRnaTripletSvm(s, null, 18, 3)
                .Select(x => new TripletSvmCandidateDto(x.Start, x.End, x.Sequence, x.DotBracket, x.Features, x.DecisionValue, x.IsPreMiRna)).ToList();
            Same(AnnotationTools.ClassifyPreMiRnaTripletSvm(s, null, 18),
                new ClassifyPreMiRnaTripletSvmResult(svm.Count > 0, svm), s);

            var m = Lib.ClassifyPreMiRnaMiPred(s, new Random(seed), 4, 3)!.Value;
            Same(AnnotationTools.ClassifyPreMiRnaMiPred(s, seed, 4),
                new ClassifyPreMiRnaMiPredResult(true, m.Sequence, m.DotBracket, m.FreeEnergy, m.Check.IsHairpinLike, m.Check.BasePairs,
                    m.Check.HasMultiloop, m.Sequence.Length, m.PValue, m.Features, m.RealVotes, m.TreeCount, m.RealProbability,
                    m.IsPreMiRna, seed, 4), s);

            var h = svm.FirstOrDefault();
            if (h is not null)
            {
                var tf = Lib.ComputeTripletFeatures(h.Sequence, h.DotBracket);
                Same(AnnotationTools.ComputeTripletFeatures(h.Sequence, h.DotBracket),
                    new ComputeTripletFeaturesResult(tf is not null, tf), h.Sequence);
                if (tf is not null)
                {
                    features++;
                    double dv = Lib.TripletSvmDecisionValue(tf);
                    Same(AnnotationTools.TripletSvmDecisionValue(tf.ToArray()), new TripletSvmDecisionValueResult(dv, dv > 0), h.Sequence);
                }
            }

            double mfe = -r.NextDouble() * 50, p = r.NextDouble();
            Same(AnnotationTools.ComputeMiPredFeatures(m.Sequence, m.DotBracket, mfe, p),
                new ComputeMiPredFeaturesResult(Lib.ComputeMiPredFeatures(m.Sequence, m.DotBracket, mfe, p)), s);
        }
        Assert.That(features, Is.GreaterThan(0));
    }

    // ── 5. Drosha / Dicer cleavage ─────────────────────────────────────────────────────────
    [Test, CancelAfter(180_000)]
    public void CleavageTool_DelegatesToLibrary()
    {
        var r = new Random(2109);
        int predicted = 0;
        for (int k = 0; k < 60; k++)
        {
            string s = Hairpin(r);
            int junction = r.Next(2) == 0 ? r.Next(10) : r.Next(s.Length);
            var dicer = (DicerCountingRule)r.Next(2);
            var drosha = (DroshaCountingRule)r.Next(2);
            var c = Lib.PredictDroshaDicerCleavage(s, junction, null, dicer, drosha);
            if (c is not null) predicted++;
            Same(AnnotationTools.PredictDroshaDicerCleavage(s, junction, null, dicer.ToString(), drosha.ToString()),
                c is { } v
                    ? new PredictDroshaDicerCleavageResult(true, new DroshaDicerCleavageDto(v.BasalJunction, v.ApicalJunction,
                        v.DroshaCut5Prime, v.DroshaCut3Prime, v.MatureStart, v.MatureEnd, v.StarStart, v.StarEnd, v.MatureSequence,
                        v.StarSequence, v.Sequence, v.Structure, v.ThreePrimeOverhang, v.HasCnncMotif, v.HasBasalUgMotif,
                        v.DicerRule.ToString(), v.DroshaRule.ToString(), v.HasApicalUguGugMotif, v.ApicalUguGugStarts))
                    : new PredictDroshaDicerCleavageResult(false, null), $"{s} @{junction}");
        }
        Assert.That(predicted, Is.GreaterThan(3));
    }

    // ── 6. Argument guards of every miRNA tool ─────────────────────────────────────────────
    private static IEnumerable<MethodInfo> MiRnaTools() =>
        typeof(AnnotationTools).GetMethods(BindingFlags.Public | BindingFlags.Static)
            .Where(m => m.GetCustomAttribute<McpServerToolAttribute>() is { } a
                        && (a.Title!.StartsWith("miRNA —", StringComparison.Ordinal) || a.Name == "dinucleotide_shuffle"))
            .OrderBy(m => m.Name, StringComparer.Ordinal);

    private static int[] Ints => new[] { int.MinValue, -5, -1, 0, 1, 2, 3, 5, 7, 8, 12, 22, 40, 60, int.MaxValue };
    private static double[] Doubles => new[]
        { double.NaN, double.PositiveInfinity, double.NegativeInfinity, double.MinValue, double.MaxValue, -1, -0.0, 0, 0.5, 1, 2, 30 };

    private static string? JunkString(Random r) => r.Next(14) switch
    {
        0 => null,
        1 => "",
        2 => " ",
        3 => Seq(r, 1, 6),
        4 => Seq(r, 7, 7),
        5 => Seq(r, 8, 30, Mixed),
        6 => Seq(r, 1, 40, "ACGUXZ -.*()[]01é\0"),
        7 => Seq(r, 1, 40, "(.)"),
        8 => new[] { "Seed8mer", "Seed7merM8", "Seed7merA1", "Seed6mer", "Offset6mer", "Centered", "8", "-1", "seed8MER" }[r.Next(9)],
        9 => new[] { "TargetScanHuman7", "TargetScanMouse7", "FivePrimeCounting", "ThreePrimeCounting", "BasalJunction", "ApicalJunction" }[r.Next(6)],
        10 => new[] { "9606", "10090", "(9606:1,10090:2);", "(9606:,10090);", "(((", ";" }[r.Next(6)],
        11 => Seq(r, 30, 60),
        _ => Seq(r, 8, 40)
    };

    private static object? Junk(Random r, Type t)
    {
        Type type = Nullable.GetUnderlyingType(t) ?? t;
        if (Nullable.GetUnderlyingType(t) is not null && r.Next(3) == 0) return null;
        if (type == typeof(string)) return JunkString(r);
        if (type == typeof(int)) return Ints[r.Next(Ints.Length)];
        if (type == typeof(double)) return Doubles[r.Next(Doubles.Length)];
        if (type == typeof(bool)) return r.Next(2) == 0;
        if (r.Next(10) == 0) return null;
        if (type == typeof(MiRnaDto))
            return new MiRnaDto(JunkString(r)!, JunkString(r)!, JunkString(r)!, Ints[r.Next(Ints.Length)], Ints[r.Next(Ints.Length)]);
        if (type == typeof(double[]))
            return Enumerable.Range(0, r.Next(2) == 0 ? 32 : r.Next(0, 40))
                .Select(_ => r.Next(20) == 0 ? Doubles[r.Next(Doubles.Length)] : r.NextDouble()).ToArray();
        if (type == typeof(Dictionary<string, string>))
        {
            var d = new Dictionary<string, string>();
            for (int i = r.Next(0, 4); i > 0; i--)
                d[r.Next(3) == 0 ? JunkString(r) ?? "x" : new[] { "9606", "10090", "9615" }[r.Next(3)]] = JunkString(r)!;
            return d;
        }
        if (type == typeof(ContextConservationInputDto))
            return new ContextConservationInputDto(r.Next(2) == 0 ? null : JunkString(r), r.Next(2) == 0 ? null : Ints[r.Next(Ints.Length)],
                (IReadOnlyList<string>)Junk(r, typeof(IReadOnlyList<string>))!,
                r.Next(2) == 0 ? null : new PctSigmoidParametersDto(Doubles[r.Next(Doubles.Length)], Doubles[r.Next(Doubles.Length)],
                    Doubles[r.Next(Doubles.Length)], Doubles[r.Next(Doubles.Length)]));
        if (type == typeof(IReadOnlyList<string>))
            return Enumerable.Range(0, r.Next(0, 4)).Select(_ => JunkString(r)!).ToList();
        if (type == typeof(IReadOnlyList<MiRnaDto>))
            return Enumerable.Range(0, r.Next(0, 4)).Select(_ => (MiRnaDto)Junk(r, typeof(MiRnaDto))!).ToList();
        throw new NotSupportedException($"No junk generator for {type}: extend the fuzz test.");
    }

    [Test, CancelAfter(600_000)]
    public void EveryMiRnaTool_JunkArguments_ReturnsOrThrowsArgumentException()
    {
        var tools = MiRnaTools().ToList();
        Assert.That(tools, Has.Count.EqualTo(43), "all miRNA tools are fuzzed");
        var failures = new List<string>();
        foreach (var tool in tools)
        {
            var r = new Random(2200 + tool.Name.Length * 31 + tool.Name[0]);
            var parameters = tool.GetParameters();
            for (int k = 0; k < 600; k++)
            {
                var args = parameters.Select(p => p.HasDefaultValue && r.Next(2) == 0 ? p.DefaultValue : Junk(r, p.ParameterType)).ToArray();
                try
                {
                    tool.Invoke(null, args);
                }
                catch (TargetInvocationException ex) when (ex.InnerException is ArgumentException)
                {
                }
                catch (TargetInvocationException ex)
                {
                    failures.Add($"{tool.Name}({JsonSerializer.Serialize(args, Json)}): {ex.InnerException!.GetType().Name} {ex.InnerException.Message}");
                    break;
                }
            }
        }
        Assert.That(failures, Is.Empty, string.Join("\n", failures));
    }
}
