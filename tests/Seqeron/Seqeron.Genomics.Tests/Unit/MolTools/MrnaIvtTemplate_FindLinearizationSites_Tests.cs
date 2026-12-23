// MRNA-IVT-001 - IVT template linearisation-site selection and report (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-IVT-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-IVT-001.md
// Oracle:   tools/review/oracles/B32/mrna_ivt_template_oracle.py (Biopython 1.89 Bio.Restriction, linear and circular)
// Source: NEB RNA Synthesis Brochure. https://www.neb.com/en/-/media/nebus/files/brochures/rna_synthesis_brochure.pdf
//         Mu X, Greenwald E, Ahmad S, Hur S (2018) NAR 46:5239. https://doi.org/10.1093/nar/gky177
//         Grier AE et al. (2016) Mol Ther Nucleic Acids 5:e306. https://doi.org/10.1038/mtna.2016.21
//         Milligan JF et al. (1987) NAR 15:8783. https://doi.org/10.1093/nar/15.21.8783
//
// Run-off geometry (Evidence "Derivation"): RunOffEnd = (top-strand cut count) - ovhg (Biopython convention);
// ExtraBases = RunOffEnd - polyAEnd. Candidate ordering is ASSUMPTION A5 (labelled test below).

using System.Text.Json;
using Rows = Seqeron.Genomics.Tests.Unit.MolTools.MrnaIvtTemplate_OracleRows;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

[TestFixture]
public class MrnaIvtTemplate_FindLinearizationSites_Tests
{
    private static LinearizationAssessment Assess(string templatePrefix, string enzyme, bool circular = true)
    {
        JsonElement t = Rows.Template(templatePrefix);
        return MrnaIvtTemplate.AssessLinearization(Rows.Seq(t), Rows.PolyAEnd(t), enzyme, circular);
    }

    #region AssessLinearization(string, int, string, bool)

    // M10 / INV-3 - the site count equals Biopython Enzyme.search for every enzyme and template (circular and linear).
    [Test]
    public void AssessLinearization_SiteCounts_EqualBiopythonSearch_CircularAndLinear()
    {
        foreach (JsonElement t in Rows.Templates)
        {
            string name = t.GetProperty("name").GetString()!;
            foreach (JsonProperty e in t.GetProperty("sites").EnumerateObject())
            {
                int circ = e.Value.GetProperty("circular").GetArrayLength();
                int lin = e.Value.GetProperty("linear").GetArrayLength();

                var c = MrnaIvtTemplate.AssessLinearization(Rows.Seq(t), Rows.PolyAEnd(t), e.Name, circular: true);
                var l = MrnaIvtTemplate.AssessLinearization(Rows.Seq(t), Rows.PolyAEnd(t), e.Name, circular: false);

                Assert.That(c.SiteCount, Is.EqualTo(circ), $"{name} {e.Name} circular (Biopython search linear=False)");
                Assert.That(l.SiteCount, Is.EqualTo(lin), $"{name} {e.Name} linear (Biopython search linear=True)");
            }
        }
    }

    // M10 / INV-4 - for every unique cutter the run-off end, extra bases and eligibility equal the oracle derivation.
    [Test]
    public void AssessLinearization_UniqueCutters_RunOffGeometryEqualsOracle()
    {
        foreach (JsonElement t in Rows.Templates)
        {
            string name = t.GetProperty("name").GetString()!;
            foreach (var (enzyme, runOff, extra, extraFromPlusOne) in Rows.UniqueCutters(t))
            {
                var a = MrnaIvtTemplate.AssessLinearization(Rows.Seq(t), Rows.PolyAEnd(t), enzyme);

                Assert.That(a.SiteCount, Is.EqualTo(1), $"{name} {enzyme}");
                Assert.That(a.RunOffEnd, Is.EqualTo(runOff), $"{name} {enzyme}: run-off end = top cut - ovhg");
                Assert.That(a.ExtraBases, Is.EqualTo(extraFromPlusOne), $"{name} {enzyme}: extra = run-off end - poly(A) end, both measured from +1 around the circle (U8 F-IVT-1)");
                Assert.That(extraFromPlusOne, Is.EqualTo(extra).Or.EqualTo(extra + Rows.Seq(t).Length),
                    $"{name} {enzyme}: the supplied numbering differs only by one turn of the circle (site upstream of +1)");
                Assert.That(a.Status == LinearizationStatus.Eligible, Is.EqualTo(extraFromPlusOne >= 0),
                    $"{name} {enzyme}: Eligible iff unique site, outside the transcript, extra >= 0 (INV-4)");
            }
        }
    }

    // M11 - a second BspQI site inside the insert (T2) makes BspQI and SapI non-unique: not eligible (NEB, Grier 2016).
    [TestCase("BspQI")]
    [TestCase("SapI")]
    public void AssessLinearization_SiteInsideInsert_MultipleSites(string enzyme)
    {
        LinearizationAssessment a = Assess("T2", enzyme);

        Assert.That(a.Status, Is.EqualTo(LinearizationStatus.MultipleSites));
        Assert.That(a.SiteCount, Is.EqualTo(2), "oracle T2: BspQI/SapI at Biopython 192 and 381");
    }

    // M11 - T7: EcoRI is unique but inside the transcript (extra -164): not eligible; BspQI after the poly(A) is.
    [Test]
    public void AssessLinearization_UniqueEcoRiInsideTranscript_NotEligible()
    {
        LinearizationAssessment eco = Assess("T7", "EcoRI");
        LinearizationAssessment bsp = Assess("T7", "BspQI");

        Assert.That(eco.Status, Is.AnyOf(LinearizationStatus.SiteInsideTranscript, LinearizationStatus.TruncatesPolyA),
            "a site inside the insert truncates the transcript (NEB; Grier 2016)");
        Assert.That(eco.ExtraBases, Is.EqualTo(-164), "oracle T7: run-off end 218, poly(A) end 382");
        Assert.That(bsp.Status, Is.EqualTo(LinearizationStatus.Eligible));
    }

    // M11 - no site at all.
    [Test]
    public void AssessLinearization_EnzymeWithoutSite_NoSite()
    {
        LinearizationAssessment a = Assess("T1", "EcoRI");

        Assert.That(a.Status, Is.EqualTo(LinearizationStatus.NoSite));
        Assert.That(a.SiteCount, Is.EqualTo(0));
        Assert.That(a.RunOffEnd, Is.Null);
        Assert.That(a.ExtraBases, Is.Null);
    }

    // M12 - scarless Type IIS: reverse-oriented BspQI/SapI site one spacer base after the poly(A) gives extra 0 (T1, T7, T8).
    [Test]
    public void AssessLinearization_ReverseTypeIIS_IsScarless([Values("T1", "T7", "T8")] string template, [Values("BspQI", "SapI")] string enzyme)
    {
        JsonElement t = Rows.Template(template);

        LinearizationAssessment a = Assess(template, enzyme);

        Assert.That(a.Status, Is.EqualTo(LinearizationStatus.Eligible), "NEB: Type IIS gives no extra 3' nucleotides");
        Assert.That(a.ExtraBases, Is.EqualTo(0));
        Assert.That(a.RunOffEnd, Is.EqualTo(Rows.PolyAEnd(t)), "run-off ends exactly at the poly(A) end");
        Assert.That(a.IsTypeIIS, Is.True, "BspQI/SapI cut outside their recognition site");
    }

    // M13 - forward-oriented BspQI/SapI right after the poly(A) (T3) adds 11 non-poly(A) bases (oracle: run-off 387, poly(A) end 376).
    [TestCase("BspQI")]
    [TestCase("SapI")]
    public void AssessLinearization_ForwardTypeIIS_AddsElevenBases(string enzyme)
    {
        LinearizationAssessment a = Assess("T3", enzyme);

        Assert.That(a.Status, Is.EqualTo(LinearizationStatus.Eligible));
        Assert.That(a.RunOffEnd, Is.EqualTo(387));
        Assert.That(a.ExtraBases, Is.EqualTo(11));
    }

    // M14 - overhang classes and extra bases: KpnI 3' overhang (extra 1, dsRNA risk, Mu 2018), EcoRI 5' (extra 5), SmaI blunt (extra 3).
    [TestCase("T4", "KpnI", OverhangType.ThreePrime, 1, true)]
    [TestCase("T5", "EcoRI", OverhangType.FivePrime, 5, false)]
    [TestCase("T6", "SmaI", OverhangType.Blunt, 3, false)]
    public void AssessLinearization_OverhangClasses(string template, string enzyme, OverhangType overhang, int extra, bool dsRnaRisk)
    {
        LinearizationAssessment a = Assess(template, enzyme);

        Assert.That(a.Status, Is.EqualTo(LinearizationStatus.Eligible));
        Assert.That(a.Overhang, Is.EqualTo(overhang));
        Assert.That(a.ExtraBases, Is.EqualTo(extra), "oracle run-off geometry");
        Assert.That(a.Dsrna3PrimeOverhangRisk, Is.EqualTo(dsRnaRisk), "Mu 2018: a 3' overhang at the template end gives the most dsRNA by-product");
        Assert.That(a.IsTypeIIS, Is.False);
    }

    // S1 - T8: BsaI near the end of the molecule is found only when circular (Biopython linear drop rule).
    [Test]
    public void AssessLinearization_NearEndSite_CircularVsLinear()
    {
        LinearizationAssessment circ = Assess("T8", "BsaI", circular: true);
        LinearizationAssessment lin = Assess("T8", "BsaI", circular: false);

        Assert.That(circ.SiteCount, Is.EqualTo(1));
        Assert.That(circ.Status, Is.EqualTo(LinearizationStatus.Eligible));
        Assert.That(lin.Status, Is.EqualTo(LinearizationStatus.NoSite), "oracle T8: Biopython linear search returns []");
    }

    // S8 - lower case equals upper case.
    [Test]
    public void AssessLinearization_LowerCasePlasmid_EqualsUpperCase()
    {
        JsonElement t = Rows.Template("T1");

        Assert.That(MrnaIvtTemplate.AssessLinearization(Rows.Seq(t).ToLowerInvariant(), Rows.PolyAEnd(t), "bspqi"),
            Is.EqualTo(MrnaIvtTemplate.AssessLinearization(Rows.Seq(t), Rows.PolyAEnd(t), "BspQI")));
    }

    #endregion

    #region FindLinearizationSites(string, int, bool, IEnumerable<string>?)

    // M15 - ranking on T1: the eligible set equals the oracle (unique, extra >= 0); all extra-0 enzymes come first.
    [Test]
    public void FindLinearizationSites_T1_EligibleSetAndExtraZeroFirst()
    {
        JsonElement t = Rows.Template("T1");
        var oracle = Rows.UniqueCutters(t);
        var expectedEligible = oracle.Where(u => u.ExtraFromPlusOne >= 0).Select(u => u.Enzyme).ToHashSet(StringComparer.Ordinal);
        var expectedZero = oracle.Where(u => u.ExtraFromPlusOne == 0).Select(u => u.Enzyme).ToHashSet(StringComparer.Ordinal);

        var result = MrnaIvtTemplate.FindLinearizationSites(Rows.Seq(t), Rows.PolyAEnd(t));

        Assert.That(result.All(r => r.Status == LinearizationStatus.Eligible), Is.True, "only Eligible candidates are returned");
        Assert.That(result.Select(r => r.Enzyme).ToHashSet(StringComparer.Ordinal), Is.EquivalentTo(expectedEligible),
            "eligible = unique site, outside the transcript, extra >= 0 (oracle)");
        Assert.That(expectedZero, Does.Contain("BspQI").And.Contain("SapI").And.Contain("LguI").And.Contain("Bst6I").And.Contain("EarI"));
        int firstNonZero = result.ToList().FindIndex(r => r.ExtraBases != 0);
        Assert.That(firstNonZero, Is.EqualTo(expectedZero.Count), "all extra-0 enzymes precede every enzyme with extra > 0");
        Assert.That(result.Take(expectedZero.Count).Select(r => r.Enzyme).ToHashSet(StringComparer.Ordinal), Is.EquivalentTo(expectedZero));
    }

    // M15 / ASSUMPTION A5 - within extra 0: blunt/5' before 3' overhang, then enzyme name (ordinal).
    [Test]
    public void Assumption_A5_Ordering_WithinExtraZero_NonThreePrimeBeforeThreePrime_ThenName()
    {
        JsonElement t = Rows.Template("T1");

        var zero = MrnaIvtTemplate.FindLinearizationSites(Rows.Seq(t), Rows.PolyAEnd(t)).Where(r => r.ExtraBases == 0).ToList();

        var expected = zero.OrderBy(r => r.Overhang == OverhangType.ThreePrime ? 1 : 0)
            .ThenBy(r => r.Enzyme, StringComparer.Ordinal).ToList();
        Assert.That(zero.Select(r => r.Enzyme), Is.EqualTo(expected.Select(r => r.Enzyme)),
            "A5 (documented assumption): extra 0 first, blunt/5' before 3', then name");
    }

    // S2 - panel without any site in the plasmid: empty candidate list, no exception.
    [Test]
    public void FindLinearizationSites_NoSiteInPanel_ReturnsEmpty()
    {
        JsonElement t = Rows.Template("T1");

        var result = MrnaIvtTemplate.FindLinearizationSites(Rows.Seq(t), Rows.PolyAEnd(t), true, new[] { "EcoRI" });

        Assert.That(result, Is.Empty);
    }

    // S3 / INV-5 - strand symmetry: the reverse-complemented plasmid (poly(A) end mapped to L - polyAEnd) gives the same eligible set and extras.
    // (Interpretation of the mapping for a transcript running towards lower indices: see TestSpec INV-5.)
    [TestCase("T1")]
    [TestCase("T3")]
    [TestCase("T4")]
    public void FindLinearizationSites_ReverseComplementedPlasmid_SameEligibleSetAndExtras(string template)
    {
        JsonElement t = Rows.Template(template);
        string seq = Rows.Seq(t);
        int polyAEnd = Rows.PolyAEnd(t);

        var fwd = MrnaIvtTemplate.FindLinearizationSites(seq, polyAEnd);
        var rev = MrnaIvtTemplate.FindLinearizationSites(Rows.ReverseComplement(seq), seq.Length - polyAEnd);

        Assert.That(rev.Select(r => (r.Enzyme, r.ExtraBases)).OrderBy(x => x.Enzyme, StringComparer.Ordinal),
            Is.EqualTo(fwd.Select(r => (r.Enzyme, r.ExtraBases)).OrderBy(x => x.Enzyme, StringComparer.Ordinal)),
            "double-stranded DNA is strand-symmetric (INV-5)");
    }

    // C2 / INV-7 - deterministic and independent of the order of the supplied enzyme names.
    [Test]
    public void FindLinearizationSites_ShuffledEnzymeNames_IdenticalOrderedOutput()
    {
        JsonElement t = Rows.Template("T1");
        string[] names = { "BspQI", "SapI", "EarI", "LguI", "KpnI", "EcoRI", "SmaI" };

        var a = MrnaIvtTemplate.FindLinearizationSites(Rows.Seq(t), Rows.PolyAEnd(t), true, names);
        var b = MrnaIvtTemplate.FindLinearizationSites(Rows.Seq(t), Rows.PolyAEnd(t), true, names.Reverse());

        Assert.That(b, Is.EqualTo(a));
    }

    #endregion

    #region AnalyzeTemplate(string, int, bool)

    // S7 - the report is the composition of the individual calls (delegation).
    // NOTE: member names of IvtTemplateReport are not fixed by the TestSpec; the names below are the phase-U4 proposal
    //       (Promoters, Linearization, Warnings) and are reported to the design review.
    [Test]
    public void AnalyzeTemplate_T1_EqualsIndividualCalls()
    {
        JsonElement t = Rows.Template("T1");
        string seq = Rows.Seq(t);
        int polyAEnd = Rows.PolyAEnd(t);

        IvtTemplateReport report = MrnaIvtTemplate.AnalyzeTemplate(seq, polyAEnd);

        Assert.That(report.Promoters, Is.EqualTo(MrnaIvtTemplate.FindT7Promoters(seq)));
        Assert.That(report.Linearization, Is.EqualTo(MrnaIvtTemplate.FindLinearizationSites(seq, polyAEnd)));
    }

    // S4 / S2 - a template without promoter or without any eligible site is reported, not thrown.
    [Test]
    public void AnalyzeTemplate_NoPromoter_WarnsAndDoesNotThrow()
    {
        string seq = new string('A', 100) + "GCTCTTC" + new string('C', 40);

        IvtTemplateReport report = null!;
        Assert.DoesNotThrow(() => report = MrnaIvtTemplate.AnalyzeTemplate(seq, 100));

        Assert.That(report.Promoters, Is.Empty);
        Assert.That(report.Warnings, Is.Not.Empty, "the report must say that no T7 promoter was found");
    }

    // C3 - 20 kb random template (fixed seed) completes.
    [Test]
    public void AnalyzeTemplate_LargeRandomTemplate_Completes()
    {
        var rng = new Random(20261223);
        string seq = MrnaIvtTemplate.T7PromoterConsensus + new string(Enumerable.Range(0, 20000).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

        Assert.DoesNotThrow(() => MrnaIvtTemplate.AnalyzeTemplate(seq, 15000));
    }

    #endregion

    #region Circular geometry (U8 F-IVT-1): the transcript runs from +1 around the origin to the poly(A) end

    // Fillers contain only C and T, so the only BsaI (GGTCTC / GAGACC) site of each template is the one written in.
    // Expected values are hand computations, confirmed with Biopython 1.89 BsaI.search(linear=False) and BsaI.ovhg = -4:
    // run-off = (Biopython cut position - 1) - ovhg = site start + 11 (REBASE BsaI GGTCTC(1/5): top cut 7, bottom cut 11 from the site start).
    private static string Filler(int n) => string.Concat(Enumerable.Repeat("CT", n)).Substring(0, n);

    private const string Core = "TAATACGACTCACTATAG";

    // The transcript starts at the promoter (+1 = 107) and wraps over the origin to the poly(A) end 60: 92 + 60 = 152 nt.
    // The BsaI site (148..153) lies after +1, inside the transcript: the run-off ends 52 nt after +1, i.e. 100 nt short of the poly(A) end.
    [Test]
    public void AssessLinearization_Circular_TranscriptWrapsOrigin_SiteInsideTranscript_IsNotEligible()
    {
        string plasmid = Filler(20) + new string('A', 40) + Filler(30) + Core + Filler(40) + "GGTCTC" + Filler(5) + Filler(40);

        var a = MrnaIvtTemplate.AssessLinearization(plasmid, 60, "BsaI");
        var panel = MrnaIvtTemplate.FindLinearizationSites(plasmid, 60, true, new[] { "BsaI" });

        Assert.That(plasmid.Length, Is.EqualTo(199));
        Assert.That(a.SiteCount, Is.EqualTo(1), "Biopython BsaI.search(circular): one site");
        Assert.That(a.RunOffEnd, Is.EqualTo(159), "site start 148 + 11 (BsaI cuts 7 / 11 from the site start; Biopython 156 - 1 + 4)");
        Assert.That(a.Status, Is.EqualTo(LinearizationStatus.SiteInsideTranscript), "the site is between +1 and the wrapped poly(A): it truncates the transcript (NEB; Grier 2016)");
        Assert.That(a.ExtraBases, Is.EqualTo(-100), "run-off 52 nt after +1 against a poly(A) end 152 nt after +1");
        Assert.That(panel, Is.Empty, "not an eligible candidate");
    }

    // A forward BsaI site straddling the origin directly after the poly(A) end (166): GGT at 166..168 + CTC at 0..2.
    // Run-off = site start + 11 = 177 = 8 (mod 169): 11 non-poly(A) bases (the oracle T3 geometry of BspQI, here for BsaI) across the origin.
    [Test]
    public void AssessLinearization_Circular_SiteAcrossOrigin_ExtraBasesCountedAcrossOrigin()
    {
        string plasmid = "CTC" + Filler(5) + Core + Filler(100) + new string('A', 40) + "GGT";

        var a = MrnaIvtTemplate.AssessLinearization(plasmid, 166, "BsaI");

        Assert.That(plasmid.Length, Is.EqualTo(169));
        Assert.That(a.SiteCount, Is.EqualTo(1), "Biopython BsaI.search(circular): one site (position 5, 1-based)");
        Assert.That(a.Status, Is.EqualTo(LinearizationStatus.Eligible), "the site is after the poly(A) end and before +1");
        Assert.That(a.ExtraBases, Is.EqualTo(11), "5 (Biopython cut) -1 +4 = 8 = 177 - 169: eleven bases after the poly(A) end");
        Assert.That(a.RunOffEnd, Is.EqualTo(8), "wrapped coordinate of the run-off end");
    }

    // A site upstream of the promoter is reached after the polymerase has passed the end of the numbering: 30 + 31 bases after the poly(A).
    [Test]
    public void AssessLinearization_Circular_SiteUpstreamOfPromoter_ReachedAfterWrap()
    {
        string plasmid = Filler(20) + "GGTCTC" + Filler(20) + Core + Filler(100) + new string('A', 40) + Filler(30);

        var a = MrnaIvtTemplate.AssessLinearization(plasmid, 204, "BsaI");

        Assert.That(plasmid.Length, Is.EqualTo(234));
        Assert.That(a.SiteCount, Is.EqualTo(1));
        Assert.That(a.RunOffEnd, Is.EqualTo(31), "Biopython cut 28 - 1 + 4");
        Assert.That(a.Status, Is.EqualTo(LinearizationStatus.Eligible), "outside the transcript (INV-4)");
        Assert.That(a.ExtraBases, Is.EqualTo(61), "(234 - 204) bases to the end of the numbering + 31");
    }

    #region AG-initiated templates (CleanCap AG, BNT162b2): +1 = A, +2 = G
    // Sources: TriLink CleanCap AG insert (promoter TAATACGACTCACTATA, then +1 = A, +2 = G; MRNA-TAIL-CAP-001 Evidence S1) and RefSeq NC_001604.1
    // (+1 is the first RNA nucleotide; phiOL and phi2.5 carry A at +1). The geometry equals the GG-initiated plasmids above with the
    // 19-nt promoter + AG written for the 18-nt core + filler base, so every expected number is the one of the GG sibling test.

    private const string CoreAg = "TAATACGACTCACTATAAG";

    [Test]
    public void AssessLinearization_Circular_AgInitiated_SiteUpstreamOfPromoter_PlusOneIsTheAdenine()
    {
        string plasmid = Filler(20) + "GGTCTC" + Filler(20) + CoreAg + Filler(99) + new string('A', 40) + Filler(30);

        var a = MrnaIvtTemplate.AssessLinearization(plasmid, 204, "BsaI");

        Assert.That(plasmid.Length, Is.EqualTo(234));
        Assert.That(a.Status, Is.EqualTo(LinearizationStatus.Eligible), "outside the transcript (INV-4); +1 is the A at index 63, so the site at 20 is upstream");
        Assert.That(a.RunOffEnd, Is.EqualTo(31), "Biopython cut 28 - 1 + 4");
        Assert.That(a.ExtraBases, Is.EqualTo(61), "(234 - 204) bases to the end of the numbering + 31: the AG promoter is recognised, so the run is measured around the circle");
    }

    [Test]
    public void AssessLinearization_Circular_AgInitiated_TranscriptWrapsOrigin_SiteInsideTranscript()
    {
        string plasmid = Filler(20) + new string('A', 40) + Filler(30) + CoreAg + Filler(39) + "GGTCTC" + Filler(5) + Filler(40);

        var a = MrnaIvtTemplate.AssessLinearization(plasmid, 60, "BsaI");

        Assert.That(plasmid.Length, Is.EqualTo(199));
        Assert.That(a.Status, Is.EqualTo(LinearizationStatus.SiteInsideTranscript), "+1 = 107 (the A); the site at 148 lies between +1 and the wrapped poly(A) end");
        Assert.That(a.ExtraBases, Is.EqualTo(-100), "same geometry as the GG-initiated test: 52 nt after +1 against 152");
    }

    // Strand symmetry: the reverse complement of an AG plasmid, with the poly(T) start mirrored, gives the same extra bases.
    [Test]
    public void AssessLinearization_Circular_AgInitiated_ReverseComplement_SameExtraBases()
    {
        string plasmid = Filler(20) + "GGTCTC" + Filler(20) + CoreAg + Filler(99) + new string('A', 40) + Filler(30);
        string rc = string.Concat(plasmid.Reverse().Select(c => c switch { 'A' => 'T', 'T' => 'A', 'C' => 'G', _ => 'C' }));

        var fwd = MrnaIvtTemplate.AssessLinearization(plasmid, 204, "BsaI");
        var rev = MrnaIvtTemplate.AssessLinearization(rc, plasmid.Length - 204, "BsaI");

        Assert.That(rev.Status, Is.EqualTo(fwd.Status));
        Assert.That(rev.ExtraBases, Is.EqualTo(fwd.ExtraBases));
    }

    [Test]
    public void AnalyzeTemplate_AgInitiated_ReportsThePromoterAndNoMissingPromoterWarning()
    {
        string plasmid = Filler(20) + "GGTCTC" + Filler(20) + CoreAg + Filler(99) + new string('A', 40) + Filler(30);

        var report = MrnaIvtTemplate.AnalyzeTemplate(plasmid, 204);

        Assert.That(report.Promoters, Has.Count.EqualTo(1));
        Assert.That(report.Promoters[0].Mismatches, Is.EqualTo(0));
        Assert.That(report.Promoters[0].TranscriptionStart, Is.EqualTo(63));
        Assert.That(report.Promoters[0].PlusOneBase, Is.EqualTo('A'));
        Assert.That(report.Warnings, Has.None.Contains("No T7 promoter"));
    }

    #endregion

    // The report follows the transcript across the origin: a PTH motif TTTTCTTG (Macdonald 1994) written at 10..17 lies in the transcript.
    [Test]
    public void AnalyzeTemplate_Circular_TranscriptWrapsOrigin_ChecksTheWholeTranscript()
    {
        string plasmid = Filler(10) + "TTTTCTTG" + Filler(2) + new string('A', 40) + Filler(30) + Core + Filler(40);
        // Promoter at 90, so +1 = 107; the transcript is 107..147 (41 nt) followed by 0..59, so the motif at 10 has transcript offset 41 + 10.
        int expectedStart = plasmid.Length - 107 + 10;

        var report = MrnaIvtTemplate.AnalyzeTemplate(plasmid, 60);

        Assert.That(report.TerminationSignals.Select(x => (x.Kind, x.Start)),
            Does.Contain((IvtTerminationKind.InterruptedUTract, expectedStart)));
    }

    // Linear molecule whose poly(A) end precedes +1: no transcript can be read; the report says so.
    [Test]
    public void AnalyzeTemplate_PolyAEndBeforePromoter_Linear_ReportsWarning()
    {
        string plasmid = Filler(20) + new string('A', 40) + Filler(30) + Core + Filler(40);

        var report = MrnaIvtTemplate.AnalyzeTemplate(plasmid, 60, circular: false);

        Assert.That(report.Warnings, Has.Some.Contains("poly(A) end"));
    }

    // TestSpec section 7 (4): findings that depend on the unpublished stem / U-run / gap thresholds are labelled as assumptions in the report.
    [Test]
    public void AnalyzeTemplate_TerminationSignalWarning_LabelsThresholdsAsAssumptions()
    {
        string plasmid = Core + Filler(10) + "TTTTCTTG" + Filler(10) + new string('A', 40) + "T";

        var report = MrnaIvtTemplate.AnalyzeTemplate(plasmid, plasmid.Length - 1);

        Assert.That(report.TerminationSignals, Has.Some.Matches<IvtTerminationSignal>(x => x.Kind == IvtTerminationKind.InterruptedUTract),
            "Macdonald 1994: the UUUUCUUG PTH motif");
        Assert.That(report.Warnings, Has.Some.Contains("premature-termination").And.Contains("ASSUMPTION"),
            "ASSUMPTIONS A1-A3 (TestSpec section 6) must be named in the warning");
    }

    #endregion

    #region Input contract (M16)

    private const string Plasmid = "TAATACGACTCACTATAGGGAGAAAAAAAAAAAAGAAGAGC";

    [Test]
    public void AssessLinearization_NullPlasmid_ThrowsArgumentNull() =>
        Assert.Throws<ArgumentNullException>(() => MrnaIvtTemplate.AssessLinearization(null!, 0, "BspQI"));

    [Test]
    public void AssessLinearization_NullEnzymeName_ThrowsArgumentNull() =>
        Assert.Throws<ArgumentNullException>(() => MrnaIvtTemplate.AssessLinearization(Plasmid, 10, null!));

    [Test]
    public void AssessLinearization_EmptyPlasmid_ThrowsArgument() =>
        Assert.Throws<ArgumentException>(() => MrnaIvtTemplate.AssessLinearization(string.Empty, 0, "BspQI"));

    [TestCase(-1)]
    [TestCase(42)]
    public void AssessLinearization_PolyAEndOutsideMolecule_ThrowsArgumentOutOfRange(int polyAEnd) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => MrnaIvtTemplate.AssessLinearization(Plasmid, polyAEnd, "BspQI"));

    [Test]
    public void AssessLinearization_UnknownEnzyme_ThrowsArgument() =>
        Assert.Throws<ArgumentException>(() => MrnaIvtTemplate.AssessLinearization(Plasmid, 10, "NotAnEnzymeXYZ"));

    [Test]
    public void AssessLinearization_NonAcgt_ThrowsArgument() =>
        Assert.Throws<ArgumentException>(() => MrnaIvtTemplate.AssessLinearization(Plasmid.Replace('G', 'N'), 10, "BspQI"));

    // S8 - U is RNA, not DNA.
    [Test]
    public void AssessLinearization_UracilInDna_ThrowsArgument() =>
        Assert.Throws<ArgumentException>(() => MrnaIvtTemplate.AssessLinearization(Plasmid.Replace('T', 'U'), 10, "BspQI"));

    [Test]
    public void FindLinearizationSites_NullPlasmid_ThrowsArgumentNull() =>
        Assert.Throws<ArgumentNullException>(() => MrnaIvtTemplate.FindLinearizationSites(null!, 0));

    [Test]
    public void FindLinearizationSites_UnknownEnzymeInPanel_ThrowsArgument() =>
        Assert.Throws<ArgumentException>(() => MrnaIvtTemplate.FindLinearizationSites(Plasmid, 10, true, new[] { "NotAnEnzymeXYZ" }));

    [Test]
    public void AnalyzeTemplate_NullPlasmid_ThrowsArgumentNull() =>
        Assert.Throws<ArgumentNullException>(() => MrnaIvtTemplate.AnalyzeTemplate(null!, 0));

    [TestCase(-1)]
    [TestCase(42)]
    public void AnalyzeTemplate_PolyAEndOutsideMolecule_ThrowsArgumentOutOfRange(int polyAEnd) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => MrnaIvtTemplate.AnalyzeTemplate(Plasmid, polyAEnd));

    #endregion
}
