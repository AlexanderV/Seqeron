// ONCO-FUSION-002 — Known Fusion Database Lookup
// Evidence: docs/Evidence/ONCO-FUSION-002-Evidence.md
// TestSpec: tests/TestSpecs/ONCO-FUSION-002.md
// Source: Bruford et al. (2021). HGNC recommendations for the designation of gene fusions.
//         Leukemia 35(11):3040-3043. https://pmc.ncbi.nlm.nih.gov/articles/PMC8550944/
//         ("a double colon (::)"; "the 5′ partner gene should always be listed first"; "BCR::ABL1").

using Call = Seqeron.Genomics.Oncology.OncologyAnalyzer.FusionCall;
using Frame = Seqeron.Genomics.Oncology.OncologyAnalyzer.FusionReadingFrame;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_MatchKnownFusions_Tests
{
    private static Call MakeCall(string gene5p, string gene3p) =>
        new(gene5p, gene3p, JunctionReads: 5, DiscordantMates: 4, TotalSupport: 9, Frame.InFrame);

    #region GetFusionAnnotation — HGNC designation format

    // M1 — Bruford et al. (2021): 5' gene first, double-colon separator; BCR is 5', ABL1 is 3' → "BCR::ABL1".
    [Test]
    public void GetFusionAnnotation_BcrAbl1_FivePrimeFirstDoubleColon()
    {
        string designation = OncologyAnalyzer.GetFusionAnnotation("BCR", "ABL1");

        Assert.That(designation, Is.EqualTo("BCR::ABL1"),
            "HGNC: 5' partner first, joined by '::' — the worked example BCR::ABL1 (Bruford et al. 2021).");
    }

    // M2 — Direction matters: 5' partner is fixed by role, not sorted, so swapping yields a different designation.
    [Test]
    public void GetFusionAnnotation_Reciprocal_IsDirectional()
    {
        string forward = OncologyAnalyzer.GetFusionAnnotation("BCR", "ABL1");
        string reciprocal = OncologyAnalyzer.GetFusionAnnotation("ABL1", "BCR");

        Assert.Multiple(() =>
        {
            Assert.That(reciprocal, Is.EqualTo("ABL1::BCR"),
                "Reciprocal designation lists ABL1 as the 5' partner (Bruford et al. 2021).");
            Assert.That(reciprocal, Is.Not.EqualTo(forward),
                "A::B and B::A are different fusions because the 5' partner is always listed first.");
        });
    }

    // S2 — designation is a verbatim concatenation, so it preserves the input case of the symbols.
    [Test]
    public void GetFusionAnnotation_PreservesInputCase()
    {
        string designation = OncologyAnalyzer.GetFusionAnnotation("bcr", "abl1");

        Assert.That(designation, Is.EqualTo("bcr::abl1"),
            "The designation is verbatim gene5p + '::' + gene3p; case folding belongs to matching, not formatting.");
    }

    // M6 — null 5' partner is invalid input.
    [Test]
    public void GetFusionAnnotation_NullFivePrime_Throws()
    {
        Assert.That(() => OncologyAnalyzer.GetFusionAnnotation(null!, "ABL1"),
            NUnit.Framework.Throws.ArgumentException, "A null 5' partner symbol cannot form a designation.");
    }

    // M7 — empty 3' partner is invalid input.
    [Test]
    public void GetFusionAnnotation_EmptyThreePrime_Throws()
    {
        Assert.That(() => OncologyAnalyzer.GetFusionAnnotation("BCR", ""),
            NUnit.Framework.Throws.ArgumentException, "An empty 3' partner symbol cannot form a designation.");
    }

    // M7b — empty 5' partner is invalid input (the other half of the 5' validation branch).
    [Test]
    public void GetFusionAnnotation_EmptyFivePrime_Throws()
    {
        Assert.That(() => OncologyAnalyzer.GetFusionAnnotation("", "ABL1"),
            NUnit.Framework.Throws.ArgumentException, "An empty 5' partner symbol cannot form a designation.");
    }

    // M6b — null 3' partner is invalid input (the other half of the 3' validation branch).
    [Test]
    public void GetFusionAnnotation_NullThreePrime_Throws()
    {
        Assert.That(() => OncologyAnalyzer.GetFusionAnnotation("BCR", null!),
            NUnit.Framework.Throws.ArgumentException, "A null 3' partner symbol cannot form a designation.");
    }

    // M7c — whitespace-only symbols are rejected (contract: non-empty, non-whitespace).
    [Test]
    public void GetFusionAnnotation_WhitespaceSymbols_Throw()
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => OncologyAnalyzer.GetFusionAnnotation("   ", "ABL1"),
                NUnit.Framework.Throws.ArgumentException, "A whitespace-only 5' partner is not a valid symbol.");
            Assert.That(() => OncologyAnalyzer.GetFusionAnnotation("BCR", "\t"),
                NUnit.Framework.Throws.ArgumentException, "A whitespace-only 3' partner is not a valid symbol.");
        });
    }

    #endregion

    #region MatchKnownFusions — directional lookup against caller-supplied set

    // M3 — designation present in the caller's set → matched, annotation returned, keyed by 5'::3'.
    [Test]
    public void MatchKnownFusions_DesignationPresent_ReturnsAnnotation()
    {
        var known = new Dictionary<string, string>
        {
            ["EML4::ALK"] = "NSCLC driver",
        };

        OncologyAnalyzer.KnownFusionMatch match =
            OncologyAnalyzer.MatchKnownFusions(MakeCall("EML4", "ALK"), known);

        Assert.Multiple(() =>
        {
            Assert.That(match.IsKnown, Is.True, "EML4::ALK is present in the supplied set.");
            Assert.That(match.Designation, Is.EqualTo("EML4::ALK"), "Key built 5' first per HGNC.");
            Assert.That(match.Annotation, Is.EqualTo("NSCLC driver"), "The caller-supplied annotation is returned.");
        });
    }

    // M4 — only the reciprocal key is present; the lookup is directional → no match.
    [Test]
    public void MatchKnownFusions_OnlyReciprocalPresent_NoMatch()
    {
        var known = new Dictionary<string, string>
        {
            ["ALK::EML4"] = "reciprocal (different fusion)",
        };

        OncologyAnalyzer.KnownFusionMatch match =
            OncologyAnalyzer.MatchKnownFusions(MakeCall("EML4", "ALK"), known);

        Assert.Multiple(() =>
        {
            Assert.That(match.IsKnown, Is.False,
                "EML4::ALK ≠ ALK::EML4: the 5'-first rule makes the designation directional (Bruford et al. 2021).");
            Assert.That(match.Annotation, Is.Null, "An unmatched lookup carries no annotation.");
            Assert.That(match.Designation, Is.EqualTo("EML4::ALK"), "Designation reflects the query, not the set.");
        });
    }

    // M5 — query absent from the set → no match.
    [Test]
    public void MatchKnownFusions_DesignationAbsent_NoMatch()
    {
        var known = new Dictionary<string, string>
        {
            ["BCR::ABL1"] = "CML driver",
        };

        OncologyAnalyzer.KnownFusionMatch match =
            OncologyAnalyzer.MatchKnownFusions(MakeCall("EML4", "ALK"), known);

        Assert.That(match.IsKnown, Is.False, "EML4::ALK is not in a set containing only BCR::ABL1.");
    }

    // M8 — null known-fusion map is invalid input.
    [Test]
    public void MatchKnownFusions_NullKnownSet_Throws()
    {
        Assert.That(() => OncologyAnalyzer.MatchKnownFusions(MakeCall("EML4", "ALK"), null!),
            NUnit.Framework.Throws.ArgumentNullException, "The known-fusion set must be supplied.");
    }

    // M8b — a fusion with an invalid (empty) partner symbol propagates the designation-format contract.
    [Test]
    public void MatchKnownFusions_EmptyPartner_Throws()
    {
        var known = new Dictionary<string, string> { ["EML4::ALK"] = "NSCLC driver" };

        Assert.That(() => OncologyAnalyzer.MatchKnownFusions(MakeCall("", "ALK"), known),
            NUnit.Framework.Throws.ArgumentException,
            "An empty partner symbol cannot form the 5'::3' lookup key (delegates to GetFusionAnnotation).");
    }

    // S1 — case-insensitive symbol matching: lowercased query matches a stored uppercase designation.
    [Test]
    public void MatchKnownFusions_CaseInsensitiveSymbols_Match()
    {
        var known = new Dictionary<string, string>
        {
            ["EML4::ALK"] = "NSCLC driver",
        };

        OncologyAnalyzer.KnownFusionMatch match =
            OncologyAnalyzer.MatchKnownFusions(MakeCall("eml4", "alk"), known);

        Assert.Multiple(() =>
        {
            Assert.That(match.IsKnown, Is.True, "Symbol comparison is case-insensitive (INV-04).");
            Assert.That(match.Annotation, Is.EqualTo("NSCLC driver"), "The stored annotation is returned for the case-folded match.");
        });
    }

    // C1 — integration: a FusionCall produced by DetectFusions matches by its designation.
    [Test]
    public void MatchKnownFusions_FromDetectFusions_Match()
    {
        var candidates = new[] { new OncologyAnalyzer.FusionCandidate("EML4", "ALK", 3, 2, 4) };
        IReadOnlyList<Call> calls = OncologyAnalyzer.DetectFusions(candidates);
        var known = new Dictionary<string, string>(StringComparer.OrdinalIgnoreCase)
        {
            ["EML4::ALK"] = "NSCLC driver",
        };

        OncologyAnalyzer.KnownFusionMatch match = OncologyAnalyzer.MatchKnownFusions(calls.Single(), known);

        Assert.Multiple(() =>
        {
            Assert.That(match.Designation, Is.EqualTo("EML4::ALK"), "Designation derived from the detected fusion's partners.");
            Assert.That(match.IsKnown, Is.True, "The detected EML4::ALK fusion is present in the known set.");
        });
    }

    #endregion

    #region Fusion gene and read-through designations

    // Bruford et al. 2021 (HGNC, PMC8550944): the hyphen was approved for "denoting readthrough transcripts, e.g., INS-IGF2"; "The double colon (::) should be used for all types of gene fusions",
    // which includes chimeric transcripts that arise at the RNA level ("the HGVS already recommends using the double colon to describe RNA fusion transcripts").
    // FusionCall.IsReadThrough is Arriba's geometric flag "deletion/read-through" (a deletion < 400 kb): it does not establish a read-through transcript, so it must not hide a known fusion gene.
    [Test]
    public void GetFusionAnnotation_HyphenOnlyForAnEstablishedReadThroughTranscript()
    {
        Assert.That(OncologyAnalyzer.GetFusionAnnotation("INS", "IGF2", isReadThrough: true), Is.EqualTo("INS-IGF2"));
        Assert.That(OncologyAnalyzer.GetFusionAnnotation("BCR", "ABL1"), Is.EqualTo("BCR::ABL1"));
    }

    [TestCase(true)]
    [TestCase(false)]
    public void MatchKnownFusions_FusionGeneEntry_IsFoundWhateverTheReadThroughFlag(bool flagged)
    {
        var known = new Dictionary<string, string> { ["GOPC::ROS1"] = "fusion", ["INS-IGF2"] = "read-through", ["INS::IGF2"] = "fusion" };
        var call = MakeCall("GOPC", "ROS1") with { IsReadThrough = flagged };
        Assert.That(OncologyAnalyzer.MatchKnownFusions(call, known), Is.EqualTo(new OncologyAnalyzer.KnownFusionMatch("GOPC::ROS1", true, "fusion")));
        Assert.That(OncologyAnalyzer.MatchKnownFusions(call with { Gene5Prime = "INS", Gene3Prime = "IGF2" }, known),
            Is.EqualTo(new OncologyAnalyzer.KnownFusionMatch("INS::IGF2", true, "fusion")), "both designations listed: the fusion gene comes first");
        Assert.That(OncologyAnalyzer.MatchKnownFusions(call with { Gene3Prime = "X" }, known), Is.EqualTo(new OncologyAnalyzer.KnownFusionMatch("GOPC::X", false, null)), "no entry: '::'");
    }

    [Test]
    public void MatchKnownFusions_ReadThroughTranscriptEntry_IsFoundUnlessTheGeometryExcludesAReadThrough()
    {
        var known = new Dictionary<string, string> { ["ins-igf2"] = "read-through" };
        var expected = new OncologyAnalyzer.KnownFusionMatch("INS-IGF2", true, "read-through");
        // INS and IGF2 are neighbours on the reverse strand of chromosome 11 (Ensembl, GRCh38: 11:2159779-2161221 and 11:2129112-2158596).
        var deletion = new OncologyAnalyzer.FusionBreakpointGeometry(
            "11", 2_133_000, OncologyAnalyzer.BreakpointDirection.Downstream, 2_129_112, 2_158_596, false,
            "11", 2_160_000, OncologyAnalyzer.BreakpointDirection.Upstream, 2_159_779, 2_161_221, false);
        var candidate = new OncologyAnalyzer.FusionCandidate("INS", "IGF2", 3, 3, 4);

        OncologyAnalyzer.KnownFusionMatch Match(OncologyAnalyzer.FusionBreakpointGeometry? geometry, bool ambiguous = false, bool swapped = false)
        {
            OncologyAnalyzer.FusionCandidate c = candidate with { Geometry = geometry };
            c = swapped ? c with { Gene5Prime = "IGF2", Gene3Prime = "INS" } : c;
            return OncologyAnalyzer.MatchKnownFusions(OncologyAnalyzer.DetectFusions([c]).Single(), known, ambiguous);
        }

        Assert.Multiple(() =>
        {
            Assert.That(Match(deletion), Is.EqualTo(expected), "deletion/read-through");
            Assert.That(Match(null), Is.EqualTo(expected), "nothing is known about the geometry");
            Assert.That(OncologyAnalyzer.MatchKnownFusions(MakeCall("INS", "IGF2"), known), Is.EqualTo(expected), "a call made by hand carries no geometry");
            Assert.That(Match(deletion with { Direction2 = OncologyAnalyzer.BreakpointDirection.Downstream }), Is.EqualTo(new OncologyAnalyzer.KnownFusionMatch("INS::IGF2", false, null)), "inversion");
            Assert.That(Match(deletion with { Contig2 = "12" }).IsKnown, Is.False, "translocation");
            Assert.That(Match(deletion, swapped: true).IsKnown, Is.False, "directional");
            Assert.That(Match(deletion, ambiguous: true, swapped: true), Is.EqualTo(new OncologyAnalyzer.KnownFusionMatch("IGF2::INS", true, "read-through", IsReciprocalMatch: true)));
        });
    }

    #endregion

    #region Events and rows of RunArriba

    private static OncologyAnalyzer.ArribaFusionEvent MakeEvent(OncologyAnalyzer.ArribaGene gene1, OncologyAnalyzer.ArribaGene gene2, bool startsInGene1 = true, bool ambiguous = false, int contig2 = 1, int breakpoint2 = 1000) => new()
    {
        Gene1 = gene1, Gene2 = gene2, Contig1 = 0, Contig2 = contig2, Breakpoint1 = 1000, Breakpoint2 = breakpoint2, Direction1 = OncologyAnalyzer.BreakpointDirection.Downstream,
        Direction2 = OncologyAnalyzer.BreakpointDirection.Upstream, TranscriptStartsInGene1 = startsInGene1, TranscriptStartAmbiguous = ambiguous
    };

    [Test]
    public void MatchKnownFusions_ArribaEvent_TakesOrderAndAmbiguityFromTheEvent()
    {
        OncologyAnalyzer.ArribaGene bcr = new() { Name = "BCR" }, abl = new() { Name = "ABL1", Contig = 1 }, between = new() { IsDummy = true, Contig = 1 };
        var known = new Dictionary<string, string> { ["bcr::abl1"] = "CML", ["BCR-ABL1"] = "read-through" };
        OncologyAnalyzer.KnownFusionMatch direct = new("BCR::ABL1", true, "CML"), swapped = new("ABL1::BCR", true, "CML", IsReciprocalMatch: true), unknown = new("ABL1::BCR", false, null);

        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.MatchKnownFusions(MakeEvent(bcr, abl), known), Is.EqualTo(direct));
            Assert.That(OncologyAnalyzer.MatchKnownFusions(MakeEvent(abl, bcr, startsInGene1: false), known), Is.EqualTo(direct), "the transcript starts in gene 2");
            Assert.That(OncologyAnalyzer.MatchKnownFusions(MakeEvent(abl, bcr), known), Is.EqualTo(unknown), "directional");

            // recover_known_fusions.cpp: transcript_start_ambiguous && !(contig1 == contig2 && abs(breakpoint2 - breakpoint1) < 1000000)
            Assert.That(OncologyAnalyzer.MatchKnownFusions(MakeEvent(abl, bcr, ambiguous: true), known), Is.EqualTo(swapped));
            Assert.That(OncologyAnalyzer.MatchKnownFusions(MakeEvent(abl, bcr, ambiguous: true, contig2: 0, breakpoint2: 1_000_999), known), Is.EqualTo(unknown), "close to each other");
            Assert.That(OncologyAnalyzer.MatchKnownFusions(MakeEvent(abl, bcr, ambiguous: true, contig2: 0, breakpoint2: 1_001_000), known), Is.EqualTo(swapped));

            Assert.That(OncologyAnalyzer.MatchKnownFusions(MakeEvent(bcr, between), known), Is.EqualTo(new OncologyAnalyzer.KnownFusionMatch("BCR::?", false, null)));
            Assert.That(OncologyAnalyzer.MatchKnownFusions(MakeEvent(bcr, between, startsInGene1: false), new Dictionary<string, string> { ["?::BCR"] = "x" }), Is.EqualTo(new OncologyAnalyzer.KnownFusionMatch("?::BCR", true, "x")));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.MatchKnownFusions(MakeEvent(bcr, new OncologyAnalyzer.ArribaGene()), known), "a gene without name");
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.MatchKnownFusions((OncologyAnalyzer.ArribaFusionEvent)null!, known));
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.MatchKnownFusions((OncologyAnalyzer.ArribaOutputRow)null!, known));
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.MatchKnownFusions(MakeEvent(bcr, abl), null!));
        });
    }

    [Test]
    public void MatchKnownFusions_ArribaEvent_ReadThroughEntryNeedsAReadThrough()
    {
        // INS and IGF2 as above; IsReadThrough: a deletion shorter than 400 kb
        OncologyAnalyzer.ArribaGene ins = new() { Name = "INS" }, igf2 = new() { Name = "IGF2" };
        var known = new Dictionary<string, string> { ["INS-IGF2"] = "read-through" };
        OncologyAnalyzer.ArribaFusionEvent near = MakeEvent(ins, igf2, contig2: 0, breakpoint2: 21_000), far = MakeEvent(ins, igf2, contig2: 0, breakpoint2: 2_001_000);
        Assert.That((near.IsReadThrough, far.IsReadThrough), Is.EqualTo((true, false)));
        Assert.That(OncologyAnalyzer.MatchKnownFusions(near, known), Is.EqualTo(new OncologyAnalyzer.KnownFusionMatch("INS-IGF2", true, "read-through")));
        Assert.That(OncologyAnalyzer.MatchKnownFusions(far, known), Is.EqualTo(new OncologyAnalyzer.KnownFusionMatch("INS::IGF2", false, null)));
    }

    /// <summary>The first two columns that executed Arriba v2.5.1 has written (5' gene first) are the designation, for all rows of the stored runs. A partner without gene, for which Arriba names the genes on both sides, has the gene strand <c>.</c> in the file and is <c>?</c> here.</summary>
    [Test]
    public void MatchKnownFusions_ArribaRows_HaveTheGenesOfFusionsTsv()
    {
        int genes = 0, intergenic = 0, swapped = 0;
        foreach (ILookup<string, string> byKind in OncologyAnalyzer_ArribaOutput_Tests.StoredOutputCases.Value.Where(c => c.Contains("ROW")))
        {
            ArribaPipelineOracle.Input input = ArribaPipelineOracle.Input.Parse(byKind);
            IReadOnlyList<OncologyAnalyzer.ArribaOutputRow> rows = OncologyAnalyzer.GetArribaOutputRows(OncologyAnalyzer.RunArriba(input.Assembly, input.Annotation, input.Records, input.ChimericRecords, input.Options));
            string[][] written = [.. byKind["ROW"].Where(l => !l.StartsWith("#gene1", StringComparison.Ordinal)).Select(l => l.Split('\t'))];
            Assert.That(written, Has.Length.EqualTo(rows.Count));
            for (int i = 0; i < written.Length; i++)
            {
                (string five, string three) = (written[i][2][0] == '.' ? "?" : written[i][0], written[i][3][0] == '.' ? "?" : written[i][1]);
                Assert.That(OncologyAnalyzer.MatchKnownFusions(rows[i], new Dictionary<string, string> { [$"{five}::{three}"] = "x" }), Is.EqualTo(new OncologyAnalyzer.KnownFusionMatch($"{five}::{three}", true, "x")));
                genes += five != "?" && three != "?" ? 1 : 0;
                intergenic += five == "?" || three == "?" ? 1 : 0;
                swapped += rows[i].Event.TranscriptStartsInGene1 ? 0 : 1;
            }
        }

        Assert.That((genes, intergenic), Is.EqualTo((44, 18)));
        Assert.That(swapped, Is.GreaterThan(0));
    }

    #endregion

    #region Orientation ambiguity (Arriba known_fusions semantics)

    // Arriba 04-Input-files: "The order of the given regions is important ... If Arriba cannot determine with confidence which
    // gene constitutes the 5' and which the 3' end of a fusion prediction, then the order is ignored and the prediction is
    // rescued in both cases" (source/recover_known_fusions.cpp: swapped match only when transcript_start_ambiguous).
    [Test]
    public void MatchKnownFusions_ReciprocalOnly_StrictlyDirectionalByDefault()
    {
        var known = new Dictionary<string, string>(StringComparer.OrdinalIgnoreCase) { ["ABL1::BCR"] = "reciprocal" };

        var m = OncologyAnalyzer.MatchKnownFusions(MakeCall("BCR", "ABL1"), known);

        Assert.Multiple(() =>
        {
            Assert.That(m.IsKnown, Is.False);
            Assert.That(m.IsReciprocalMatch, Is.False);
        });
    }

    [Test]
    public void MatchKnownFusions_ReciprocalOnly_AmbiguousOrientation_MatchesAndFlagsReciprocal()
    {
        var known = new Dictionary<string, string>(StringComparer.OrdinalIgnoreCase) { ["ABL1::BCR"] = "reciprocal" };

        var m = OncologyAnalyzer.MatchKnownFusions(MakeCall("BCR", "ABL1"), known, orientationAmbiguous: true);

        Assert.Multiple(() =>
        {
            Assert.That(m.IsKnown, Is.True);
            Assert.That(m.IsReciprocalMatch, Is.True);
            Assert.That(m.Annotation, Is.EqualTo("reciprocal"));
            Assert.That(m.Designation, Is.EqualTo("BCR::ABL1"), "The designation stays that of the queried orientation.");
        });
    }

    [Test]
    public void MatchKnownFusions_AmbiguousOrientation_DirectKeyWinsOverReciprocal()
    {
        var known = new Dictionary<string, string> { ["BCR::ABL1"] = "direct", ["ABL1::BCR"] = "reciprocal" };

        var m = OncologyAnalyzer.MatchKnownFusions(MakeCall("BCR", "ABL1"), known, orientationAmbiguous: true);

        Assert.Multiple(() =>
        {
            Assert.That(m.Annotation, Is.EqualTo("direct"));
            Assert.That(m.IsReciprocalMatch, Is.False);
        });
    }

    #endregion
}
