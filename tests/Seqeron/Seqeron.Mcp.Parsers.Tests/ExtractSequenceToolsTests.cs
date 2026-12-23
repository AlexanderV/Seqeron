// MCP-GAP-001 - GFF and BED feature-sequence extraction as MCP tools (gap item 41):
// gff_extract_sequence, bed_extract_sequence.
// Evidence: docs/Evidence/MCP-GAP-001-Evidence.md (S7, S8, S9; dataset "bedtools getfasta published
//   examples"; corner cases 1-6; DEC-8, DEC-10)
// TestSpec: tests/TestSpecs/MCP-GAP-001.md M23-M29, S5-S7; INV-5, INV-6, INV-7, INV-8
// Source: BED format specification (BEDv1) - https://samtools.github.io/hts-specs/BEDv1.pdf
//   "0-based, half-open coordinate system"; "If chromEnd is equal to chromStart, this indicates a feature
//   between chromStart and the preceding base, such as an insertion."
// Source: GFF3 specification, The Sequence Ontology -
//   https://raw.githubusercontent.com/The-Sequence-Ontology/Specifications/master/gff3.md
//   "The start and end coordinates of the feature are given in positive 1-based integer coordinates ...
//   Start is always less than or equal to end."; "For features that cross the origin of a circular
//   feature ... the requirement for start to be less than or equal to end is satisfied by making
//   end = the position of the end + the length of the landmark feature."; "Column 7: strand ... + for
//   positive strand ... - for minus strand, and . for features that are not stranded. In addition, ?
//   can be used for features whose strandedness is relevant, but unknown."
// Source: bedtools getfasta documentation (reference implementation, published worked examples) -
//   https://raw.githubusercontent.com/arq5x/bedtools2/master/docs/content/tools/getfasta.rst
//   "-s Force strandedness. If the feature occupies the antisense strand, the sequence will be reverse
//   complemented. Default: strand information is ignored."; worked examples on the 45 nt chr1 below:
//   `chr1 5 10` -> AAACC; `chr1 20 25 forward 1 +` -> CGCTA; `chr1 20 25 reverse 1 -` -> TAGCG.
//   (Quinlan & Hall 2010, Bioinformatics 26(6):841-842, DOI:10.1093/bioinformatics/btq033)
//
// Every expected sequence below is either a PUBLISHED OUTPUT of the bedtools documentation or the hand
// computation written out in the Evidence dataset; none was obtained by running the C# code.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using System.ComponentModel;
using System.Reflection;
using NUnit.Framework;
using Seqeron.Genomics.IO;
using Seqeron.Mcp.Parsers.Tools;

namespace Seqeron.Mcp.Parsers.Tests;

/// <summary>
/// Binding tests of <c>gff_extract_sequence</c> and <c>bed_extract_sequence</c>: the two coordinate bases,
/// the strand rule, case and IUPAC preservation, the circular wrap and the clipping contract.
/// </summary>
[TestFixture]
public sealed class ExtractSequenceToolsTests
{
    // bedtools getfasta worked example reference (45 nt): 8 A, 13 C, "GCTACT", 18 G.
    private const string Chr1 = "AAAAAAAACCCCCCCCCCCCCGCTACTGGGGGGGGGGGGGGGGGG";

    #region bed_extract_sequence

    // M23 - the published default example of bedtools getfasta: `chr1 5 10` -> AAACC
    // (0-based half-open [5, 10), BEDv1 "0-based, half-open coordinate system").
    [Test]
    public void M23_PublishedBedtoolsDefaultExample()
    {
        var result = ParsersTools.BedExtractSequence("chr1\t5\t10", Chr1, null);

        Assert.Multiple(() =>
        {
            Assert.That(result.Sequence, Is.EqualTo("AAACC"),
                "published output of bedtools getfasta: \">chr1:5-10\" / \"AAACC\"");
            Assert.That(result.Chrom, Is.EqualTo("chr1"), "the record's chrom is echoed");
            Assert.That(result.ChromStart, Is.EqualTo(5L), "BED coordinates are echoed unchanged");
            Assert.That(result.ChromEnd, Is.EqualTo(10L), "BED coordinates are echoed unchanged");
            Assert.That(result.Length, Is.EqualTo(5), "chromEnd - chromStart = 5");
        });
    }

    // M24 - the published `-s` example, both strands: `chr1 20 25 forward 1 +` -> CGCTA and
    // `chr1 20 25 reverse 1 -` -> TAGCG ("If the feature occupies the antisense strand, the sequence will
    // be reverse complemented").
    [Test]
    public void M24_PublishedBedtoolsForceStrandExample()
    {
        var forward = ParsersTools.BedExtractSequence("chr1\t20\t25\tforward\t1\t+", Chr1, null);
        var reverse = ParsersTools.BedExtractSequence("chr1\t20\t25\treverse\t1\t-", Chr1, null);

        Assert.Multiple(() =>
        {
            Assert.That(forward.Sequence, Is.EqualTo("CGCTA"),
                "published output of bedtools getfasta -s: \">forward\" / \"CGCTA\"");
            Assert.That(reverse.Sequence, Is.EqualTo("TAGCG"),
                "published output of bedtools getfasta -s: \">reverse\" / \"TAGCG\"");
            Assert.That(forward.Strand, Is.EqualTo('+'), "the record's strand is echoed");
            Assert.That(reverse.Strand, Is.EqualTo('-'), "the record's strand is echoed");
        });
    }

    // M28 - a zero-length BED interval yields the empty sequence (BEDv1: "If chromEnd is equal to
    // chromStart, this indicates a feature between chromStart and the preceding base, such as an
    // insertion") - an insertion point, not one base.
    [Test]
    public void M28_ZeroLengthBedInterval_IsTheEmptySequence()
    {
        var result = ParsersTools.BedExtractSequence("chr1\t10\t10", Chr1, null);

        Assert.Multiple(() =>
        {
            Assert.That(result.Sequence, Is.Empty,
                "BEDv1: chromEnd == chromStart is a feature BETWEEN chromStart and the preceding base");
            Assert.That(result.Length, Is.Zero, "a zero-length interval has length 0, not 1");
        });
    }

    // S5 - an interval reaching past the end of the reference is clipped, not an error (the members'
    // clipping contract; BEDv1 requires chromEnd <= chromosome length, so an over-run is caller error that
    // the extractor clips rather than guesses at).
    [Test]
    public void S5_IntervalBeyondTheReference_IsClipped()
    {
        var result = ParsersTools.BedExtractSequence("chr1\t40\t60", Chr1, null);

        Assert.Multiple(() =>
        {
            Assert.That(result.Sequence, Is.EqualTo("GGGGG"),
                "the 45 nt reference ends at index 44, so [40, 60) clips to [40, 45): five trailing G");
            Assert.That(result.Length, Is.EqualTo(5), "the clipped length");
        });
    }

    // S6 - soft-masked and IUPAC bases survive the reverse complement: lower case stays lower case and
    // each ambiguity code is replaced by its IUPAC complement (R<->Y, K<->M, N<->N).
    [Test]
    public void S6_CaseAndIupacCodesSurviveTheReverseComplement()
    {
        const string reference = "acgtNRYKM";
        var result = ParsersTools.BedExtractSequence("chr1\t0\t9\tiupac\t1\t-", reference, null);

        Assert.That(result.Sequence, Is.EqualTo("KMRYNacgt"),
            "reverse of acgtNRYKM is MKYRNtgca; complementing each (M->K, K->M, Y->R, R->Y, N->N, " +
            "t->a, g->c, c->g, a->t) and keeping the case gives KMRYNacgt (bedtools getfasta keeps " +
            "soft-masking; IUPAC complements per NC-IUB 1984)");
    }

    // S7 - an empty reference short-circuits to the empty sequence, not an exception (the members'
    // documented contract; Evidence corner case 5).
    [Test]
    public void S7_EmptyReference_YieldsTheEmptySequence()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ParsersTools.BedExtractSequence("chr1\t5\t10", "", null).Sequence, Is.Empty,
                "the member short-circuits on an empty reference");
            Assert.That(ParsersTools.GffExtractSequence("chr1\t.\texon\t6\t10\t.\t+\t.\tID=a", "", null).Sequence,
                Is.Empty, "the member short-circuits on an empty reference");
        });
    }

    #endregion

    #region gff_extract_sequence

    // M25 / INV-5 - the same genomic interval expressed in GFF3's 1-based closed base yields exactly the
    // published bedtools output: [6, 10] == [5, 10) and [21, 25] == [20, 25).
    [Test]
    public void M25_SameIntervalInGff3Base_YieldsThePublishedSequences()
    {
        var plus = ParsersTools.GffExtractSequence("chr1\t.\texon\t6\t10\t.\t+\t.\tID=a", Chr1, null);
        var minus = ParsersTools.GffExtractSequence("chr1\t.\texon\t21\t25\t.\t-\t.\tID=b", Chr1, null);

        Assert.Multiple(() =>
        {
            Assert.That(plus.Sequence, Is.EqualTo("AAACC"),
                "GFF3 1-based closed [6, 10] is the 0-based half-open [5, 10) of the published BED row");
            Assert.That(minus.Sequence, Is.EqualTo("TAGCG"),
                "GFF3 1-based closed [21, 25] is [20, 25); on the '-' strand the published output is TAGCG");
            Assert.That(plus.SeqId, Is.EqualTo("chr1"), "column 1 is echoed");
            Assert.That(plus.Type, Is.EqualTo("exon"), "column 3 is echoed");
            Assert.That((plus.Start, plus.End), Is.EqualTo((6, 10)),
                "GFF3 coordinates are echoed in GFF3 space, not converted in the result");
            Assert.That(plus.Length, Is.EqualTo(5), "the extracted length");
        });
    }

    // M26 / INV-6 - strand '.' ("not stranded") and '?' ("strandedness is relevant, but unknown") are NOT
    // minus and must never trigger reverse complementation (GFF3 column 7, verbatim).
    [TestCase('.')]
    [TestCase('?')]
    public void M26_UnstrandedAndUnknownStrand_AreNotReverseComplemented(char strand)
    {
        var result = ParsersTools.GffExtractSequence($"chr1\t.\texon\t21\t25\t.\t{strand}\t.\tID=b", Chr1, null);

        Assert.Multiple(() =>
        {
            Assert.That(result.Sequence, Is.EqualTo("CGCTA"),
                $"GFF3 column 7: '{strand}' is not '-', so the forward sequence is returned");
            Assert.That(result.Sequence, Is.Not.EqualTo("TAGCG"),
                $"'{strand}' must never be treated as the minus strand");
            Assert.That(result.Strand, Is.EqualTo(strand), "the record's strand is echoed verbatim");
        });
    }

    // M27 - a feature crossing the origin of a circular landmark wraps (GFF3: "end = the position of the
    // end + the length of the landmark feature"). Hand computation: the landmark is 45 nt; positions 44
    // and 45 are the last two trailing G, and end = 2 + 45 = 47 means "wrap to position 2", i.e. positions
    // 1 and 2 (AA). Without the circular flag the same record is an over-run and clips to GG.
    [Test]
    public void M27_CircularLandmark_WrapsAroundTheOrigin()
    {
        const string line = "chr1\t.\texon\t44\t47\t.\t+\t.\tID=c;Is_circular=true";

        Assert.Multiple(() =>
        {
            Assert.That(ParsersTools.GffExtractSequence(line, Chr1, null, circular: true).Sequence,
                Is.EqualTo("GGAA"),
                "GFF3 circular rule: positions 44, 45 (GG) then the wrapped positions 1, 2 (AA)");
            Assert.That(ParsersTools.GffExtractSequence(line, Chr1, null, circular: false).Sequence,
                Is.EqualTo("GG"),
                "without the circular flag end = 47 is an over-run on a 45 nt landmark and clips to [43, 45)");
            Assert.That(ParsersTools.GffExtractSequence(line, Chr1, null, circular: true).Circular, Is.True,
                "the flag in force is reported, because it changes the meaning of end");
        });
    }

    // M29 / INV-8 - metamorphic strand law: extracting a minus-strand record equals the reverse complement
    // of the same record on the plus strand, for every reference and interval ("If the feature occupies the
    // antisense strand, the sequence will be reverse complemented").
    [Test]
    public void M29_MinusStrandExtractionIsTheReverseComplementOfThePlusStrand()
    {
        // Fixed intervals (no randomness in a unit test): the two published ones plus a span across the
        // GCTACT island, which carries every base of the reference.
        (long Start, long End)[] intervals = { (5, 10), (20, 25), (18, 30) };

        Assert.Multiple(() =>
        {
            foreach (var (start, end) in intervals)
            {
                string plus = ParsersTools.BedExtractSequence($"chr1\t{start}\t{end}\tf\t1\t+", Chr1, null).Sequence;
                string minus = ParsersTools.BedExtractSequence($"chr1\t{start}\t{end}\tr\t1\t-", Chr1, null).Sequence;

                Assert.That(minus, Is.EqualTo(Seqeron.Genomics.Core.SequenceExtensions.ReverseComplementKeepingCase(plus)),
                    $"INV-8 on [{start}, {end}): extract('-') == reverseComplement(extract('+'))");
            }
        });
    }

    #endregion

    #region Binding and schema (M51, M53, M54, M56 for this server's two tools)

    private static readonly string[] GapToolNames = { "gff_extract_sequence", "bed_extract_sequence" };

    private static MethodInfo ToolMethod(string toolName) =>
        typeof(ParsersTools).GetMethods(BindingFlags.Public | BindingFlags.Static)
            .Single(m => m.GetCustomAttribute<ModelContextProtocol.Server.McpServerToolAttribute>()?.Name == toolName);

    // M51 - the gold-standard binding shape of docs/mcp/MCP_STATUS.md.
    [TestCaseSource(nameof(GapToolNames))]
    public void M51_ToolSchemaIsGoldStandard(string toolName)
    {
        var method = ToolMethod(toolName);
        var attribute = method.GetCustomAttribute<ModelContextProtocol.Server.McpServerToolAttribute>()!;

        Assert.Multiple(() =>
        {
            Assert.That(attribute.Name, Is.EqualTo(toolName), "explicit tool name");
            Assert.That(attribute.Title, Is.Not.Null.And.Not.Empty, "non-empty Title");
            Assert.That(attribute.ReadOnly, Is.True, "neither extract tool writes anything");
            Assert.That(method.GetCustomAttribute<DescriptionAttribute>()?.Description,
                Is.Not.Null.And.Not.Empty, "non-empty tool description");
            foreach (var parameter in method.GetParameters())
            {
                Assert.That(parameter.GetCustomAttribute<DescriptionAttribute>()?.Description,
                    Is.Not.Null.And.Not.Empty, $"{toolName}.{parameter.Name} must carry a [Description]");
            }
        });
    }

    // M51 (second half) - bed_extract_sequence's forceStrand default diverges from bedtools, whose
    // documented default is OFF ("Default: strand information is ignored"), because the C# member always
    // honours the strand. The description must say so instead of hiding it.
    [Test]
    public void M51_ForceStrandDefaultDivergenceFromBedtoolsIsStated()
    {
        var parameter = ToolMethod("bed_extract_sequence").GetParameters().Single(p => p.Name == "forceStrand");

        Assert.Multiple(() =>
        {
            Assert.That(parameter.DefaultValue, Is.True,
                "the C# member always reverse-complements a '-' record, so the tool's default is on");
            Assert.That(parameter.GetCustomAttribute<DescriptionAttribute>()!.Description,
                Does.Contain("bedtools").IgnoreCase,
                "the divergence from bedtools getfasta's documented default (-s off) must be stated explicitly");
        });
    }

    // M53 / INV-3 - pure delegation: the tool's sequence equals a direct call to the delegate member on
    // the record the same line parses to.
    [Test]
    public void M53_ResultsEqualADirectCallToTheDelegateMember()
    {
        Assert.That(GffParser.TryParseGff3Line("chr1\t.\texon\t21\t25\t.\t-\t.\tID=b", out var gffRecord), Is.True,
            "the test's own GFF3 line must parse");
        var bedRecord = BedParser.Parse("chr1\t20\t25\treverse\t1\t-").Single();

        Assert.Multiple(() =>
        {
            Assert.That(ParsersTools.GffExtractSequence("chr1\t.\texon\t21\t25\t.\t-\t.\tID=b", Chr1, null).Sequence,
                Is.EqualTo(GffParser.ExtractSequence(gffRecord, Chr1, circular: false)),
                "INV-3: gff_extract_sequence delegates and derives nothing");
            Assert.That(ParsersTools.BedExtractSequence("chr1\t20\t25\treverse\t1\t-", Chr1, null).Sequence,
                Is.EqualTo(BedParser.ExtractSequence(bedRecord, Chr1)),
                "INV-3: bed_extract_sequence delegates and derives nothing");
        });
    }

    // M54 / INV-4 - null, empty and malformed input is refused before delegation.
    [Test]
    public void M54_NullEmptyAndMalformedInputIsRefusedBeforeDelegation()
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => ParsersTools.GffExtractSequence(null!, Chr1, null), Throws.ArgumentNullException);
            Assert.That(() => ParsersTools.BedExtractSequence(null!, Chr1, null), Throws.ArgumentNullException);
            Assert.That(() => ParsersTools.GffExtractSequence("", Chr1, null), Throws.ArgumentException,
                "an empty line is no record");
            Assert.That(() => ParsersTools.BedExtractSequence("", Chr1, null), Throws.ArgumentException,
                "an empty line is no record");
            Assert.That(() => ParsersTools.GffExtractSequence("chr1\t.\texon\t6\t10", Chr1, null),
                Throws.ArgumentException, "GFF3 has exactly nine tab-separated columns");
            Assert.That(() => ParsersTools.BedExtractSequence("chr1\t5", Chr1, null),
                Throws.ArgumentException, "BED has at least three columns");
            Assert.That(() => ParsersTools.GffExtractSequence("chr1\t.\texon\t6\t10\t.\t+\t.\tID=a", null, null),
                Throws.ArgumentException, "neither an inline reference nor a workspace handle was given");
            Assert.That(() => ParsersTools.BedExtractSequence("chr1\t5\t10", Chr1, "ref.fa"),
                Throws.ArgumentException, "an inline reference and a handle are mutually exclusive");
        });
    }

    // S14 / Evidence DEC-10 - the workspace-handle form (MCP-WORKSPACE-001) is the large-input path: the
    // same bytes reached by a root-relative handle give the same result as the inline form, and a handle
    // outside the root is refused by the workspace helper.
    [Test]
    [NonParallelizable]
    public void S14_WorkspaceHandleFormMatchesTheInlineForm()
    {
        string root = Path.Combine(TestContext.CurrentContext.TestDirectory, "mcp-gap-001-parsers-workspace");
        Directory.CreateDirectory(root);
        string previous = Environment.GetEnvironmentVariable("SEQERON_WORKSPACE_ROOT") ?? "";
        try
        {
            File.WriteAllText(Path.Combine(root, "chr1.fa"), ">chr1 test landmark\n" + Chr1 + "\n");
            Environment.SetEnvironmentVariable("SEQERON_WORKSPACE_ROOT", root);

            var viaHandle = ParsersTools.BedExtractSequence("chr1\t5\t10", null, "chr1.fa");
            var viaGffHandle = ParsersTools.GffExtractSequence("chr1\t.\texon\t6\t10\t.\t+\t.\tID=a", null, "chr1.fa");

            Assert.Multiple(() =>
            {
                Assert.That(viaHandle.Sequence, Is.EqualTo("AAACC"),
                    "the handle form reaches the same bytes, so it gives the published output");
                Assert.That(viaGffHandle.Sequence, Is.EqualTo("AAACC"),
                    "the handle form reaches the same bytes, so it gives the published output");
                Assert.That(() => ParsersTools.BedExtractSequence("chr1\t5\t10", null, "../escape.fa"),
                    Throws.ArgumentException,
                    "a handle outside the root is refused by the workspace helper (path containment)");
            });
        }
        finally
        {
            Environment.SetEnvironmentVariable("SEQERON_WORKSPACE_ROOT", previous.Length == 0 ? null : previous);
            Directory.Delete(root, recursive: true);
        }
    }

    // S15 / Evidence DEC-10 - the inline form is capped and the cap is stated, so a genome-sized reference
    // is refused with the handle alternative named rather than loaded into the model's context.
    [Test]
    public void S15_InlineReferenceAboveTheCapIsRefusedAndNamesTheAlternative()
    {
        string tooLong = new('A', ParsersTools.MaxInlineReferenceLength + 1);

        var thrown = Assert.Throws<ArgumentException>(
            () => ParsersTools.BedExtractSequence("chr1\t5\t10", tooLong, null))!;

        Assert.Multiple(() =>
        {
            Assert.That(thrown.Message, Does.Contain(ParsersTools.MaxInlineReferenceLength.ToString()),
                "the message names the cap");
            Assert.That(thrown.Message, Does.Contain("handle").IgnoreCase,
                "the message names the workspace-handle alternative (Evidence DEC-10)");
            Assert.That(ParsersTools.MaxInlineReferenceLength, Is.GreaterThan(0), "the cap is a positive length");
        });
    }

    // M56 / INV-27 - nothing a result carries is an absolute path or an identity; a handle is echoed as the
    // root-relative handle the caller gave.
    [Test]
    public void M56_NoResultFieldLeaksAPathOrAnIdentity()
    {
        var bed = ParsersTools.BedExtractSequence("chr1\t5\t10", Chr1, null);
        var gff = ParsersTools.GffExtractSequence("chr1\t.\texon\t6\t10\t.\t+\t.\tID=a", Chr1, null);

        Assert.Multiple(() =>
        {
            Assert.That(bed.Chrom, Does.Not.Contain("/"), "INV-27: no path-shaped string in a result");
            Assert.That(gff.SeqId, Does.Not.Contain("/"), "INV-27: no path-shaped string in a result");
            Assert.That(gff.SeqId + bed.Chrom, Does.Not.Contain("@"), "INV-27: no e-mail-shaped string");
        });
    }

    #endregion
}

/// <summary>
/// M52 / INV-28 for the two extract tools: <c>docs/mcp/tools/parsers/&lt;tool&gt;.md</c> and
/// <c>.mcp.json</c> exist and agree with the binding.
/// </summary>
[TestFixture]
public sealed class ExtractSequenceToolDocsTests : Seqeron.Mcp.Tests.Contracts.GapToolDocsContractTestsBase
{
    protected override Type ToolsType => typeof(ParsersTools);

    protected override string DocsFolder => "parsers";

    protected override string[] DocumentedGapTools { get; } = { "gff_extract_sequence", "bed_extract_sequence" };
}
