// MRNA-ASSEMBLE-001 - Differential tests of Assemble against the independent oracle corpus (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-ASSEMBLE-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-ASSEMBLE-001.md
// Oracle:   tools/review/oracles/B32/mrna_assemble_oracle.py (Python / Biopython 1.89 re-assembly from the Evidence rules R1-R9; imports no Seqeron code)
//           -> TestData/MrnaAssemble/mrna_assemble_oracle.jsonl.gz
// Source: WHO INN 11889; GenBank PP544446.1; UniProt P06725 / P03485 / P00750; Nature 2026 Methods (doi:10.1038/s41586-025-10004-2);
//         Biopython 1.89 Bio.Restriction (site search, both strands, linear). https://pypi.org/project/biopython/1.89/

using System.Security.Cryptography;
using System.Text;
using static Seqeron.Genomics.Tests.Unit.Annotation.MrnaConstructAssembler_OracleRows;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
public class MrnaConstructAssembler_Oracle_Tests
{
    private static string Sha256Hex(string s) => Convert.ToHexString(SHA256.HashData(Encoding.ASCII.GetBytes(s))).ToLowerInvariant();

    // R3 / R5 - every worked example: transcript, CDS, offsets, hashes and counts equal the oracle row.
    [TestCase(W1)]
    [TestCase(W2)]
    [TestCase(W3)]
    [TestCase(W4)]
    [TestCase(Wb)]
    public void Assemble_SuppliedWorkedExample_EqualsTheOracleRow(string name)
    {
        var row = Worked(name);
        var c = AssembleSupplied(name);
        var off = row.GetProperty("offsets");
        Assert.Multiple(() =>
        {
            Assert.That(c.Leader, Is.EqualTo(Str(row, "leader")), $"{name}: oracle leader (R3)");
            Assert.That(c.TranscriptDna, Is.EqualTo(Str(row, "transcriptDna")), $"{name}: oracle transcript");
            Assert.That(c.TranscriptDna, Has.Length.EqualTo(row.GetProperty("transcriptLength").GetInt32()), $"{name}: oracle transcript length");
            Assert.That(Sha256Hex(c.Cds), Is.EqualTo(Str(row, "sha256Cds")), $"{name}: SHA-256 of the CDS");
            Assert.That(Sha256Hex(c.TranscriptDna), Is.EqualTo(Str(row, "sha256Transcript")), $"{name}: SHA-256 of the transcript");
            Assert.That(Tup(c.Layout.Leader), Is.EqualTo(Rng(off, "leader")), $"{name}: leader span");
            Assert.That(Tup(c.Layout.FivePrimeUtr), Is.EqualTo(Rng(off, "utr5")), $"{name}: 5'UTR span");
            Assert.That(Tup(c.Layout.Cds), Is.EqualTo(Rng(off, "cds")), $"{name}: CDS span");
            Assert.That(Tup(c.Layout.ThreePrimeUtr), Is.EqualTo(Rng(off, "utr3")), $"{name}: 3'UTR span");
            Assert.That(Tup(c.Layout.PolyA), Is.EqualTo(Rng(off, "polyA")), $"{name}: poly(A) span");
            Assert.That(c.Template, Is.EqualTo(Str(row, "template")), $"{name}: oracle template");
            Assert.That(c.Immunostim.Uridines.Uridines, Is.EqualTo(row.GetProperty("uridinesInTranscript").GetInt32()), $"{name}: oracle uridine count");
            Assert.That(c.FivePrimeUtr.UpstreamAugs, Has.Count.EqualTo(row.GetProperty("upstreamAtgInLeaderAndUtr5").GetInt32()), $"{name}: oracle upstream ATG count");
            Assert.That(c.EpitopeSpans.Select(Tup), Is.EqualTo(Spans(row, "epitopeSpansInProtein")), $"{name}: epitope spans");
            Assert.That(c.LinkerSpans.Select(Tup), Is.EqualTo(Spans(row, "linkerSpansInProtein")), $"{name}: linker spans");
        });
    }

    // INV-7 / R8 - for every enzyme of the oracle panel: the number of site issues of a supplied construct equals the Biopython site count of the insert
    // (site issues are Errors because a supplied CDS and the fixed elements cannot be recoded, R8).
    [TestCase(W1)]
    [TestCase(W4)]
    [TestCase(Wb)]
    public void Assemble_ForbiddenEnzymePanel_IssueCountEqualsBiopythonSiteCount(string name)
    {
        var row = Worked(name);
        var counts = row.GetProperty("enzymeCountsInsert");
        foreach (var prop in counts.EnumerateObject())
        {
            var o = SuppliedOptions(row) with { ForbiddenEnzymes = [prop.Name] };
            var c = MrnaConstructAssembler.Assemble(Strs(row, "epitopes"), o);
            int issues = c.Issues.Count(i => i.Code == "SITE_IN_FIXED_ELEMENT");
            Assert.That(issues, Is.EqualTo(prop.Value.GetInt32()), $"{name}/{prop.Name}: oracle enzymeCountsInsert (Bio.Restriction, both strands, linear)");
            Assert.That(c.IsValid, Is.EqualTo(prop.Value.GetInt32() == 0), $"{name}/{prop.Name}: INV-13");
        }
    }

    // R6 - the template has exactly the oracle enzyme counts for the linearisation enzymes: one site of BspQI and SapI (the terminal one).
    [TestCase(W1)]
    [TestCase(W2)]
    [TestCase(Wb)]
    public void Assemble_Template_HasExactlyOneBspQiAndSapiSite(string name)
    {
        var row = Worked(name);
        var counts = row.GetProperty("enzymeCountsTemplate");
        var c = AssembleSupplied(name);
        Assert.Multiple(() =>
        {
            Assert.That(counts.GetProperty("BspQI").GetInt32(), Is.EqualTo(1), $"{name}: oracle");
            Assert.That(counts.GetProperty("SapI").GetInt32(), Is.EqualTo(1), $"{name}: oracle");
            Assert.That(Count(c.Template, "GCTCTTC") + Count(c.Template, "GAAGAGC"), Is.EqualTo(1), $"{name}: hand count of the 7-mer on both strands");
            Assert.That(c.Template, Does.EndWith("GAAGAGC"), $"{name}: the reverse complement of the site closes the template");
        });
    }

    // Corpus facts the TestSpec quotes: type IIS recognition data of Bio.Restriction 1.89 (BspQI / SapI GCTCTTC, ovhg -3).
    [Test]
    public void OracleEnzymeRow_RecordsBspQiAndSapiGeometry()
    {
        var row = OfKind("enzyme_sites").Single();
        var enz = row.GetProperty("enzymes");
        Assert.Multiple(() =>
        {
            Assert.That(row.GetProperty("biopython").GetString(), Does.StartWith("1.89"), "S6: Biopython version");
            Assert.That(enz.GetProperty("BspQI").GetProperty("site").GetString(), Is.EqualTo("GCTCTTC"), "S6 pt 4");
            Assert.That(enz.GetProperty("SapI").GetProperty("site").GetString(), Is.EqualTo("GCTCTTC"), "S6 pt 4");
            Assert.That(enz.GetProperty("BspQI").GetProperty("ovhg").GetInt32(), Is.EqualTo(-3), "S6 pt 4");
            Assert.That(enz.GetProperty("EcoRI").GetProperty("site").GetString(), Is.EqualTo("GAATTC"), "EcoRI recognition");
        });
    }
}
