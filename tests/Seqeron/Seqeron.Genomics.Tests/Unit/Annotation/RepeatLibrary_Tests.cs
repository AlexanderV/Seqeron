// ANNOT-REPEATLIB-001 — repeat-library parser and library-based repeat annotation
// Evidence: docs/Evidence/ANNOT-REPEATLIB-001-Evidence.md
// TestSpec: tests/TestSpecs/ANNOT-REPEATLIB-001.md
// Sources: Dfam release files + userman.txt (https://www.dfam.org/releases/current/); RepeatMasker 4.x search recipes;
//          phrap/cross_match documentation (-masklevel); Smith & Waterman 1981 / Gotoh 1982 (canonical aligner).

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using System;
using System.IO;
using System.IO.Compression;
using System.Linq;
using Seqeron.Genomics.Annotation;
using Seqeron.Genomics.Core;
using Seqeron.Genomics.Infrastructure;

[TestFixture]
public class RepeatLibrary_Tests
{
    // Hand-made random consensuses (System.Random seeds 11, 22, 33, uniform ACGT): reproducible fixture.
    private static string Random(int seed, int length)
    {
        var r = new System.Random(seed);
        return new string(Enumerable.Range(0, length).Select(_ => "ACGT"[r.Next(4)]).ToArray());
    }

    private static readonly string FamA = Random(11, 150);
    private static readonly string FamB = Random(22, 120);
    private static readonly string FamC = Random(33, 100);

    private static string Wrap(string s) => string.Join("\n", Enumerable.Range(0, (s.Length + 59) / 60).Select(i => s.Substring(i * 60, Math.Min(60, s.Length - i * 60))));

    private static string FastaLib =>
        $">FamA#SINE/Alu @Homo_sapiens [S:35,85]\n{Wrap(FamA)}\n" +
        $">FamB#LINE/L1 @Eutheria [S:55]\n{Wrap(FamB)}\n" +
        $">FamC#Unknown\n{Wrap(FamC.ToLowerInvariant())}\n";

    private static IReadOnlyList<RepeatConsensus> Lib() => RepeatLibrary.Parse(new StringReader(FastaLib));

    #region Parser — RepeatMasker FASTA

    [Test]
    public void ParseFasta_HeaderFields_NameClassFamilySpecies()
    {
        var lib = Lib();
        Assert.Multiple(() =>
        {
            Assert.That(lib.Select(c => c.Name), Is.EqualTo(new[] { "FamA", "FamB", "FamC" }));
            Assert.That(lib[0].RepeatClass, Is.EqualTo("SINE"));
            Assert.That(lib[0].Family, Is.EqualTo("Alu"));
            Assert.That(lib[0].Label, Is.EqualTo("SINE/Alu"));
            Assert.That(lib[0].Species, Is.EqualTo("Homo_sapiens"));
            Assert.That(lib[0].Sequence, Is.EqualTo(FamA));
            Assert.That(lib[1].Species, Is.EqualTo("Eutheria"));
            Assert.That(lib[2].RepeatClass, Is.EqualTo("Unknown"));
            Assert.That(lib[2].Family, Is.Null);
            Assert.That(lib[2].Species, Is.Null);
            Assert.That(lib[2].Sequence, Is.EqualTo(FamC), "sequence is upper-cased and multi-line records are joined");
        });
    }

    [Test]
    public void ParseFasta_NoHash_ClassIsUnknown_AndNoSpeciesTail()
    {
        var lib = RepeatLibrary.Parse(new StringReader(">Plain extra words\nACGTACGT\n"));
        Assert.Multiple(() =>
        {
            Assert.That(lib.Single().Name, Is.EqualTo("Plain"));
            Assert.That(lib.Single().Label, Is.EqualTo("Unknown"));
        });
    }

    [Test]
    public void ParseFasta_NestedFamily_SplitsAtFirstSlash()
    {
        var lib = RepeatLibrary.Parse(new StringReader(">X#DNA/TcMar-Tigger @Mammalia [S:25]\nACGT\n"));
        Assert.Multiple(() =>
        {
            Assert.That(lib.Single().RepeatClass, Is.EqualTo("DNA"));
            Assert.That(lib.Single().Family, Is.EqualTo("TcMar-Tigger"));
        });
    }

    [Test]
    public void ParseFasta_RecordWithoutSequence_Throws() =>
        Assert.Throws<FormatException>(() => RepeatLibrary.Parse(new StringReader(">A#LTR\n>B#LTR\nACGT\n")));

    [Test]
    public void Parse_EmptyInput_ReturnsEmpty() =>
        Assert.That(RepeatLibrary.Parse(new StringReader("\n  \n")), Is.Empty);

    [Test]
    public void Parse_UnknownFormat_Throws() =>
        Assert.Throws<FormatException>(() => RepeatLibrary.Parse(new StringReader("this is not a library\nACGT\n")));

    #endregion

    #region Parser — Dfam EMBL

    private const string Embl =
        "CC   Dfam - A database of transposable element (TE) sequence alignments and HMMs\n" +
        "CC   Release: Dfam_4.0\n" +
        "CC   \n" +
        "ID   DF000000001; SV 4; linear; DNA; STD; UNC; 20 BP.\n" +
        "NM   MIR\n" +
        "XX\n" +
        "AC   DF000000001;\n" +
        "XX\n" +
        "KW   SINE/MIR.\n" +
        "OS   Mammalia\n" +
        "OC   cellular organisms; Eukaryota.\n" +
        "CC   RepeatMasker Annotations:\n" +
        "CC        Type: SINE\n" +
        "CC        SubType: MIR\n" +
        "XX\n" +
        "SQ   Sequence 20 BP; 6 A; 5 C; 5 G; 4 T; 0 other;\n" +
        "     acagtatagc atagtggtta                                             20\n" +
        "//\n" +
        "ID   DF000000002; SV 1; linear; DNA; STD; UNC; 8 BP.\n" +
        "NM   NoKw\n" +
        "AC   DF000000002;\n" +
        "CC        Type: LTR\n" +
        "CC        SubType: ERV1\n" +
        "SQ   Sequence 8 BP; 2 A; 2 C; 2 G; 2 T; 0 other;\n" +
        "     ACGTACGT                                                           8\n" +
        "//\n";

    [Test]
    public void ParseEmbl_NameAccessionKeywordSpeciesSequence()
    {
        var lib = RepeatLibrary.Parse(new StringReader(Embl));
        Assert.Multiple(() =>
        {
            Assert.That(lib, Has.Count.EqualTo(2));
            Assert.That(lib[0].Name, Is.EqualTo("MIR"));
            Assert.That(lib[0].Accession, Is.EqualTo("DF000000001"));
            Assert.That(lib[0].RepeatClass, Is.EqualTo("SINE"));
            Assert.That(lib[0].Family, Is.EqualTo("MIR"));
            Assert.That(lib[0].Species, Is.EqualTo("Mammalia"));
            Assert.That(lib[0].Sequence, Is.EqualTo("ACAGTATAGCATAGTGGTTA"), "digits and blanks of the SQ block are dropped");
            Assert.That(lib[1].Label, Is.EqualTo("LTR/ERV1"), "without KW the RepeatMasker Type/SubType comment is used");
        });
    }

    [Test]
    public void ParseEmbl_RecordWithoutSequence_Throws() =>
        Assert.Throws<FormatException>(() => RepeatLibrary.Parse(new StringReader("ID   DF1; SV 1;\nNM   X\nKW   LTR.\n//\n")));

    #endregion

    #region Load (file, gzip, validation)

    [Test]
    public void Load_PlainAndGzip_GiveSameLibrary()
    {
        string dir = Path.Combine(Path.GetTempPath(), "repeatlib-" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(dir);
        try
        {
            string plain = Path.Combine(dir, "lib.fa");
            File.WriteAllText(plain, FastaLib);
            string gz = Path.Combine(dir, "lib.bin"); // extension is irrelevant: gzip is detected by magic bytes
            using (var fs = File.Create(gz))
            using (var z = new GZipStream(fs, CompressionLevel.Fastest))
            using (var w = new StreamWriter(z)) w.Write(FastaLib);
            string emblGz = Path.Combine(dir, "d.embl.gz");
            using (var fs = File.Create(emblGz))
            using (var z = new GZipStream(fs, CompressionLevel.Fastest))
            using (var w = new StreamWriter(z)) w.Write(Embl);

            Assert.Multiple(() =>
            {
                Assert.That(RepeatLibrary.Load(plain), Is.EqualTo(RepeatLibrary.Load(gz)).Using<RepeatConsensus>((a, b) => a == b));
                Assert.That(RepeatLibrary.Load(plain), Has.Count.EqualTo(3));
                Assert.That(RepeatLibrary.Load(emblGz), Has.Count.EqualTo(2));
            });
        }
        finally { Directory.Delete(dir, true); }
    }

    [Test]
    public void Load_MissingFile_Throws() =>
        Assert.Throws<FileNotFoundException>(() => RepeatLibrary.Load(Path.Combine(Path.GetTempPath(), "no-such-library.lib")));

    [Test]
    public void Load_EmptyPath_Throws() => Assert.Throws<ArgumentException>(() => RepeatLibrary.Load(""));

    #endregion

    #region Annotation

    private static string Background(int seed, int length) => Random(seed, length);

    // 2 kb random background with the given insert placed at `at`.
    private static string Plant(string insert, int at, int seed = 101)
    {
        string bg = Background(seed, 800);
        return bg[..at] + insert + bg[at..];
    }

    [Test]
    public void AnnotateRepeats_ExactForwardCopy_ReportsExactCoordinatesScoreAndIdentity()
    {
        string seq = Plant(FamA, 300);
        var hits = RepeatLibraryAnnotator.AnnotateRepeats(seq, Lib());
        var hit = hits.Single();
        Assert.Multiple(() =>
        {
            Assert.That(hit.Name, Is.EqualTo("FamA"));
            Assert.That(hit.Label, Is.EqualTo("SINE/Alu"));
            Assert.That(hit.Strand, Is.EqualTo('+'));
            Assert.That((hit.Start, hit.End), Is.EqualTo((300, 450)));
            Assert.That((hit.LibraryStart, hit.LibraryEnd, hit.LibraryLength), Is.EqualTo((0, 150, 150)));
            Assert.That(hit.Score, Is.EqualTo(150 * 9), "Match +9 over a gap-free perfect copy");
            Assert.That(hit.PercentIdentity, Is.EqualTo(100.0));
        });
    }

    [Test]
    public void AnnotateRepeats_ReverseComplementFragment_ReportsMinusStrandAndConsensusCoordinates()
    {
        string fragment = FamB.Substring(20, 90); // consensus positions 20..109
        string seq = Plant(DnaSequence.GetReverseComplementString(fragment), 250);
        var hit = RepeatLibraryAnnotator.AnnotateRepeats(seq, Lib()).Single();
        Assert.Multiple(() =>
        {
            Assert.That(hit.Name, Is.EqualTo("FamB"));
            Assert.That(hit.Strand, Is.EqualTo('-'));
            Assert.That((hit.Start, hit.End), Is.EqualTo((250, 340)));
            Assert.That((hit.LibraryStart, hit.LibraryEnd), Is.EqualTo((20, 110)), "coordinates are on the consensus as written");
            Assert.That(hit.Score, Is.EqualTo(90 * 9));
        });
    }

    [Test]
    public void AnnotateRepeats_DivergedCopyWithSubstitutionsAndIndel_StillFound_IdentityBelow100()
    {
        char[] c = FamA.ToCharArray();
        foreach (int p in new[] { 10, 33, 58, 80, 104, 127 }) c[p] = c[p] == 'A' ? 'C' : 'A';
        string mutated = new string(c).Remove(70, 2); // 6 substitutions + a 2-bp deletion
        var hit = RepeatLibraryAnnotator.AnnotateRepeats(Plant(mutated, 400), Lib()).Single();
        Assert.Multiple(() =>
        {
            Assert.That(hit.Name, Is.EqualTo("FamA"));
            Assert.That(hit.Strand, Is.EqualTo('+'));
            Assert.That(hit.Start, Is.InRange(399, 401));
            Assert.That(hit.PercentIdentity, Is.InRange(90.0, 97.0));
            Assert.That(hit.Score, Is.GreaterThanOrEqualTo(225));
        });
    }

    [Test]
    public void AnnotateRepeats_TwoCopiesOnOppositeStrands_BothReported_OrderedByStart()
    {
        string bg = Background(5, 900);
        string seq = bg[..100] + FamA + bg[100..500] + DnaSequence.GetReverseComplementString(FamA) + bg[500..];
        var hits = RepeatLibraryAnnotator.AnnotateRepeats(seq, Lib());
        Assert.Multiple(() =>
        {
            Assert.That(hits.Select(h => h.Strand), Is.EqualTo(new[] { '+', '-' }));
            Assert.That(hits.Select(h => h.Start), Is.EqualTo(new[] { 100, 650 }));
            Assert.That(hits.All(h => h.Name == "FamA"));
        });
    }

    [Test]
    public void AnnotateRepeats_RandomSequence_NoHits() =>
        Assert.That(RepeatLibraryAnnotator.AnnotateRepeats(Background(77, 5000), Lib()), Is.Empty);

    [Test]
    public void AnnotateRepeats_MinScoreAboveBestScore_NoHits()
    {
        var opts = new RepeatAnnotationOptions { MinScore = 150 * 9 + 1 };
        Assert.That(RepeatLibraryAnnotator.AnnotateRepeats(Plant(FamA, 300), Lib(), opts), Is.Empty);
    }

    [Test]
    public void AnnotateRepeats_LowerCaseSequence_SameResult()
    {
        string seq = Plant(FamA, 300);
        Assert.That(RepeatLibraryAnnotator.AnnotateRepeats(seq.ToLowerInvariant(), Lib()),
            Is.EqualTo(RepeatLibraryAnnotator.AnnotateRepeats(seq, Lib())));
    }

    [Test]
    public void AnnotateRepeats_NestedConsensus_MaskLevelResolvesOverlap()
    {
        // "Sub" is the first 100 bp of FamA: a perfect copy of FamA matches both, FamA (higher score) wins at masklevel 80.
        var lib = new[]
        {
            new RepeatConsensus("FamA", "SINE", "Alu", null, null, FamA),
            new RepeatConsensus("Sub", "SINE", "Alu", null, null, FamA[..100]),
        };
        string seq = Plant(FamA, 300);
        var best = RepeatLibraryAnnotator.AnnotateRepeats(seq, lib);
        var all = RepeatLibraryAnnotator.AnnotateRepeats(seq, lib, new RepeatAnnotationOptions { MaskLevel = 101 });
        var single = RepeatLibraryAnnotator.AnnotateRepeats(seq, lib, new RepeatAnnotationOptions { MaskLevel = 0 });
        Assert.Multiple(() =>
        {
            Assert.That(best.Select(h => h.Name), Is.EqualTo(new[] { "FamA" }));
            Assert.That(all.Select(h => h.Name).OrderBy(n => n), Is.EqualTo(new[] { "FamA", "Sub" }));
            Assert.That(single.Select(h => h.Name), Is.EqualTo(new[] { "FamA" }));
        });
    }

    [Test]
    public void AnnotateRepeats_FromPath_EqualsFromLibrary()
    {
        string file = Path.Combine(Path.GetTempPath(), "repeatlib-" + Guid.NewGuid().ToString("N") + ".lib");
        File.WriteAllText(file, FastaLib);
        try
        {
            string seq = Plant(FamC, 200);
            var viaPath = RepeatLibraryAnnotator.AnnotateRepeats(seq, file);
            Assert.That(viaPath, Is.EqualTo(RepeatLibraryAnnotator.AnnotateRepeats(seq, Lib())));
            Assert.That(viaPath.Single().Name, Is.EqualTo("FamC"));
        }
        finally { File.Delete(file); }
    }

    [Test]
    public void AnnotateRepeats_EmptyInputs_ReturnEmpty()
    {
        Assert.Multiple(() =>
        {
            Assert.That(RepeatLibraryAnnotator.AnnotateRepeats("", Lib()), Is.Empty);
            Assert.That(RepeatLibraryAnnotator.AnnotateRepeats("ACGT", Array.Empty<RepeatConsensus>()), Is.Empty);
        });
    }

    [Test]
    public void AnnotateRepeats_InvalidArguments_Throw()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => RepeatLibraryAnnotator.AnnotateRepeats(null!, Lib()));
            Assert.Throws<ArgumentNullException>(() => RepeatLibraryAnnotator.AnnotateRepeats("ACGT", (IReadOnlyList<RepeatConsensus>)null!));
            Assert.Throws<ArgumentOutOfRangeException>(() => RepeatLibraryAnnotator.AnnotateRepeats("ACGT", Lib(), new RepeatAnnotationOptions { MinScore = 0 }));
            Assert.Throws<ArgumentOutOfRangeException>(() => RepeatLibraryAnnotator.AnnotateRepeats("ACGT", Lib(), new RepeatAnnotationOptions { SeedLength = 13 }));
            Assert.Throws<ArgumentOutOfRangeException>(() => RepeatLibraryAnnotator.AnnotateRepeats("ACGT", Lib(), new RepeatAnnotationOptions { MaskLevel = 102 }));
            Assert.Throws<ArgumentOutOfRangeException>(() => RepeatLibraryAnnotator.AnnotateRepeats("ACGT", Lib(), new RepeatAnnotationOptions { MinSeedHits = 0 }));
        });
    }

    [Test]
    public void AnnotateRepeats_LongConsensusAboveCellCap_IsAlignedInSlices()
    {
        string longCons = Random(909, 3000);
        var lib = new[] { new RepeatConsensus("Long", "LINE", "L1", null, null, longCons) };
        string seq = Background(3, 300) + longCons + Background(4, 300);
        var hits = RepeatLibraryAnnotator.AnnotateRepeats(seq, lib,
            new RepeatAnnotationOptions { MaxAlignmentCells = 1_000_000, SliceLength = 1000 });
        Assert.Multiple(() =>
        {
            Assert.That(hits, Has.Count.GreaterThan(1), "each slice is its own hit");
            Assert.That(hits.Sum(h => h.End - h.Start), Is.GreaterThanOrEqualTo(2800));
            Assert.That(hits.All(h => h.PercentIdentity == 100.0 && h.Strand == '+'));
        });
    }

    #endregion
}
