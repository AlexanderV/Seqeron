using System.IO.Compression;
using System.Reflection;
using System.Text.Json;
using Seqeron.Genomics.Chromosome;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-COMPARE-001 (B10 R4-WP6, A21-27b / A21-28): QUAST mismatch / indel counts from the nucmer delta (master <c>analyze_coverage</c> over cs strings,
/// local-misassembly stretches, <c>exclude_internal_overlaps</c> with cs shifting), per-100-kbp rates, N's per 100 kbp, <c>--large</c>
/// (possible transposable elements), <c>--fragmented</c>, <c>--sv-bed</c>, <c>-g</c> feature coverage and the misassembly GFF3.
/// Oracle rows: tools/review/oracles/B10/quast_misassembly_oracle.py <c>genwp6</c> (independent Python port; TestData/Assembly/quast_wp6_oracle.jsonl.gz:
/// 160 cases per kind snps / large / frag / sv / feat, real sequences and planted deltas).
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_QuastEdits_Tests
{
    private static List<JsonElement> Rows()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("quast_wp6_oracle.jsonl.gz", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(new GZipStream(stream, CompressionMode.Decompress));
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0)
                rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static QuastOptions Options(JsonElement o, JsonElement extra, string kind)
    {
        bool B(string k) => o.TryGetProperty(k, out var v) && v.GetBoolean();
        int I(string k, int d) => o.TryGetProperty(k, out var v) ? v.GetInt32() : d;
        var opt = new QuastOptions
        {
            CircularReference = B("cyclic"), StrictNA = B("strict_na"), ExtensiveMisassemblySize = I("ext", 1000), LocalMisassemblySize = I("local", 200),
            ScaffoldGapMaxSize = I("scaffold", 10000), MinAlignment = I("min_alignment", 65),
            AmbiguityUsage = Enum.Parse<QuastAmbiguityUsage>(o.GetProperty("ambiguity_usage").GetString()!, true),
            LargeGenome = B("large"), FragmentedReference = B("fragmented"), FragmentedMaxIndent = I("frag_indent", 200),
            MinContig = I("min_contig", 0), FeatureMinOverlap = I("min_gene_overlap", 100),
        };
        if (extra.TryGetProperty("sv_bed", out var sv))
            opt = opt with { StructuralVariations = ParseStructuralVariationsBed(sv.GetString()!) };
        if (extra.TryGetProperty("features_gff", out var gff))
            opt = opt with { Features = ParseQuastFeatures(gff.GetString()!, extra.GetProperty("feature_type").GetString()!, QuastFeatureFormat.Gff) };
        return opt;
    }

    [Test]
    public void OracleCases_EqualPythonPort_AllKinds()
    {
        var kinds = new Dictionary<string, int>();
        long mism = 0, indels = 0, mge = 0, matched = 0, fragmented = 0, full = 0, partial = 0, events = 0;
        foreach (var c in Rows())
        {
            string kind = c.GetProperty("kind").GetString()!;
            kinds[kind] = kinds.GetValueOrDefault(kind) + 1;
            var reference = c.GetProperty("refs").EnumerateObject().Select(p => (p.Name, p.Value.GetString()!)).ToList();
            var assembly = c.GetProperty("contigs").EnumerateObject().Select(p => (p.Name, p.Value.GetString()!)).ToList();
            var aligns = c.GetProperty("aligns").EnumerateArray().Select(a => new ReferenceAlignment(
                a.GetProperty("ref").GetString()!, a.GetProperty("contig").GetString()!, a.GetProperty("s1").GetInt32(), a.GetProperty("e1").GetInt32(),
                a.GetProperty("s2").GetInt32(), a.GetProperty("e2").GetInt32(), a.GetProperty("idy").GetDouble(),
                a.GetProperty("delta").EnumerateArray().Select(d => d.GetInt32()).ToList())).ToList();
            var options = Options(c.GetProperty("opts"), c.GetProperty("extra"), kind);
            var e = c.GetProperty("expected");
            var r = AnalyzeReferenceAlignments(reference, assembly, aligns, options);
            string ctx = $"{kind} case {kinds[kind]}";

            Assert.That((r.Relocations, r.Translocations, r.Inversions, r.LocalMisassemblies, r.ScaffoldGapsExtensive, r.ScaffoldGapsLocal,
                r.ScaffoldRelocations, r.ScaffoldTranslocations, r.ScaffoldInversions, r.MisassembledContigs, r.MisassembledContigsLength, r.MisassemblyInternalOverlap),
                Is.EqualTo((e.GetProperty("reloc").GetInt32(), e.GetProperty("trans").GetInt32(), e.GetProperty("inv").GetInt32(), e.GetProperty("local").GetInt32(),
                    e.GetProperty("scf_ext").GetInt32(), e.GetProperty("scf_loc").GetInt32(), e.GetProperty("scf_reloc").GetInt32(), e.GetProperty("scf_trans").GetInt32(),
                    e.GetProperty("scf_inv").GetInt32(), e.GetProperty("mis_contigs").GetInt32(), e.GetProperty("mis_bases").GetInt64(), e.GetProperty("mio").GetInt64())), ctx);
            Assert.That((r.UnalignedContigs, r.PartiallyUnalignedContigs, r.UnalignedBases, r.AmbiguousContigs, r.AlignedAssemblyBases, r.AlignedReferenceBases, r.GenomeSize,
                r.NA50, r.LA50, r.NGA50, r.LGA50),
                Is.EqualTo((e.GetProperty("unaligned").GetInt32(), e.GetProperty("part").GetInt32(), e.GetProperty("part_bases").GetInt64() + e.GetProperty("full_bases").GetInt64(),
                    e.GetProperty("amb").GetInt32(), e.GetProperty("aligned_assembly_bases").GetInt64(), e.GetProperty("aligned_ref_bases").GetInt64(),
                    e.GetProperty("genome_size").GetInt64(), e.GetProperty("na50").GetInt32(), e.GetProperty("la50").GetInt32(), e.GetProperty("nga50").GetInt32(),
                    e.GetProperty("lga50").GetInt32())), ctx);
            Assert.That(r.AlignedBlockLengths, Is.EqualTo(e.GetProperty("aligned_lengths").EnumerateArray().Select(x => x.GetInt32()).ToList()), ctx);

            Assert.That((r.Mismatches, r.InsertedBases, r.DeletedBases, r.Indels, r.IndelsLength, r.ShortIndels, r.LongIndels, r.EditCountsAvailable, r.UncalledBases),
                Is.EqualTo((e.GetProperty("mismatches").GetInt64(), e.GetProperty("insertions").GetInt64(), e.GetProperty("deletions").GetInt64(), e.GetProperty("indels").GetInt32(),
                    e.GetProperty("indels_length").GetInt64(), e.GetProperty("short_indels").GetInt32(), e.GetProperty("long_indels").GetInt32(),
                    e.GetProperty("edits_available").GetBoolean(), e.GetProperty("uncalled").GetInt64())), ctx);
            Assert.That(r.IndelLengths!.OrderBy(x => x), Is.EqualTo(e.GetProperty("indel_lengths").EnumerateArray().Select(x => x.GetInt32()).OrderBy(x => x)), ctx);
            Assert.That(r.MismatchesPer100Kbp, Is.EqualTo(e.GetProperty("subs_per_100kbp").GetDouble()).Within(1e-9), ctx);
            Assert.That(r.IndelsPer100Kbp, Is.EqualTo(e.GetProperty("indels_per_100kbp").GetDouble()).Within(1e-9), ctx);
            Assert.That(r.NsPer100Kbp, Is.EqualTo(e.GetProperty("ns_per_100kbp").GetDouble()).Within(1e-9), ctx);
            Assert.That((r.FragmentedMisassemblies, r.MatchedStructuralVariations, r.PossibleTransposableElements, r.FeaturesFull, r.FeaturesPartial, r.FeaturesTotal),
                Is.EqualTo((e.GetProperty("fragmented").GetInt32(), e.GetProperty("matched_sv").GetInt32(), e.GetProperty("mge").GetInt32(),
                    e.GetProperty("features_full").GetInt32(), e.GetProperty("features_partial").GetInt32(), e.GetProperty("features_total").GetInt32())), ctx);
            Assert.That(r.MisassembliesGff, Is.EqualTo(e.GetProperty("gff").GetString()), ctx);
            mism += r.Mismatches; indels += r.Indels; mge += r.PossibleTransposableElements; matched += r.MatchedStructuralVariations;
            fragmented += r.FragmentedMisassemblies; full += r.FeaturesFull; partial += r.FeaturesPartial; events += r.MisassemblyEvents!.Count;
        }
        Assert.That(kinds.Values, Has.All.GreaterThanOrEqualTo(150));
        Assert.That(kinds.Keys, Is.EquivalentTo(new[] { "snps", "large", "frag", "sv", "feat" }));
        Assert.That((mism > 5000, indels > 5000, mge > 20, matched > 50, fragmented > 0, full > 20, partial > 100, events > 100), Is.EqualTo((true, true, true, true, true, true, true, true)));
    }

    private static string Dna(int seed, int n)
    {
        var rng = new Random(seed);
        return new string(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
    }

    [Test]
    public void SingleAlignment_CountsMismatchInsertionDeletion_FromDelta()
    {
        string r = Dna(1, 600);
        // contig: one substitution at reference 100, reference bases 200-201 deleted, one base inserted after reference 300
        char sub = r[99] == 'A' ? 'C' : 'A';
        string c = r[..99] + sub + r[100..199] + r[201..300] + "T" + r[300..];
        // delta: 200 columns before the deletion pair (positions 1..199 aligned + deletion) -> +200, then +1 (second deleted base), then -(300-201+1)
        var aln = new ReferenceAlignment("r", "c", 1, 600, 1, c.Length, 100.0, new[] { 200, 1, -100 });
        var rep = AnalyzeReferenceAlignments(new[] { ("r", r) }, new[] { ("c", c) }, new[] { aln }, new QuastOptions { CircularReference = false });
        Assert.That((rep.Mismatches, rep.Indels, rep.InsertedBases, rep.DeletedBases, rep.ShortIndels, rep.LongIndels, rep.EditCountsAvailable),
            Is.EqualTo((1L, 2, 1L, 2L, 2, 0, true)));
        Assert.That(rep.IndelLengths!.OrderBy(x => x), Is.EqualTo(new[] { 1, 2 }));
        Assert.That(rep.MismatchesPer100Kbp, Is.EqualTo(1 * 100000.0 / c.Length).Within(1e-9));
        Assert.That(rep.IndelsPer100Kbp, Is.EqualTo(2 * 100000.0 / c.Length).Within(1e-9));
    }

    [Test]
    public void AlignmentWithoutDelta_ContributesNoCounts_AndReportsUnavailable()
    {
        string r = Dna(2, 400);
        var aln = new ReferenceAlignment("r", "c", 1, 400, 1, 400, 100.0);
        var rep = AnalyzeReferenceAlignments(new[] { ("r", r) }, new[] { ("c", r) }, new[] { aln }, new QuastOptions { CircularReference = false });
        Assert.That((rep.Mismatches, rep.Indels, rep.EditCountsAvailable), Is.EqualTo((0L, 0, false)));
    }

    [Test]
    public void LocalMisassemblyStretch_IsCountedAsMismatchesAndIndel_NotAsMisassembly()
    {
        // two alignments with a 3-base contig gap that is a 3-base reference gap (stretch of 3 mismatches) and then a 1-base deletion on the reference
        string r = Dna(3, 1200);
        string c = r[..400] + "AAA" + r[403..800] + r[801..];
        var a1 = new ReferenceAlignment("r", "c", 1, 400, 1, 400, 100.0);
        var a2 = new ReferenceAlignment("r", "c", 404, 800, 404, 800, 100.0);
        var a3 = new ReferenceAlignment("r", "c", 802, 1200, 801, 1199, 100.0);
        var rep = AnalyzeReferenceAlignments(new[] { ("r", r) }, new[] { ("c", c) }, new[] { a1, a2, a3 }, new QuastOptions { CircularReference = false });
        Assert.That((rep.LocalMisassemblies, rep.ExtensiveMisassemblies), Is.EqualTo((0, 0)));
        // stretch between a1 and a2: 3 non-N contig bases, inconsistency 0 -> 3 mismatches; between a2 and a3: inconsistency 1 deletion -> indel of length 1, mismatches max(0, 0-1) = 0
        Assert.That((rep.Mismatches, rep.Indels, rep.DeletedBases, rep.InsertedBases), Is.EqualTo((3L, 1, 1L, 0L)));
    }

    [Test]
    public void LargePreset_HasTheSourcedValues()
    {
        var l = QuastOptions.Large;
        Assert.That((l.ExtensiveMisassemblySize, l.MinAlignment, l.MinContig, l.CircularReference, l.LargeGenome, l.LocalMisassemblySize, l.ScaffoldGapMaxSize, l.UnalignedPartSize),
            Is.EqualTo((7000, 500, 3000, false, true, 200, 10000, 500)));
    }

    [Test]
    public void Fragmented_TranslocationBetweenFragmentEnds_IsNoMisassembly()
    {
        string r0 = Dna(4, 1500), r1 = Dna(5, 1500);
        string c = r0[1100..] + r1[..400];
        var aligns = new[]
        {
            new ReferenceAlignment("r0", "c", 1101, 1500, 1, 400, 100.0),
            new ReferenceAlignment("r1", "c", 1, 400, 401, 800, 100.0),
        };
        var plain = AnalyzeReferenceAlignments(new[] { ("r0", r0), ("r1", r1) }, new[] { ("c", c) }, aligns, new QuastOptions { CircularReference = false });
        var frag = AnalyzeReferenceAlignments(new[] { ("r0", r0), ("r1", r1) }, new[] { ("c", c) }, aligns, new QuastOptions { CircularReference = false, FragmentedReference = true });
        Assert.That((plain.Translocations, frag.Translocations, frag.FragmentedMisassemblies), Is.EqualTo((1, 0, 1)));
        // an indent (600 reference bases behind the alignment) beyond --fragmented-max-indent stays a translocation
        var aligns2 = new[]
        {
            new ReferenceAlignment("r0", "c", 501, 900, 1, 400, 100.0),
            new ReferenceAlignment("r1", "c", 1, 400, 401, 800, 100.0),
        };
        var far = AnalyzeReferenceAlignments(new[] { ("r0", r0), ("r1", r1) }, new[] { ("c", r0[500..900] + r1[..400]) }, aligns2,
            new QuastOptions { CircularReference = false, FragmentedReference = true });
        Assert.That(far.Translocations, Is.EqualTo(1));
    }

    [Test]
    public void StructuralVariationBed_MatchedRelocation_IsNotCounted()
    {
        string r = Dna(6, 6000);
        string c = r[..800] + r[3000..3800];
        var aligns = new[]
        {
            new ReferenceAlignment("r", "c", 1, 800, 1, 800, 100.0),
            new ReferenceAlignment("r", "c", 3001, 3800, 801, 1600, 100.0),
        };
        var asm = new[] { ("c", c) };
        var without = AnalyzeReferenceAlignments(new[] { ("r", r) }, asm, aligns, new QuastOptions { CircularReference = false });
        var bed = "# sv\nr\t780\t800\tr\t3000\t3020\tDEL\n";
        var with = AnalyzeReferenceAlignments(new[] { ("r", r) }, asm, aligns,
            new QuastOptions { CircularReference = false, StructuralVariations = ParseStructuralVariationsBed(bed) });
        Assert.That((without.Relocations, with.Relocations, with.MatchedStructuralVariations), Is.EqualTo((1, 0, 1)));
        Assert.That(ParseStructuralVariationsBed(bed + "r\tx\t1\tr\t2\t3\tINV\nr\t1\t2\tr\t3\t4\tINV\nr\t1\t2\tq\t3\t4\tBND\n").Count, Is.EqualTo(3));
    }

    [Test]
    public void Features_FullAndPartial_AndGffFormat()
    {
        string r = Dna(7, 3000);
        var aligns = new[] { new ReferenceAlignment("r", "c", 101, 1100, 1, 1000, 100.0) };
        string gff = "r\tsrc\tgene\t200\t400\t.\t+\t.\tID=g1\nr\tsrc\tgene\t1000\t1300\t.\t+\t.\tID=g2\nr\tsrc\tCDS\t1050\t1090\t.\t+\t.\tID=g3\nr\tsrc\tgene\t2000\t2500\t.\t-\t.\tID=g4\n";
        var feats = ParseQuastFeatures(gff, "gene");
        Assert.That(feats, Has.Count.EqualTo(3));
        var rep = AnalyzeReferenceAlignments(new[] { ("r", r) }, new[] { ("c", r[100..1100]) }, aligns, new QuastOptions { CircularReference = false, Features = feats, FeatureMinOverlap = 50 });
        // g1 inside the block = complete; g2 overlaps 101 bases (>= 50) = partial; g4 outside = missed
        Assert.That((rep.FeaturesFull, rep.FeaturesPartial, rep.FeaturesTotal, rep.FeaturesCovered), Is.EqualTo((1, 1, 3, 2)));
        Assert.That(ParseQuastFeatures("r\t.\tgene\t5\t9\t.\t+\t.\tID=a", "all").Single(), Is.EqualTo(new QuastFeature("r", 5, 9, "a")));
        Assert.That(ParseQuastFeatures("r g1 30 10", "all").Single(), Is.EqualTo(new QuastFeature("r", 10, 30, "g1")));
        Assert.That(ParseQuastFeatures("r\t30\t10\tx", "all", QuastFeatureFormat.Bed).Single(), Is.EqualTo(new QuastFeature("r", 10, 30, "x")));
    }

    [Test]
    public void MisassemblyGff_Format_MatchesGff3Entry()
    {
        var gff = FormatMisassembliesGff(new[]
        {
            new QuastMisassemblyEvent("NODE_1", "relocation", 778, 789, "inconsistency is -3031228,scaffold gap is present"),
            new QuastMisassemblyEvent("NODE_2", "inversion", 5, 9, ""),
        });
        Assert.That(gff, Is.EqualTo(
            "NODE_1\tQUAST\tpossible_assembly_error\t778\t789\t.\t.\t.\tName=Extensive misassembly;type=relocation;Note=inconsistency is -3031228,scaffold gap is present\n"
            + "NODE_2\tQUAST\tpossible_assembly_error\t5\t9\t.\t.\t.\tName=Extensive misassembly;type=inversion\n"));
    }

    [Test]
    public void MinContig_RemovesShortContigs_BeforeTheAnalysis()
    {
        string r = Dna(8, 2000);
        var aligns = new[] { new ReferenceAlignment("r", "long", 1, 1500, 1, 1500, 100.0), new ReferenceAlignment("r", "short", 1, 200, 1, 200, 100.0) };
        var asm = new[] { ("long", r[..1500]), ("short", r[..200] + "NNNN") };
        var all = AnalyzeReferenceAlignments(new[] { ("r", r) }, asm, aligns, new QuastOptions { CircularReference = false });
        var filtered = AnalyzeReferenceAlignments(new[] { ("r", r) }, asm, aligns, new QuastOptions { CircularReference = false, MinContig = 500 });
        Assert.That((all.AlignedAssemblyBases, filtered.AlignedAssemblyBases, all.UncalledBases, filtered.UncalledBases), Is.EqualTo((1700L, 1500L, 4L, 0L)));
        Assert.That(all.NsPer100Kbp, Is.EqualTo(4 * 100000.0 / 1704).Within(1e-9));
    }

    [Test]
    public void FindReferenceAlignments_PassesTheDelta_SoCountsComeFromTheRealAlignment()
    {
        string r = Dna(9, 3000);
        var chars = r.ToCharArray();
        for (int i = 400; i < 2800; i += 250) chars[i] = chars[i] == 'A' ? 'C' : 'A';
        string c = new(chars);
        var rep = AnalyzeAssemblyAgainstReference(new[] { ("r", r) }, new[] { ("c", c) }, new QuastOptions { CircularReference = false });
        Assert.That(rep.EditCountsAvailable, Is.True);
        Assert.That(rep.Mismatches, Is.EqualTo(10));
        Assert.That(rep.Indels, Is.EqualTo(0));
    }
}
