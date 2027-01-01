// ASSEMBLY-DBG-001 P38 - degenerate read input of the SPAdes entry points.
// Reference: the apt spades.py 3.15.5 (-t 1), outcomes printed by tools/review/oracles/B10/spades_invalid_input_oracle.py; kmer_index_builder.hpp ("No kmers were extracted from reads"),
// construction.cpp ("Failed to determine read length for library #N").
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (P38); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md

using Seqeron.Genomics.Alignment;
using Throws = NUnit.Framework.Throws;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SpadesInputValidation_P38_Tests
{
    private const string Read34 = "ACGTACGGTCAACGTTGCAGGACTAGGATCCAGT";

    private static string Random(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    private static string Rc(string x) => new(x.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    private static List<string> Pairs(string genome)
    {
        var reads = new List<string>();
        for (int s = 0; s + 250 <= genome.Length; s += 5) { reads.Add(genome.Substring(s, 100)); reads.Add(Rc(genome.Substring(s + 150, 100))); }
        return reads;
    }

    [Test]
    public void Rna_ReadsWithoutAKPlusOneMer_FailAsSpadesCore()
    {
        var placeholder = new[] { "ACGT... (mate 1)", "... (mate 2)" };
        Assert.That(() => AssembleDeBruijnSpadesRna(placeholder, new[] { new SpadesPairedLibrary(250) }),
            Throws.ArgumentException.With.Message.Contains("No kmers were extracted from reads"));
        // -k 33 runs (no transcripts), -k 35 and -k 21,55 stop at the k without a (k+1)-mer
        Assert.That(AssembleDeBruijnSpadesRna(new[] { Read34 }, kSizes: new[] { 33 }).Transcripts, Is.Empty);
        Assert.That(() => AssembleDeBruijnSpadesRna(new[] { Read34 }, kSizes: new[] { 35 }), Throws.ArgumentException.With.Message.Contains("No kmers"));
        Assert.That(() => AssembleDeBruijnSpadesRna(new[] { Read34 }, kSizes: new[] { 21, 55 }), Throws.ArgumentException.With.Message.Contains("No kmers"));
        // a trusted contig long enough supplies the k-mers
        var contig = new SpadesContigLibrary(new[] { Random(new Random(1), 100) }, SpadesContigLibraryType.Trusted);
        Assert.That(AssembleDeBruijnSpadesRna(new[] { Read34 }, kSizes: new[] { 55 }, contigLibraries: new[] { contig }).Transcripts, Is.Empty);
    }

    [Test]
    public void Rna_AGraphWithoutEdges_GivesNoTranscripts()
    {
        var rng = new Random(2);
        var reads = new[] { Random(rng, 100), Random(rng, 100) };        // spades.py --rna: exit 0, no transcripts.fasta
        var result = AssembleDeBruijnSpadesRna(reads, new[] { new SpadesPairedLibrary(250) }, outputFiles: true);
        Assert.That(result.Transcripts, Is.Empty);
        Assert.That(result.SoftFilteredTranscripts, Is.Empty);
        Assert.That(result.HardFilteredTranscripts, Is.Empty);
        Assert.That(result.KSizes, Is.EqualTo(new[] { 33, 49 }));
        Assert.That(result.Files, Is.Null);
    }

    [Test]
    public void Rna_WithoutAnInsertSizeEstimate_RepeatResolutionDoesNotRun_NoTranscripts()
    {
        // five pairs of a 120-base transcript: rnaspades.py 3.15.5 cannot estimate the insert size and writes before_rr.fasta only
        var transcript = Random(new Random(3804), 120);
        var reads = new List<string>();
        for (int s = 0; s + 90 <= 120; s += 7) { reads.Add(transcript.Substring(s, 50)); reads.Add(Rc(transcript.Substring(s + 40, 50))); }
        var result = AssembleDeBruijnSpadesRna(reads, new[] { new SpadesPairedLibrary(90) }, outputFiles: true);
        Assert.That(result.Transcripts, Is.Empty);
        Assert.That(result.Files!.Files.Keys, Does.Contain("before_rr.fasta").And.Not.Contain("transcripts.fasta").And.Not.Contain("soft_filtered_transcripts.fasta"));
        Assert.That(result.Files!.Files["before_rr.fasta"], Does.StartWith(">NODE_1_length_"));
    }

    [Test]
    public void Rna_EveryPathCleanedByTheDefaultFiltration_NoTranscripts_SoftSetKeepsIt()
    {
        // eleven unpaired 50-base reads of a 120-base transcript (91 k-mers, isolated, coverage 2.54 < 4): rnaspades.py 3.15.5 writes no transcripts.fasta,
        // one record in soft_filtered_transcripts.fasta and an empty hard_filtered_transcripts.fasta
        var transcript = Random(new Random(3801), 120);
        var reads = Enumerable.Range(0, 11).Select(i => transcript.Substring(7 * i, 50)).ToList();
        var result = AssembleDeBruijnSpadesRna(reads, outputFiles: true);
        Assert.That(result.Transcripts, Is.Empty);
        Assert.That(result.SoftFilteredTranscripts.Select(x => x.Sequence.Length), Is.EqualTo(new[] { 120 }));
        Assert.That(result.HardFilteredTranscripts, Is.Empty);
        Assert.That(result.Files!.Files.Keys, Does.Not.Contain("transcripts.fasta").And.Contain("soft_filtered_transcripts.fasta"));
        Assert.That(result.Files!.Files["hard_filtered_transcripts.fasta"], Is.Empty);
    }

    [Test]
    public void ReadsWithoutNucleotides_FailInEveryMode()
    {
        var none = new[] { new string('N', 100), new string('N', 100) };
        const string message = "Failed to determine read length for library #0";
        Assert.That(() => AssembleDeBruijnSpadesRna(none), Throws.ArgumentException.With.Message.Contains(message));
        Assert.That(() => AssembleDeBruijnSpadesRna(new[] { "", "" }), Throws.ArgumentException.With.Message.Contains(message));
        Assert.That(() => AssembleDeBruijnSpades(none, new[] { 21 }), Throws.ArgumentException.With.Message.Contains(message));
        foreach (var mode in new[] { SpadesAssemblyMode.Meta, SpadesAssemblyMode.SingleCell, SpadesAssemblyMode.Plasmid })
            Assert.That(() => AssembleDeBruijnSpades(none, new[] { 21 }, pairedLibrary: new SpadesPairedLibrary(250), mode: mode),
                Throws.ArgumentException.With.Message.Contains(message), mode.ToString());
    }

    [Test]
    public void ALibraryOfItsOwnWithoutNucleotides_FailsByItsNumber_ContigsDoNot()
    {
        var reads = Pairs(Random(new Random(5), 1500));
        int paired = reads.Count;
        reads.Add(new string('N', 100));
        var pairs = Enumerable.Range(0, paired / 2).Select(i => (2 * i, 2 * i + 1)).ToList();
        var library = new SpadesPairedLibrary(250, 0, SpadesLibraryOrientation.ForwardReverse, pairs);
        Assert.That(() => AssembleDeBruijnSpades(reads, new[] { 21 }, pairedLibrary: library, additionalPairedLibraries: new[] { SpadesPairedLibrary.Unpaired(new[] { paired }) }),
            Throws.ArgumentException.With.Message.Contains("library #1"));
        var contigs = new[] { new SpadesContigLibrary(new[] { new string('N', 100) }, SpadesContigLibraryType.Trusted) };
        Assert.That(AssembleDeBruijnSpades(reads.Take(paired).ToList(), new[] { 21 }, pairedLibrary: library, contigLibraries: contigs).Contigs, Is.Not.Empty);
    }

    [Test]
    public void OtherModes_ShortReadsWithAnExplicitK_StillEndWithoutAssembly()
        // spades.py drops every k >= the read length and finishes
        => Assert.That(AssembleDeBruijnSpades(new[] { "ACGT... (mate 1)", "... (mate 2)" }, new[] { 21 }).Contigs, Is.Empty);

    [Test]
    public void Corrector_ValidatesTheLibrariesAsTheAssemblers()
    {
        var genome = Random(new Random(7), 400);
        var reads = Pairs(genome);
        var contigs = new[] { genome };
        Assert.That(() => CorrectSpadesContigMismatches(contigs, reads, new[] { new SpadesPairedLibrary(0) }), Throws.TypeOf<ArgumentOutOfRangeException>().With.Message.Contains("insert size"));
        Assert.That(() => CorrectSpadesContigMismatches(contigs, reads, new[] { new SpadesPairedLibrary(250, -1) }), Throws.TypeOf<ArgumentOutOfRangeException>().With.Message.Contains("deviation"));
        Assert.That(() => CorrectSpadesContigMismatches(contigs, reads, new[] { new SpadesPairedLibrary(250) { Type = SpadesLibraryType.MatePairs } }),
            Throws.ArgumentException.With.Message.Contains("at least one unpaired, paired-end"));
        Assert.That(CorrectSpadesContigMismatches(contigs, reads, new[] { new SpadesPairedLibrary(250) }), Is.EqualTo(contigs));
    }
}
