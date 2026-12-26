// Port of NCBI AMRFinderPlus 4.2.22 dna_mutation.cpp (point mutations of the nucleotide references AMR_DNA-<organism>; public domain,
// National Center for Biotechnology Information) on the library's blastn.
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Core;

namespace Seqeron.Genomics.Metagenomics;

public static partial class MetagenomicsAnalyzer
{
    private const int AmrDnaFlankingLength = 200; // PD-2001

    // dna_mutation.cpp BlastnAlignment: q is the reference, s the contig
    private sealed class AmrDnaAlignment
    {
        public required AmrHsp Hsp;
        public required string ReferenceId, ContigId;
        public string ReferenceFragment = string.Empty, Product = string.Empty, Gene = string.Empty;
        public List<AmrSeqChange> SeqChanges = [];

        public bool Good => Hsp.SSeq.Length >= Math.Min(Hsp.QLen, 2 * AmrDnaFlankingLength + 1);
    }

    // The AmrAlignment of a blastn HSP in the column order of Hsp::format: the reference is "q" (coordinates start > stop on the minus
    // strand), the contig is "s".
    private static AmrDnaAlignment CreateDnaAlignment(AmrAlignment a, IReadOnlyDictionary<string, List<AmrMutation>> mutations)
    {
        int qStart = a.ReferenceStart, qStop = a.ReferenceEnd;
        string reference = SequenceCase.ToUpperAscii(a.ReferenceAligned), target = SequenceCase.ToUpperAscii(a.TargetAligned);
        int strand = 1;
        if (qStart == qStop)
            throw new ArgumentException($"Alignment of '{a.ReferenceId}' has a single reference position.");
        if (qStart > qStop)
        {
            (qStart, qStop) = (qStop, qStart);
            reference = DnaSequence.GetReverseComplementString(reference);
            target = DnaSequence.GetReverseComplementString(target);
            strand = -1;
        }

        if (qStart < 1 || a.TargetStart < 1 || qStop > a.ReferenceLength || a.TargetEnd > a.TargetLength)
            throw new ArgumentException($"Alignment coordinates of '{a.ReferenceId}' and '{a.TargetId}' are out of range.");
        var hsp = new AmrHsp
        {
            SProt = false,
            AProt = false,
            QStart = qStart - 1,
            QStop = qStop,
            QLen = a.ReferenceLength,
            SStart = a.TargetStart - 1,
            SStop = a.TargetEnd,
            SLen = a.TargetLength,
            Strand = strand,
            QSeq = [.. reference],
            SSeq = [.. target],
        };
        hsp.Finish(queryStopCodon: false, bacterialStartCodon: false);
        var al = new AmrDnaAlignment { Hsp = hsp, ReferenceId = a.ReferenceId, ContigId = a.TargetId };
        // qseqid = accession@gene_name@gene_symbol:start-stop (PD-3419)
        string rest = a.ReferenceId;
        al.ReferenceFragment = Split(ref rest, '@');
        al.Product = Split(ref rest, '@').Replace('_', ' ');
        al.Gene = Split(ref rest, ':');
        al.ReferenceFragment += ":" + rest;
        if (mutations.TryGetValue(a.ReferenceId, out var refMutations))
        {
            AmrMutation? declarative = null;
            al.SeqChanges = AmrSetSeqChanges(hsp, ref declarative, refMutations, AmrDnaFlankingLength);
        }

        return al;

        // Common::findSplit: the text before the delimiter (all of it when there is none), which is removed with the delimiter
        static string Split(ref string text, char delimiter)
        {
            int i = text.IndexOf(delimiter);
            string head = i < 0 ? text : text[..i];
            text = i < 0 ? string.Empty : text[(i + 1)..];
            return head;
        }
    }

    // dna_mutation.cpp Batch: the sequence changes of the alignments, the replacement of worse changes and the report rows
    private static (List<AmrFinderHit> Rows, List<AmrFinderHit> AllMutations) DnaMutations(AmrOrganismState organism,
        AmrNucleotideReferences references, IEnumerable<AmrAlignment> alignments, bool mutationAll)
    {
        var mutations = new Dictionary<string, List<AmrMutation>>(StringComparer.Ordinal);
        foreach (var row in references.Mutations)
        {
            if (!mutations.TryGetValue(row.Locus, out var list))
                mutations[row.Locus] = list = [];
            list.Add(AmrMutation.Create(false, row.Position, row.StandardSymbol, row.ReportedSymbol, row.Class, row.Subclass, row.Name));
        }

        foreach (var (locus, list) in mutations)
        {
            list.Sort(AmrMutation.Compare);
            for (int i = 1; i < list.Count; i++)
            {
                if (AmrMutation.Compare(list[i - 1], list[i]) == 0)
                    throw new FormatException($"Duplicate reference mutations for {locus}.");
            }
        }

        var good = alignments.Select(a => CreateDnaAlignment(a, mutations)).Where(a => a.Good).ToList();
        foreach (var a1 in good)
        {
            foreach (var c1 in a1.SeqChanges)
            {
                foreach (var a2 in good)
                {
                    if (a2.ContigId != a1.ContigId || a2.Hsp.Strand != a1.Hsp.Strand || ReferenceEquals(a1, a2))
                        continue;
                    foreach (var c2 in a2.SeqChanges)
                    {
                        if (c1.StartTarget == c2.StartTarget && c1.Better(c2))
                            c2.Replacement = c1;
                    }
                }
            }
        }

        string organismName = organism.Organism.Replace('_', ' ');
        var rows = new List<AmrFinderHit>();
        var all = new List<AmrFinderHit>();
        foreach (var a in good)
        {
            rows.AddRange(DnaRows(a, organismName, mutationAll: false));
            if (mutationAll)
                all.AddRange(DnaRows(a, organismName, mutationAll: true));
        }

        return (rows, all);
    }

    private static IEnumerable<AmrFinderHit> DnaRows(AmrDnaAlignment a, string organism, bool mutationAll)
    {
        var hsp = a.Hsp;
        foreach (var change in a.SeqChanges)
        {
            IReadOnlyList<AmrMutation?> mutations = change.Mutations.Count == 0 ? [null] : [.. change.Mutations];
            foreach (var mutation in mutations)
            {
                if (!mutationAll && (change.IsEmpty || mutation is null || change.Replacement is not null))
                    continue; // only the resistant mutations
                var (symbol, name) = AmrMutationLabel(change, mutation, a.Gene, organism + " " + a.Product);
                yield return new AmrFinderHit
                {
                    ProteinId = null,
                    ContigId = a.ContigId,
                    Start = hsp.SStart + 1,
                    Stop = hsp.SStop,
                    Strand = StrandSymbol(hsp.Strand == 1),
                    ElementSymbol = symbol,
                    ElementName = name,
                    Scope = "core", // PD-2825
                    Type = "AMR",
                    Subtype = "POINT",
                    Class = mutation?.Class ?? string.Empty,
                    Subclass = mutation?.Subclass ?? string.Empty,
                    Method = "POINTN", // PD-2088
                    TargetLength = hsp.SStop - hsp.SStart,
                    ReferenceLength = hsp.QLen,
                    Coverage = hsp.QRelCoverage * 100.0,
                    Identity = hsp.RelIdentity * 100.0,
                    AlignmentLength = hsp.SSeq.Length,
                    ReferenceAccession = a.ReferenceFragment,
                    ReferenceName = a.Product,
                    HierarchyNode = "NA",
                };
            }
        }
    }

    // amrfinder.cpp: blastn -query <contig> -db AMR_DNA-<organism>.fa -evalue 1e-20 -dust no -max_target_seqs 10000, written with the
    // reference as "q" (Hsp::format[false]).
    private static List<AmrAlignment> SearchAmrNucleotides(AmrNucleotideReferences references, IReadOnlyList<(string Id, string Sequence)> contigs)
    {
        var sequences = references.Sequences;
        var index = new BlastNucleotideSearch.Database([.. sequences.Select(r => SequenceCase.ToUpperAscii(r.Sequence))]);
        var options = new BlastNucleotideSearch.Options { MaxEValue = 1e-20 };
        var perContig = new List<AmrAlignment>[contigs.Count];
        Parallel.For(0, contigs.Count, c =>
        {
            var (id, sequence) = contigs[c];
            var found = new List<AmrAlignment>();
            foreach (var hit in index.Search(SequenceCase.ToUpperAscii(sequence), options))
            {
                var reference = sequences[hit.SubjectIndex];
                int start = hit.SubjectStart + 1, end = hit.SubjectEnd + 1;
                if (hit.IsReverseStrand)
                    (start, end) = (end, start);
                found.Add(new AmrAlignment(reference.Id, id, start, end, reference.Sequence.Length, hit.QueryStart + 1, hit.QueryEnd + 1,
                    sequence.Length, hit.AlignedSubject, hit.AlignedQuery));
            }

            perContig[c] = found;
        });
        return [.. perContig.SelectMany(l => l)];
    }
}
