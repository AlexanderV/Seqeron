using Seqeron.Genomics.Core;
using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

/// <summary>
/// A deterministic paired-end sample: two haplotypes of chr1 (the reference and one carrying the events), chr2 and a
/// translocated molecule; 100 bp reads of ~400 bp fragments every 25 bp, split at the junctions.
/// </summary>
internal static class DellyCallScenario
{
    private const int ReadLength = 100;

    private sealed record Segment(string Chromosome, int From, int To, bool Reverse = false);

    private sealed record Piece(string Chromosome, int Position, bool Reverse, int QueryStart, int Length);

    /// <summary>Pseudo-random bases of a linear congruential generator.</summary>
    private static string Lcg(long seed, int length)
    {
        var bases = new char[length];
        for (int i = 0; i < length; i++)
        {
            seed = (seed * 1103515245 + 12345) % (1L << 31);
            bases[i] = "ACGT"[(int)((seed >> 16) & 3)];
        }

        return new string(bases);
    }

    public static (Dictionary<string, string> Reference, List<SequenceIO.SamRecord> Records) Build()
    {
        var reference = new Dictionary<string, string> { ["chr1"] = Lcg(11, 24000), ["chr2"] = Lcg(12, 9000) };
        // Heterozygous DEL 800 bp, homozygous DEL 150 bp, DUP 600 bp, INV 700 bp, DEL 1000 bp whose junction
        // reads are removed (imprecise), DEL 500 bp seen by two MAPQ-3 pairs only.
        var variant = new[]
        {
            new Segment("chr1", 0, 3000), new Segment("chr1", 3800, 6000), new Segment("chr1", 6150, 8600),
            new Segment("chr1", 8000, 11000), new Segment("chr1", 11000, 11700, Reverse: true),
            new Segment("chr1", 11700, 14000), new Segment("chr1", 15000, 24000)
        };
        var homozygousOnly = new[] { new Segment("chr1", 0, 6000), new Segment("chr1", 6150, 24000) };
        var translocated = new[] { new Segment("chr1", 17000, 19000), new Segment("chr2", 3000, 5000) };
        var weak = new[] { new Segment("chr1", 19000, 21000), new Segment("chr1", 21500, 23000) };

        var records = new List<SequenceIO.SamRecord>();
        int fragment = 0;
        void Sample(Segment[] haplotype, int offset, int step, int mappingQuality, Func<int, int, bool> keep)
        {
            var sequence = string.Concat(haplotype.Select(s => s.Reverse
                ? DnaSequence.GetReverseComplementString(reference[s.Chromosome][s.From..s.To])
                : reference[s.Chromosome][s.From..s.To]));
            for (int start = offset; start < sequence.Length; start += step)
            {
                int insert = 400 + (start * 7919 % 41) - 20;
                if (start + insert > sequence.Length || !keep(start, insert))
                    continue;
                var first = Align(haplotype, start, forward: true);
                var second = Align(haplotype, start + insert - ReadLength, forward: false);
                if (first.Count == 0 || second.Count == 0)
                    continue;
                string name = $"f{fragment++}";
                Emit(name, sequence.Substring(start, ReadLength), first, second[0], 0x40, mappingQuality);
                Emit(name, sequence.Substring(start + insert - ReadLength, ReadLength), second, first[0], 0x80,
                    mappingQuality);
            }
        }

        // The pieces of a read on the reference, longest first (the primary alignment).
        static List<Piece> Align(Segment[] haplotype, int start, bool forward)
        {
            var pieces = new List<Piece>();
            int offset = 0;
            foreach (var segment in haplotype)
            {
                int length = segment.To - segment.From;
                int from = Math.Max(offset, start), to = Math.Min(offset + length, start + ReadLength);
                if (to - from >= 25)
                {
                    int position = segment.Reverse ? segment.To - (from - offset) - (to - from) : segment.From + from - offset;
                    pieces.Add(new Piece(segment.Chromosome, position, forward == segment.Reverse, from - start, to - from));
                }

                offset += length;
            }

            return pieces.OrderByDescending(p => p.Length).Take(2).ToList();
        }

        // "forwardSequence" is the read's interval on the haplotype's forward strand.
        void Emit(string name, string forwardSequence, List<Piece> own, Piece mate, int mateFlag, int mappingQuality)
        {
            for (int k = 0; k < own.Count; k++)
            {
                var piece = own[k];
                // SEQ is on the reference forward strand: flipped for a piece of an inverted segment.
                bool inverted = piece.Reverse == (mateFlag == 0x40);
                string seq = inverted ? DnaSequence.GetReverseComplementString(forwardSequence) : forwardSequence;
                int left = inverted ? ReadLength - piece.QueryStart - piece.Length : piece.QueryStart;
                int right = ReadLength - left - piece.Length;
                string cigar = (left > 0 ? $"{left}S" : "") + $"{piece.Length}M" + (right > 0 ? $"{right}S" : "");
                int flag = 0x1 | mateFlag | (piece.Reverse ? 0x10 : 0) | (mate.Reverse ? 0x20 : 0) | (k > 0 ? 0x800 : 0);
                int templateLength = 0;
                if (piece.Chromosome == mate.Chromosome)
                {
                    int low = Math.Min(piece.Position, mate.Position);
                    int high = Math.Max(piece.Position + piece.Length, mate.Position + mate.Length);
                    templateLength = piece.Position < mate.Position || (piece.Position == mate.Position && mateFlag == 0x40)
                        ? high - low
                        : low - high;
                }

                records.Add(new SequenceIO.SamRecord(
                    name, flag, piece.Chromosome, piece.Position + 1, mappingQuality, cigar, seq,
                    new string('I', ReadLength))
                {
                    MateReferenceName = mate.Chromosome == piece.Chromosome ? "=" : mate.Chromosome,
                    MatePosition = mate.Position + 1,
                    TemplateLength = templateLength
                });
            }
        }

        Sample(new[] { new Segment("chr1", 0, 24000) }, 0, 50, 60, (s, i) => s < 6000 - 400 || s > 6150);
        // The variant haplotype; fragments with a read over the 14000/15000 junction are left out.
        int junction = 3000 + 2200 + 2450 + 3000 + 700 + 2300;
        Sample(variant, 12, 50, 60, (s, i) =>
            !(s < junction && s + ReadLength > junction) && !(s + i - ReadLength < junction && s + i > junction));
        Sample(homozygousOnly, 31, 50, 60, (s, i) => s > 6000 - 450 && s < 6150);
        Sample(translocated, 7, 30, 60, (s, i) => s + i > 2000 && s < 2000);
        Sample(weak, 0, 25, 3, (s, i) => s is 1800 or 1825);
        Sample(new[] { new Segment("chr2", 0, 9000) }, 5, 40, 60, (s, i) => true);
        return (reference, records);
    }
}
