using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Metagenomics;

/// <summary>
/// KMA 1.4.14 as <c>rgi bwt -a kma</c> runs it: <c>-mem_mode -ex_mode -1t1 -vcf -sam</c> with paired (<c>-ipe</c>) or
/// interleaved (<c>-int</c>) input and otherwise default settings (penalties 1 / -2 / -3 / -1, pairing <c>-apm u</c>).
/// In memory mode reads are scored by their k-mer hits only (<c>runKMA_MEM</c>); ConClave assigns every read to a
/// template and the alignment happens while the templates are assembled.
/// </summary>
public static partial class MetagenomicsAnalyzer
{
    /// <summary>
    /// The files of a KMA run: the SAM stream, the <c>.res</c> table, the <c>.fsa</c> consensus sequences and the
    /// (uncompressed) <c>.vcf</c>.
    /// </summary>
    public sealed record KmaSamResult(string Sam, string Res, string Fsa, string Vcf);

    // Gap opening and whole-template award of kma's default penalties.
    private const int KmaDefaultGapOpen = -3;

    // The read a fragment came from: what its SAM record needs. Anchor: the strand is still open (both strands gave the
    // best k-mer score), so the assembly chooses it by anchoring the read on the template.
    private sealed record KmaSamRead(string Name, int Flag, int Templates, bool Anchor);

    // A position of the assembly, for the VCF.
    private readonly record struct KmaVcfNode(int Position, char Call, int Best, int Depth, ushort[] Counts);

    /// <summary>
    /// Runs KMA on reads against a database of gene sequences with the command line <c>rgi bwt -a kma</c> uses
    /// (<c>-mem_mode -ex_mode -1t1 -vcf -sam</c>) and returns its outputs.
    /// </summary>
    /// <param name="database">The templates (FASTA header, sequence); templates of at most 16 bp are not indexed.</param>
    /// <param name="reads">With <paramref name="mates"/> the first reads (<c>-ipe</c>), else an interleaved file
    /// (<c>-int</c>): consecutive reads are a pair. <see cref="KmaRead.Name"/> is the SAM query name.</param>
    /// <param name="mates">The second reads of the pairs, in the same order.</param>
    public static KmaSamResult KmaMapReadsToSam(
        IEnumerable<(string Name, string Sequence)> database,
        IEnumerable<KmaRead> reads,
        IEnumerable<KmaRead>? mates = null)
    {
        ArgumentNullException.ThrowIfNull(database);
        ArgumentNullException.ThrowIfNull(reads);

        var first = reads.ToList();
        List<KmaRead> second;
        if (mates is null)
        {
            var all = first;
            first = all.Where((_, i) => i % 2 == 0).ToList();
            second = all.Where((_, i) => i % 2 == 1).ToList();
            // An odd last read goes on its own: an empty mate never passes the length filter.
            if (second.Count < first.Count)
                second.Add(new KmaRead(string.Empty));
        }
        else
        {
            second = mates.ToList();
        }

        var settings = new KmaSettings { EValue = 0.05, GapOpen = KmaDefaultGapOpen, Exhaustive = true };
        var input = KmaReadInput(first, second, settings.MinQuality);
        var index = KmaIndex.Build(database);
        // The name of a read, or its 1-based number in its file.
        string Name(int i, bool isMate)
        {
            var read = isMate ? second[i] : first[i];
            int interleaved = 2 * i + (isMate ? 1 : 0);
            return read.Name ?? $"read{(mates is null ? interleaved : i) + 1}";
        }

        return new KmaRun(index, settings).RunSam(input, Name);
    }

    private sealed partial class KmaRun
    {
        private StringBuilder? _sam;
        private StringBuilder? _vcf;

        public KmaSamResult RunSam(List<KmaInput> input, Func<int, bool, string> name)
        {
            _sam = new StringBuilder("@HD\tVN:1.6\tGO:reference\n@PG\tID:KMA\tPN:kma\tVN:1.4.14\n");
            for (int t = 1; t < index.Count; t++)
                _sam.Append(CultureInfo.InvariantCulture, $"@SQ\tSN:{index.Templates[t].Name}\tLN:{index.Templates[t].Sequence.Length}\n");
            _vcf = new StringBuilder("##fileformat=VCFv4.2\n##kmaVersion=1.4.14\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tspltDB\n");

            var mapper = new KmaMapper(index, settings);
            foreach (var record in input)
            {
                string readName = name(record.Index, record.FirstIsMate);
                if (record.Mate is null)
                {
                    ScoreSingle(mapper.MapSingle(record.Read), record.Read, readName);
                    continue;
                }

                string mateName = name(record.Index, true);
                var (records, unmapped) = mapper.MapUnionPair(record.Read, record.Mate);
                foreach (var found in records)
                    ScoreUnion(found, readName, mateName);
                WriteUnmappedPair(record.Read, record.Mate, readName, mateName, unmapped);
            }

            var (weights, assigned) = ConClave();
            var hits = Report(weights, assigned);

            var res = new StringBuilder("#Template\tScore\tExpected\tTemplate_length\tTemplate_Identity\tTemplate_Coverage\t"
                                        + "Query_Identity\tQuery_Coverage\tDepth\tq_value\tp_value\n");
            var fsa = new StringBuilder();
            foreach (var hit in hits)
            {
                res.Append(CultureInfo.InvariantCulture,
                    $"{hit.Template}\t{hit.Score,8}\t{hit.Expected,8}\t{hit.TemplateLength,8}\t{hit.TemplateIdentity,8:F2}\t")
                    .Append(CultureInfo.InvariantCulture,
                    $"{hit.TemplateCoverage,8:F2}\t{hit.QueryIdentity,8:F2}\t{hit.QueryCoverage,8:F2}\t{hit.Depth,8:F2}\t{hit.QValue,8:F2}\t")
                    .Append(KmaExponent(hit.PValue)).Append('\n');
                fsa.Append('>').Append(hit.Template).Append('\n');
                string consensus = hit.Consensus;
                for (int i = 0; i < consensus.Length; i += 60)
                    fsa.Append(consensus, i, Math.Min(60, consensus.Length - i)).Append('\n');
            }

            return new KmaSamResult(_sam.ToString(), res.ToString(), fsa.ToString(), _vcf.ToString());
        }

        // update_Scores_MEM for a read on its own.
        private void ScoreSingle(KmaMapped? mapped, byte[] read, string name)
        {
            if (mapped is not { Templates.Length: > 0 })
            {
                // save_kmers leaves the read as it is but flags it as reverse complemented.
                WriteSam(name, 4 | 16, "*", 0, 0, "*", read, 0, 0, 0);
                return;
            }

            int flag = mapped.Score > 0 && !ReferenceEquals(mapped.Sequence, read) ? 16 : 0;
            Score(mapped.Sequence, Math.Abs(mapped.Score), mapped.Templates,
                new KmaSamRead(name, flag, mapped.Templates.Length, mapped.Score < 0 && mapped.Templates[^1] > 0), null, null);
        }

        // update_Scores_MEM / update_Scores_pe_MEM for a record of save_kmers_unionPair.
        private void ScoreUnion(KmaUnionRecord record, string readName, string mateName)
        {
            string Name(int flag) => (flag & 64) != 0 ? readName : mateName;
            bool anchor = record.Score < 0 && record.Templates[^1] > 0;
            var info = new KmaSamRead(Name(record.Flag), record.Flag, record.Templates.Length, anchor);
            if (record.Mate is null)
                Score(record.Sequence, Math.Abs(record.Score), record.Templates, info, null, null);
            else
                Score(record.Sequence, Math.Abs(record.Score) + Math.Abs(record.MateScore), record.Templates, info, record.Mate,
                    info with { Name = Name(record.MateFlag), Flag = record.MateFlag });
        }

        private void Score(byte[] sequence, int score, int[] templates, KmaSamRead info, byte[]? mate, KmaSamRead? mateInfo)
        {
            foreach (int template in templates)
                _alignmentScores[Math.Abs(template)] += score;
            if (templates.Length == 1)
                _uniqueScores[Math.Abs(templates[0])] += score;
            _fragments.Add(new KmaFragment(sequence, score, templates, mate) { Sam = info, MateSam = mateInfo });
        }

        // The unmapped records of save_kmers_threaded: the reads of a pair are left reverse complemented.
        private void WriteUnmappedPair(byte[] read, byte[] mate, string readName, string mateName, int unmapped)
        {
            if ((unmapped & 1) != 0)
            {
                int flag = 4 | 65 | 16 | ((unmapped & 2) != 0 ? 8 | 32 : 0);
                WriteSam(readName, flag, "*", 0, 0, "*", KmaReverseComplement(read), 0, 0, 0);
            }

            if ((unmapped & 2) != 0)
            {
                int flag = 4 | 129 | 16 | ((unmapped & 1) != 0 ? 8 | 32 : 0);
                WriteSam(mateName, flag, "*", 0, 0, "*", KmaReverseComplement(mate), 0, 0, 0);
            }
        }

        // samwrite: the query name ends at the first tab.
        private void WriteSam(string name, int flag, string reference, int position, int mapQ, string cigar, byte[] sequence,
            int templateLength, int templates, int score)
        {
            int tab = name.IndexOf('\t', StringComparison.Ordinal);
            _sam!.Append(tab < 0 ? name : name[..tab]).Append(CultureInfo.InvariantCulture,
                $"\t{flag}\t{reference}\t{position}\t{mapQ}\t{cigar}\t*\t0\t{templateLength}\t");
            foreach (byte b in sequence)
                _sam.Append("ACGTN-"[b]);
            _sam.Append(CultureInfo.InvariantCulture, $"\t*\tET:i:{templates}\tAS:i:{score}\n");
        }

        // makeCigar. The first column of a gap counts as a mismatch ('X'): kma compares the numeric codes with '-'.
        private static string KmaCigar(List<KmaColumn> columns, int leadingClip, int trailingClip)
        {
            var cigar = new StringBuilder();
            if (leadingClip != 0)
                cigar.Append(leadingClip).Append('S');
            char previous = columns[0].Symbol == '|' ? '=' : 'X';
            int run = 1;
            for (int i = 1; i < columns.Count; i++)
            {
                var column = columns[i];
                char op;
                if (column.Symbol == '|')
                    op = '=';
                else if (column.Template == KmaGap)
                    op = 'I';
                else
                    op = column.Query == KmaGap ? 'D' : 'X';
                if (op == previous)
                {
                    run++;
                    continue;
                }

                cigar.Append(run).Append(previous);
                previous = op;
                run = 1;
            }

            cigar.Append(run).Append(previous);
            if (trailingClip != 0)
                cigar.Append(trailingClip).Append('S');
            return cigar.ToString();
        }

        // updateVcf (-vcf 1): a row for every template position and every inserted position that differs from the
        // template or is not significant. template: the aligned template without the columns that are gaps on both sides.
        private void WriteVcf(string name, string template, List<KmaVcfNode> nodes, int templateLength)
        {
            int column = 0;
            for (int i = 0; i < nodes.Count; i++)
            {
                var node = nodes[i];
                char reference = column < template.Length ? template[column] : '\0';
                column++;
                if (node.Position >= templateLength && reference != '-')
                {
                    column--;
                    reference = '-';
                }

                if (node.Best != 0)
                {
                    char call = node.Call;
                    int depth = node.Depth;
                    int allele = node.Counts["ACGTN-".IndexOf(char.ToUpperInvariant(call), StringComparison.Ordinal)];
                    double q = Math.Pow(depth - 2 * node.Best, 2) / depth;
                    double p = KmaChiSquareP(q);
                    // A template's last position: an insertion after it that the consensus keeps.
                    bool trailing = (i + 1 >= nodes.Count || nodes[i + 1].Position >= templateLength)
                                    && column < template.Length && template[column] == '-';
                    if (reference != call || trailing || depth < 1 || settings.EValue < p || allele < 0)
                    {
                        double value = -10 / Math.Log(10) * Math.Log(KmaBinomial(depth, allele, 0.25));
                        int quality = (int)value;
                        if (quality is < 0 or > 3079)
                            quality = 3079;
                        bool significant = p <= settings.EValue;
                        // bcd 1 and support 0 always hold for a covered position.
                        string filter = significant ? "PASS" : "LowQual";
                        static string Allele(char c) => c == '-' ? "<->" : c.ToString();
                        _vcf!.Append(name).Append('\t').Append(node.Position < templateLength ? node.Position + 1 : 0)
                            .Append("\t.\t").Append(Allele(reference)).Append('\t').Append(Allele(call))
                            .Append(CultureInfo.InvariantCulture,
                                $"\t{quality}\t.\tDP={depth};AD={allele};AF={(double)allele / depth:F2};RAF={(double)node.Best / depth:F2};")
                            .Append(CultureInfo.InvariantCulture,
                                $"DEL={node.Counts[5]};AD6={string.Join(',', node.Counts)}\tQ:P:FT\t{q:F2}:{KmaExponent(p)}:{filter}\n");
                    }
                }
                else if (node.Position < templateLength)
                {
                    _vcf!.Append(name).Append(CultureInfo.InvariantCulture, $"\t{node.Position + 1}\t.\t{reference}\t.\t0\t.\t")
                        .Append("DP=0;AD=0;AF=0.00;RAF=0.00;DEL=0;AD6=0,0,0,0,0,0\tQ:P:FT\t0.00:1.0e+00:FAIL\n");
                }
            }
        }

        // binP: the probability of k successes in n trials, as KMA multiplies it out.
        private static double KmaBinomial(int n, int k, double p)
        {
            // Repeated squaring in KMA's order (the rounding depends on it).
            static double Power(double x, int e)
            {
                if (e == 0)
                    return 1.0;
                double half = Power(x, e >> 1);
                return (e & 1) != 0 ? half * half * x : half * half;
            }

            double q = 1 - p, value;
            if (k == 0)
            {
                value = Power(q, n);
            }
            else if (n == k)
            {
                value = Power(p, n);
            }
            else
            {
                value = 1.0;
                int rest = n - k, i = n + 1;
                for (int j = Math.Min(k, rest); j > 0; j--)
                    value *= --i * (p * q) / j;
                if (rest < k)
                    value *= Power(p, k - rest);
                else if (k < rest)
                    value *= Power(q, rest - k);
            }

            return value != 0.0 ? value : 1.0e-308;
        }

        // C's "%4.1e".
        private static string KmaExponent(double value) => value.ToString("0.0e+00", CultureInfo.InvariantCulture);
    }
}
