// The post-processing of NCBI AMRFinderPlus 4.2.22 amrfinder.cpp postprocessOutput for nucleotide input (public domain, National
// Center for Biotechnology Information): disruption2genesymbol.cpp (HGVS-like symbols of disrupted genes, PD-5301) and
// TextTable::deredundify with amrTab_equivBetter.
using System.Globalization;
using Seqeron.Genomics.Core;

namespace Seqeron.Genomics.Metagenomics;

public static partial class MetagenomicsAnalyzer
{
    private const string AmrStopSuffix = "_STOP"; // Disruption::stopSuf
    private const int AmrDisruptionDisplayMax = 1 + 5; // PD-5395

    // disruption2genesymbol.cpp SymbolRaw
    private sealed class AmrSymbolRaw
    {
        public string Type = string.Empty;
        public int QStart, QEnd, SStart, SEnd, Strand;

        public static AmrSymbolRaw Parse(string raw)
        {
            var symbol = new AmrSymbolRaw();
            string s = raw;
            if (s.EndsWith(AmrStopSuffix, StringComparison.Ordinal))
            {
                s = s[..^AmrStopSuffix.Length];
            }

            string[] parts = s.Split('_');
            if (parts.Length < 6)
                throw new FormatException($"Bad disruption '{raw}'.");
            symbol.Strand = parts[^1] switch { "0" => -1, "1" => 1, _ => throw new FormatException($"Unknown strand: '{parts[^1]}'.") };
            symbol.SEnd = int.Parse(parts[^2], CultureInfo.InvariantCulture);
            symbol.SStart = int.Parse(parts[^3], CultureInfo.InvariantCulture);
            symbol.QEnd = int.Parse(parts[^4], CultureInfo.InvariantCulture);
            symbol.QStart = int.Parse(parts[^5], CultureInfo.InvariantCulture);
            symbol.Type = string.Join('_', parts[..^5]);
            if (symbol.Type is not ("fs" or "del" or "ins") || symbol.QStart > symbol.QEnd || symbol.SStart > symbol.SEnd)
                throw new FormatException($"Bad disruption '{raw}'.");
            return symbol;
        }

        // contig2aa: the protein of the contig from the disruption on, up to and including a stop codon
        public string Allele(string contig, GeneticCode code)
        {
            if (SEnd > contig.Length)
                throw new FormatException("The disruption is outside the contig.");
            var allele = new System.Text.StringBuilder();
            int offset = 0;
            while (true)
            {
                string codon;
                if (Strand == 1)
                {
                    int i = SStart + offset * 3;
                    if (i + 3 > SEnd)
                        break;
                    codon = contig.Substring(i, 3);
                }
                else
                {
                    if (SEnd < (offset + 1) * 3)
                        break;
                    int i = SEnd - (offset + 1) * 3;
                    if (i < SStart)
                        break;
                    codon = DnaSequence.GetReverseComplementString(contig.Substring(i, 3));
                }

                char aa = code.Translate(SequenceCase.ToUpperAscii(codon), allowNucleotideX: true);
                allele.Append(aa);
                if (aa == '*')
                    break;
                offset++;
            }

            return allele.ToString();
        }

        // SymbolRaw::saveText: the standard gene symbol (without the gene)
        public string Symbol(string reference, string allele)
        {
            if (reference.Contains('*', StringComparison.Ordinal))
                throw new FormatException("The reference of a disruption has a stop codon.");
            string trimmed = allele;
            bool alleleStop = trimmed.EndsWith('*');
            if (alleleStop)
                trimmed = trimmed[..^1];
            int alleleSize = trimmed.Length;
            if (alleleSize > AmrDisruptionDisplayMax)
                trimmed = "ins";
            if (alleleStop)
                trimmed += AmrTerminatorWord;
            var text = new System.Text.StringBuilder();
            string position = (QStart + 1).ToString(CultureInfo.InvariantCulture);
            if (reference.Length > AmrDisruptionDisplayMax)
                text.Append(reference[0]).Append(position).Append('_').Append(reference[^1])
                    .Append((QStart + reference.Length).ToString(CultureInfo.InvariantCulture));
            else
                text.Append(reference).Append(position);
            switch (Type)
            {
                case "fs":
                    if (reference.Length != 1 || allele.Length == 0)
                        throw new FormatException("A frameshift needs one reference residue and an allele.");
                    text.Append(alleleStop && alleleSize == 0 ? AmrTerminatorWord : allele[0].ToString());
                    text.Append("fs");
                    if (alleleStop)
                        text.Append(AmrTerminatorWord).Append(alleleSize.ToString(CultureInfo.InvariantCulture));
                    break;
                case "del": // or a replacement
                    if (trimmed.Length == 0)
                    {
                        text.Append("del");
                    }
                    else
                    {
                        text.Append(trimmed);
                        if (alleleSize > AmrDisruptionDisplayMax)
                            text.Append((alleleSize - 1).ToString(CultureInfo.InvariantCulture));
                    }

                    break;
                default: // ins
                    if (reference.Length != 1 || trimmed.Length == 0)
                        throw new FormatException("An insertion needs one reference residue and an allele.");
                    text.Append(trimmed);
                    if (alleleSize > AmrDisruptionDisplayMax)
                        text.Append((alleleSize - 1).ToString(CultureInfo.InvariantCulture));
                    break;
            }

            return text.ToString();
        }
    }

    // amrfinder.cpp amrTab_disruptions: "<gene>_@<Disruption::genesymbol_raw()>" becomes "<gene>_<symbol>"
    private static List<AmrFinderHit> AmrDisruptionSymbols(List<AmrFinderHit> rows, AmrFinderDatabase database,
        IReadOnlyList<(string Id, string Sequence)>? contigs, int translationTable)
    {
        if (!rows.Any(r => IsDisruptionRow(r)))
            return rows;
        if (contigs is null)
            throw new ArgumentException("The contig sequences are needed for the gene symbols of disrupted genes.", nameof(contigs));
        var code = Core.GeneticCode.GetByTableNumberOrThrow(translationTable, nameof(translationTable));
        var proteins = new Dictionary<string, string>(StringComparer.Ordinal);
        foreach (var (id, sequence) in database.Organisms?.SusceptibleProteins ?? [])
            proteins[id.Split('|')[0]] = sequence;
        var contigSequences = contigs.ToDictionary(c => c.Id, c => SequenceCase.ToUpperAscii(c.Sequence), StringComparer.Ordinal);

        var result = new List<AmrFinderHit>(rows.Count);
        foreach (var row in rows)
        {
            if (!IsDisruptionRow(row))
            {
                result.Add(row);
                continue;
            }

            int position = row.ElementSymbol.IndexOf(AmrDisruptionDelimiter, StringComparison.Ordinal);
            string raw = row.ElementSymbol[(position + AmrDisruptionDelimiter.Length)..];
            var symbol = AmrSymbolRaw.Parse(raw);
            if (!proteins.TryGetValue(row.ReferenceAccession!, out var protein) || !contigSequences.TryGetValue(row.ContigId!, out var contig))
                throw new ArgumentException($"Disruption is not replaced by gene symbol: {row.ContigId} {row.ReferenceAccession} {raw}");
            string reference = protein[symbol.QStart..Math.Min(symbol.QEnd, protein.Length)];
            string name = symbol.Symbol(reference, symbol.Allele(contig, code));
            result.Add(row with { ElementSymbol = row.ElementSymbol[..position] + "_" + name });
        }

        return result;
    }

    private static bool IsDisruptionRow(AmrFinderHit row)
        => row.ContigId is not null && row.ReferenceAccession is not null
            && row.ElementSymbol.Contains(AmrDisruptionDelimiter, StringComparison.Ordinal);

    // TextTable::deredundify on (contig, strand, gene symbol) with amrTab_equivBetter
    private static List<AmrFinderHit> DeredundifyAmrRows(List<AmrFinderHit> rows)
    {
        static string Contig(AmrFinderHit r) => r.ContigId ?? "NA";
        static string Strand(AmrFinderHit r) => r.Strand?.ToString() ?? "NA";
        int Compare(AmrFinderHit a, AmrFinderHit b)
        {
            int c = string.CompareOrdinal(Contig(a), Contig(b));
            if (c != 0) return c;
            c = string.CompareOrdinal(Strand(a), Strand(b));
            return c != 0 ? c : string.CompareOrdinal(a.ElementSymbol, b.ElementSymbol);
        }

        static bool EquivBetter(AmrFinderHit better, AmrFinderHit worse)
            => ((better.Strand == '+' && better.Start == worse.Start) || (better.Strand == '-' && better.Stop == worse.Stop))
                && ((better.Subtype == "POINT" && worse.Subtype == "POINT_DISRUPT")
                    || (better.Method == "POINTP" && worse.Method == "POINTX"));

        var sorted = rows.Order(Comparer<AmrFinderHit>.Create(Compare)).ToList();
        var toDelete = new bool[sorted.Count];
        int i = 0;
        while (i < sorted.Count)
        {
            for (int j = i + 1; j <= sorted.Count; j++)
            {
                if (j == sorted.Count)
                {
                    i = sorted.Count;
                    break;
                }

                if (Compare(sorted[i], sorted[j]) < 0)
                {
                    i = j;
                    break;
                }

                // i and j are in the same equivalence class
                for (int k = i; k < j; k++)
                {
                    if (toDelete[k])
                        continue;
                    bool stop = false;
                    for (int l = k + 1; l <= j; l++)
                    {
                        if (toDelete[l])
                            continue;
                        if (EquivBetter(sorted[k], sorted[l]))
                        {
                            toDelete[l] = true;
                        }
                        else if (EquivBetter(sorted[l], sorted[k]))
                        {
                            toDelete[k] = true;
                            stop = true;
                            break;
                        }
                    }

                    if (stop)
                        break;
                }
            }
        }

        return [.. sorted.Where((_, index) => !toDelete[index])];
    }
}
