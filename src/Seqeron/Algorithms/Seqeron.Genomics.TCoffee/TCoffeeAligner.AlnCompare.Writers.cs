// SPDX-License-Identifier: GPL-2.0-or-later
// Derived from T-Coffee 13.41 (https://github.com/cbcrg/tcoffee), Copyright (C) Centre National de la Recherche Scientifique (CNRS), Cedric Notredame; GPL-2.0-or-later. ProbCons 1.12 (public domain) is hosted here too.
// Part of Seqeron.Genomics.TCoffee, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.TCoffee;

// =====================================================================================================================
// The alignment formats of `-output_aln_format` (util_lib/reformat.c, main_output): the two Clustal headers, FASTA, MSF,
// PIR and PHYLIP. The other names main_output knows (score colourings, trees, libraries, ...) are not written here.
// =====================================================================================================================
public static partial class TCoffeeAligner
{
    private static readonly string[] TcCmpColonGroups = { "sta", "neqk", "nhqk", "ndeq", "qhrk", "milv", "milf", "hy", "fyw", "g", "p", "c" };
    private static readonly string[] TcCmpDotGroups = { "csa", "atv", "sag", "stnk", "stpa", "sgnd", "sndeqk", "ndeqhk", "neqhrk", "fvlim", "hfy" };

    // `analyse_aln_column` (the type of the sequence set of this path is empty, so ':' and '.' are written for nucleotides too)
    private static char TcCmpConsensusChar(IReadOnlyList<char[]> rows, int column)
    {
        var letters = new char[rows.Count];
        for (int s = 0; s < rows.Count; s++)
        {
            letters[s] = char.ToLowerInvariant(rows[s][column]);
            if (TcCmpIsGap(letters[s])) return ' ';
        }

        if (char.IsAsciiLetter(letters[0]) && letters.All(c => c == letters[0])) return '*';
        if (TcCmpColonGroups.Any(g => letters.All(g.Contains))) return ':';
        return TcCmpDotGroups.Any(g => letters.All(g.Contains)) ? '.' : ' ';
    }

    private static void TcCmpClustalBody(StringBuilder sb, TcCmpAln a)
    {
        int width = Math.Max(a.Names.Max(n => n.Length) + 2, 16);
        if (a.Length == 0)
        {
            // an alignment without a column: one line per name (and one for the consensus) holding " -"
            foreach (var name in a.Names.Append(string.Empty)) sb.Append(name.PadRight(width)).Append(" -\n");
        }

        for (int start = 0; start < a.Length; start += 50)
        {
            int length = Math.Min(50, a.Length - start);
            for (int s = 0; s < a.Rows.Count; s++)
            {
                sb.Append(a.Names[s].PadRight(width));
                for (int c = start; c < start + length; c++) sb.Append(TcCmpIsGap(a.Rows[s][c]) ? '-' : a.Rows[s][c]);
                sb.Append('\n');
            }

            sb.Append(" ".PadRight(width));
            for (int c = start; c < start + length; c++) sb.Append(TcCmpConsensusChar(a.Rows, c));
            sb.Append("\n\n");
        }

        sb.Append("\n\n");
    }

    private static void TcCmpWrapped(StringBuilder sb, char[] row, int width)
    {
        for (int c = 0; c < row.Length; c++)
        {
            if (c > 0 && c % width == 0) sb.Append('\n');
            sb.Append(row[c]);
        }
    }

    private static void TcCmpMsf(StringBuilder sb, TcCmpAln a, bool nucleotide)
    {
        var rows = a.Rows.Select(r => r.Select(c => TcCmpIsGap(c) ? '.' : char.ToUpperInvariant(c)).ToArray()).ToList();
        static int Check(char[] row)
        {
            long sum = 0;
            for (int i = 0; i < row.Length; i++) sum += (long)((i % 57) + 1) * char.ToUpperInvariant(row[i]);
            return (int)(sum % 10000);
        }

        var checks = rows.Select(Check).ToArray();
        sb.Append("PileUp\n\n\n\n   MSF:").Append(a.Length.ToString(CultureInfo.InvariantCulture).PadLeft(5)).Append("  Type: ").Append(nucleotide ? 'N' : 'P')
            .Append("    Check:").Append((checks.Sum() % 10000).ToString(CultureInfo.InvariantCulture).PadLeft(6)).Append("   .. \n\n");
        for (int s = 0; s < rows.Count; s++)
            sb.Append(" Name: ").Append(a.Names[s]).Append(" oo  Len:").Append(a.Length.ToString(CultureInfo.InvariantCulture).PadLeft(5))
                .Append("  Check:").Append(checks[s].ToString(CultureInfo.InvariantCulture).PadLeft(6)).Append("  Weight:  1.000\n");
        sb.Append("\n//\n\n");
        int width = a.Names.Max(n => n.Length) + 5;
        for (int start = 0; start < a.Length; start += 50)
        {
            sb.Append("\n\n");
            int length = Math.Min(50, a.Length - start);
            for (int s = 0; s < rows.Count; s++)
            {
                sb.Append(a.Names[s].PadRight(width)).Append(' ');
                int inGroup = 0;
                for (int c = start; c < start + length; c++)
                {
                    if (inGroup == 10)
                    {
                        sb.Append(' ');
                        inGroup = 0;
                    }

                    sb.Append(rows[s][c]);
                    inGroup++;
                }

                if (inGroup == 10) sb.Append(' ');
                sb.Append('\n');
            }
        }

        sb.Append('\n');
    }

    private static void TcCmpPhylip(StringBuilder sb, TcCmpAln a)
    {
        sb.Append(a.Rows.Count.ToString(CultureInfo.InvariantCulture).PadLeft(5)).Append("  ").Append(a.Length).Append('\n');
        for (int start = 0; start < a.Length; start += 60)
        {
            int length = Math.Min(60, a.Length - start);
            for (int s = 0; s < a.Rows.Count; s++)
            {
                string name = a.Names[s].Length > 10 ? a.Names[s][..10] : a.Names[s];
                sb.Append(start == 0 ? name.PadRight(10) : new string(' ', 10)).Append(' ');
                for (int c = start; c < start + length; c++)
                {
                    if (c > start && (c - start) % 10 == 0) sb.Append(' ');
                    char x = a.Rows[s][c];
                    sb.Append(TcCmpIsGap(x) ? '-' : x);
                }

                sb.Append('\n');
            }

            sb.Append('\n');
        }

        sb.Append("\n\n");
    }

    // `get_string_type` of one row, `previous` being its last answer
    private static bool TcCmpRowIsNucleotide(char[] row, bool previous)
    {
        if (row.All(TcCmpIsGap)) throw new TCoffeeProgramStopException("ERROR: a row without residues (the program divides by zero)");
        if (row.Length >= 20) return TcSeqType(new[] { new string(row) }) != TcSeqKind.Protein;
        return row.All(c => TcCmpIsGap(c) || "AGCTUNRYMKSWHBVDagctunrymkswhbvd".Contains(c)) && previous;
    }

    // `output_format_aln`
    private static void TcCmpWriteAlignment(TcCmpOptions o, TcCmpAln a, List<(string Name, string Seq)> sequences, int score, TcCmpRun run)
    {
        var sb = new StringBuilder();
        bool append = false;
        bool setIsNucleotide = TcSeqType(sequences.Select(s => s.Seq)) != TcSeqKind.Protein;
        switch (o.OutputAlnFormat)
        {
            case "" or "no" or "NO":
                return;
            case "strict_clustal" or "clustal_aln" or "clustalw" or "clustal" or "clustalw_aln" or "number_aln":
                sb.Append("CLUSTAL W (1.83) multiple sequence alignment\n\n");
                TcCmpClustalBody(sb, a);
                break;
            case "aln" or "clustal_tc" or "msa":
                sb.Append("CLUSTAL FORMAT for T-COFFEE ").Append(TcCmpVersion).Append(" [http://www.tcoffee.org] [MODE:  ], CPU=0.00 sec, SCORE=")
                    .Append(score).Append(", Nseq=").Append(a.Rows.Count).Append(", Len=").Append(a.Length).Append(" \n\n");
                TcCmpClustalBody(sb, a);
                break;
            case "fasta_aln" or "fasta" or "raw_fasta" or "blast_aln":
                for (int s = 0; s < a.Rows.Count; s++)
                {
                    sb.Append('>').Append(a.Names[s]).Append('\n');
                    TcCmpWrapped(sb, a.Rows[s], 50);
                    sb.Append('\n');
                }

                break;
            case "msf_aln" or "gcg" or "msf":
                TcCmpMsf(sb, a, setIsNucleotide);
                break;
            case "pir_aln" or "pir":
                // get_string_type remembers its last answer: a row shorter than 20 columns made of nucleotide letters only takes it over
                bool nucleotide = setIsNucleotide;
                for (int s = 0; s < a.Rows.Count; s++)
                {
                    var row = a.Rows[s];
                    nucleotide = TcCmpRowIsNucleotide(row, nucleotide);
                    sb.Append('>').Append(nucleotide ? "DL" : "P1").Append(';').Append(a.Names[s]).Append("\n\n");
                    TcCmpWrapped(sb, row, 50);
                    if (row.Length % 50 == 0) sb.Append('\n');
                    sb.Append("\n*\n");
                }

                break;
            case "phylip_aln" or "phylip" or "phy":
                TcCmpPhylip(sb, a);
                append = true;
                break;
            default:
                throw new TCoffeeProgramStopException(o.OutputAlnFormat + " is an UNKNOWN OUTPUT FORMAT [FATAL:" + TcCmpProgram + "] (only the alignment formats clustalw, aln, fasta, msf, pir and phylip are written here)");
        }

        run.Write(o.OutputAlnFile, sb.ToString(), append);
    }
}
