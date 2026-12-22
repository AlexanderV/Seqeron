using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

// calc_code of cal_cons2.c (B09 WP114g, row R15-14f): the encoded alignment (-m 9c, 9C, 9B, 8CC, ...), "=63-1=20" in the program's own code, the CIGAR code or the BLAST BTOP code. Ported from the Apache-2.0 sources of FASTA
// 36.3.8i; see THIRD-PARTY-NOTICES.md.
internal static partial class Ssearch36Display
{
    private sealed class CodeState(int showCode)
    {
        public readonly bool Cigar = (showCode & ShowCodeCigar) == ShowCodeCigar;
        public readonly bool Btop = (showCode & ShowCodeCigar) != ShowCodeCigar && (showCode & ShowCodeBtop) == ShowCodeBtop;
        public readonly bool ShowExt = (showCode & ShowCodeExt) == ShowCodeExt;
        public int OpIdx = -1;
        public int OpCnt;
        public readonly StringBuilder Code = new();

        public string Map => Cigar ? "MDIMX" : "=-+*x";

        public void Emit(int idx, int cnt)
        {
            if (Cigar)
                Code.Append(cnt.ToString(CultureInfo.InvariantCulture)).Append(Map[idx]);
            else
                Code.Append(Map[idx]).Append(cnt.ToString(CultureInfo.InvariantCulture));
        }

        // update_code
        public void Update(int op, int simCode, char sp0, char sp1)
        {
            if (Btop)
            {
                if (op == 0 && simCode == MIdent)
                {
                    OpCnt++;
                    return;
                }

                if (OpCnt > 0)
                    Code.Append(OpCnt.ToString(CultureInfo.InvariantCulture));
                OpCnt = 0;
                Code.Append(sp0).Append(sp1);
                return;
            }

            if (OpCnt == 0)
            {
                OpIdx = op;
                OpCnt = 1;
                return;
            }

            if (op == 1 || op == 2)
            {
                if (OpIdx == op)
                {
                    OpCnt++;
                }
                else
                {
                    Emit(OpIdx, OpCnt);
                    OpIdx = op;
                    OpCnt = 1;
                }
            }
            else if (op == 0 || op == 3)
            {
                if (sp0 != '*' && sp1 != '*')
                {
                    if (ShowExt && simCode != MIdent)
                        op = 4;
                }
                else if (!Cigar)
                {
                    op = 3;
                }
                else if (ShowExt && sp0 != sp1)
                {
                    op = 4;
                }

                if (op != OpIdx)
                {
                    Emit(OpIdx, OpCnt);
                    OpIdx = op;
                    OpCnt = 1;
                }
                else
                {
                    OpCnt++;
                }
            }
        }

        // close_update_data
        public string Close()
        {
            if (OpCnt > 0)
            {
                if (Btop)
                    Code.Append(OpCnt.ToString(CultureInfo.InvariantCulture));
                else
                    Emit(OpIdx, OpCnt);
            }

            return Code.ToString();
        }
    }

    /// <summary>calc_code (CALC_CODE of calc_cons_u): the code of the alignment; sets the identity counts of <paramref name="aln"/> and its length.</summary>
    public static string BuildCode(int[] aa0, int[] aa1, Ssearch36Alignment aln, Ssearch36DisplayOptions o, int[,] table, char[] letters, int showCode)
    {
        var st = new CodeState(showCode & (ShowCodeMask + ShowCodeExt));
        aln.NIdent = aln.NMismatch = aln.NPos = aln.NSim = aln.NGapQ = aln.NGapL = 0;
        int lenc = 0, op = 0, i0 = aln.Min0, i1 = aln.Min1, rp = 0;
        var res = aln.Res;
        while (i0 < aln.Max0 || i1 < aln.Max1)
        {
            int next = rp < res.Count ? res[rp] : 0;
            if (op == 0 && next == 0)
            {
                rp++;
                lenc++;
                int itmp = table[aa0[i0], aa1[i1]];
                char s0 = letters[aa0[i0]], s1 = letters[aa1[i1]];
                int sym = AlignType(itmp, s0, s1, o, aln);
                st.Update(0, sym, s0, s1);
                i0++;
                i1++;
            }
            else
            {
                if (op == 0)
                {
                    op = next;
                    rp++;
                }

                if (op > 0)
                {
                    char s1 = letters[aa1[i1]];
                    st.Update(2, MDel, '-', s1);
                    i1++;
                    op--;
                    lenc++;
                    aln.NGapQ++;
                }
                else
                {
                    char s0 = letters[aa0[i0]];
                    st.Update(1, MDel, s0, '-');
                    i0++;
                    op++;
                    lenc++;
                    aln.NGapL++;
                }
            }
        }

        aln.Lc = lenc;
        return st.Close();
    }
}

internal static partial class Ssearch36Display
{
    // discons for -m 10: the tagged (parse-able) alignment, one block for the query and one for the library sequence, then the line of the consensus symbols
    private static void DisConsTagged(StringBuilder fd, Ssearch36DisplayOptions o, Consensus cons, Geometry g, int n0, int n1, string name0, string name1, string mapSym)
    {
        int nc = cons.Nc;
        char[] seqc0 = cons.Seq0, seqc1 = cons.Seq1;
        int[] seqca = cons.Sym;
        long qlsgn = g.QlRev ? -1 : 1, qfx0 = g.QlRev ? 0 : 1;
        int ioff0 = g.Smin0, ioff1 = g.Smin1;
        char sqType = o.SequenceType == "protein" ? 'p' : 'D';
        static string I(long v) => v.ToString(CultureInfo.InvariantCulture);

        fd.Append('>').Append(name0).Append(" ..\n");
        fd.Append("; sq_len: ").Append(I(n0)).Append('\n');
        fd.Append("; sq_offset: ").Append(I(g.QOffset + 1)).Append('\n');
        fd.Append("; sq_type: ").Append(sqType).Append('\n');
        fd.Append("; al_start: ").Append(I(g.DStart0)).Append('\n');
        fd.Append("; al_stop: ").Append(I(g.DStop0)).Append('\n');
        fd.Append("; al_display_start: ").Append(I(g.QOffset + qlsgn * ioff0 * g.LlMult + qfx0)).Append('\n');
        TaggedResidues(fd, seqc0, nc);
        fd.Append('>').Append(name1).Append(" ..\n");
        fd.Append("; sq_len: ").Append(I(n1)).Append('\n');
        fd.Append("; sq_offset: ").Append(I(g.LOffset + 1)).Append('\n');
        fd.Append("; sq_type: ").Append(sqType).Append('\n');
        fd.Append("; al_start: ").Append(I(g.DStart1)).Append('\n');
        fd.Append("; al_stop: ").Append(I(g.DStop1)).Append('\n');
        fd.Append("; al_display_start: ").Append(I(g.LOffset + ioff1 + 1)).Append('\n');
        TaggedResidues(fd, seqc1, nc);

        // M10_CONS
        fd.Append("; al_cons:\n");
        int i = 0, del0 = 0, id = ioff0;
        for (; id - del0 < g.Amax0 && i < nc; i++, id++)
        {
            if (seqc0[i] == '\0' || seqc1[i] == '\0')
                break;
            if (seqc0[i] is '-' or ' ' or '\\')
                del0++;
            else if (seqc0[i] == '/')
                del0++;
            if (id - del0 < g.Amin0)
                fd.Append(' ');
            else if (seqc0[i] == '-' || seqc1[i] == '-')
                fd.Append('-');
            else
                fd.Append(mapSym[seqca[i]]);
            if (i % 50 == 49)
                fd.Append('\n');
        }

        if ((i - 1) % 50 != 49 || seqc1[i - 1] == ' ')
            fd.Append('\n');
    }

    private static void TaggedResidues(StringBuilder fd, char[] seq, int nc)
    {
        bool haveRes = false;
        int i;
        for (i = 0; i < nc && seq[i] != '\0'; i++)
        {
            if (!haveRes && seq[i] == ' ')
            {
                fd.Append('-');
            }
            else if (seq[i] == ' ')
            {
                break;
            }
            else
            {
                haveRes = true;
                fd.Append(seq[i]);
            }

            if (i % 50 == 49)
                fd.Append('\n');
        }

        if ((i - 1) % 50 != 49 || seq[i - 1] == ' ')
            fd.Append('\n');
    }
}
