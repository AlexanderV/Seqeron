// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.PairwiseAlignment, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S107, S1854, S1066, S3358, S1125, S127, S1905
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.PairwiseAlignment;

using Seqeron.Genomics.Analysis;

public static partial class EmbossPairwisePrograms
{
    /// <summary>
    /// <c>cons</c> of EMBOSS 6.6.0 (<c>emboss/cons.c</c>, installed as <c>em_cons</c> by Debian; B09 WP109, F412): the consensus of an alignment (the members of the set are padded with gaps to the longest and put in upper case)
    /// by the scoring-matrix plurality of <c>embConsCalc</c>, written as one sequence named <c>-name</c> (an empty name is the unnamed sequence <c>EMBOSS_001</c> of the writers). At least two sequences are needed.
    /// </summary>
    internal static EmbossRunResult Cons(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("cons");
        ctx.InputType ??= "gapany";
        EmbossSeqset? set;
        IEmbossScoring matrix;
        float? plurality, setcase;
        int identity;
        EmbossOutseqOptions outOptions;
        string name;
        try
        {
            set = EmbossSeqset.Read("cons", a.Raw("sequence") ?? "", files, a.Sequence("sequence"), ctx, "gapany", aligned: true);
            if (set is null)
                return EmbossProgramBase.Died(ctx, "sequence");
            bool protein = !set.IsNuc;
            string matrixName = a.Raw("datafile") ?? (protein ? "EBLOSUM62" : "EDNAFULL");
            if (matrixName.Length == 0)
            {
                ctx.Error("Matrix is required");
                throw a.Die("datafile");
            }

            var read = ReadMatrix(matrixName, files, ctx, real: false, out var fatal);
            if (fatal is not null)
                return fatal;
            if (read is null)
            {
                ctx.Error($"Unable to read matrix '{matrixName}'");
                throw a.Die("datafile");
            }

            matrix = read;
            float half = 0f;
            foreach (var s in set.Seqs)
                half += s.Weight;
            half /= 2;
            plurality = a.Float("plurality", half);
            identity = a.IntLimited("identity", 0, 0, int.MaxValue, ctx);
            setcase = a.Float("setcase", half);
            outOptions = a.Seqout("outseq", a.Raw("sequence") ?? "") with { Files = files, ExistingDirectories = EmbossReportArgs.ExistingDirectories(files) };
            name = a.String("name", "");
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        var stream = new EmbossSeqoutStream("cons", ctx, outOptions, null);
        if (stream.OpenFailed)
            return EmbossRunResults.From(stream.DiedOutput());
        int nseqs = set.Seqs.Count;
        if (nseqs < 2)
        {
            var fatal = EmbossProgramBase.Fatal(ctx, $"\n   EMBOSS An error in cons.c at line 74:\nInsufficient sequences ({nseqs}) to create a matrix");
            return StripFormat(outOptions.OutSeq) == "stdout" || outOptions.Single ? fatal : fatal with { Files = new Dictionary<string, string> { [EmbossOutPath.Combine(EmbossOutPath.FixDirectory(outOptions.Directory), StripFormat(outOptions.OutSeq))] = "" } };
        }

        // ajSeqsetFmtUpper, then embConsCalc (the set was filled by the ACD: every member has the length of the set)
        var rows = set.Seqs.Select(s => s.SeqText.ToUpperInvariant()).ToList();
        string cons = EmbossConsensus.EmbossConsensusScored(rows, SetResidueType(a.Sequence("sequence"), set), plurality, identity, setcase, set.Seqs.Select(s => s.Weight).ToList(),
            gaps: false, keepCase: false, writeAsNucleotide: set.IsNuc, matrix, "sequence", set.IsNuc);
        var seqo = EmbossProgramBase.NewSeq(name, "", cons, "");
        if (set.IsNuc)
            seqo.SetNuc();
        else
            seqo.SetProt();
        stream.Write(seqo);
        return EmbossRunResults.From(stream.Close());
    }

    // the name of the output file of "format::file" (the format is not part of the name)
    private static string StripFormat(string usa)
    {
        int c = usa.IndexOf("::", StringComparison.Ordinal);
        return c >= 0 ? usa[(c + 2)..] : usa;
    }
}
