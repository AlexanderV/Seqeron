// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S107, S1854, S1066, S3358, S1125, S127
using System.Text;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Analysis;

public static partial class EmbossSequencePrograms
{
    // ajOboGetTree: the descendants of a term (the terms that name it in is_a, each followed by its own descendants), asked from the database of the term's own prefix (EDAM_data, EDAM_format ...). There is no guard against
    // a term that is its own descendant: the reference asks the same query again and again until its stack is full
    private static void OboTree(EmbossDataEnvironment env, (string Db, string Id) term, List<(string Db, string Id)> list, HashSet<(string, string)> open)
    {
        if (!open.Add(term))
            throw new InvalidOperationException($"The reference program never stops here: the term '{term.Id}' of the database '{term.Db}' is found again among its own descendants.");
        var input = new EmbossDataInput("obo", env);
        input.SetQuery($"{term.Db}-isa:{term.Id}");
        while (input.Read())
        {
            var child = (input.Entry.Db, input.Entry.Id);
            list.Add(child);
            // the reference keeps every term of the walk (a term of many parents is walked once for each): a walk this long does not end in a usable time
            if (list.Count > 100_000)
                throw new InvalidOperationException("The reference program runs for a very long time here: the descendants of a term are more than 100000.");
            OboTree(env, child, list, open);
        }

        open.Remove(term);
    }

    /// <summary>
    /// <c>drfinddata</c> of EMBOSS 6.6.0 (B09 WP67, F309): the data resources of the catalogue (<c>DRCAT.dat</c>) whose EDAM data terms match the keywords: for every keyword of <c>-query</c> (comma separated) the terms of the ontology <c>edam</c> whose
    /// identifier, name or any word of the name or a synonym equals it (a <c>*</c> is a wildcard; the index words are lower case), with <c>-subclasses</c> all their descendants (<c>is_a</c>), and every catalogue entry that lists such a term as <c>EDAMdat</c>
    /// is written once, in the order the indexes return them, in the format of <c>-oformat</c> (<c>drcat</c> default, <c>basic</c>, <c>list</c>).
    /// </summary>
    internal static EmbossRunResult Drfinddata(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("drfinddata");
        string name = "";
        var sb = new StringBuilder();
        var context = new EmbossFeatureReadContext { Program = "drfinddata" };
        try
        {
            string query = a.String("query", "");
            string? outfile = a.Raw("outfile");
            bool subclasses = a.Bool("subclasses", true);
            _ = a.Bool("sensitive", false);
            string? oformat = a.RawAssoc("outfile", "oformat");
            name = outfile ?? "drfinddata." + (oformat is null ? "drcat" : oformat.Length > 0 ? oformat : "drfinddata");
            if (outfile is { Length: 0 })
                throw a.Die("outfile", "Error: Output file is required");
            string odir = EmbossOutPath.FixDirectory(a.RawAssoc("outfile", "odirectory"));
            if (odir.Length > 0 && !name.Contains('/', StringComparison.Ordinal))
                name = odir + name;                                                         // ajFilenameReplacePathS: the directory is put in front of a name that has none
            // ajOutfileNewNameS: "format::file" (the "::" at a position above 0) gives the format and the file; the file of a name that ends in "::" is its last character
            string formatText = oformat ?? "drcat";
            int split = name.IndexOf("::", StringComparison.Ordinal);
            if (split > 0)
            {
                formatText = name[..split];
                name = split + 2 < name.Length ? name[(split + 2)..] : name[^1..];
            }

            string format = formatText.ToLowerInvariant();
            if (name != "stdout" && EmbossOutPath.OpenError(files, name) is var openError and not 0)
                throw new InvalidOperationException($"drfinddata with an output file that cannot be opened (error {openError}: {EmbossOutPath.ErrorText(openError)}): the reference program dies by a segmentation fault.");
            if (format is not ("drcat" or "basic" or "list"))
            {
                var errors = new List<string>();
                if (format.Length > 0)
                    errors.Add($"Error: Unknown output format '{formatText}'");
                errors.Add("Died: Output option -outfile: Format validation failed for type 'outresource'");
                var died = EmbossProgramBase.Died(ctx, new EmbossAcdDieException([.. errors]));
                return died with { Files = EmbossProgramBase.OpenedFiles(name) };
            }

            var obotable = new HashSet<string>(StringComparer.Ordinal);
            var found = new HashSet<string>(StringComparer.Ordinal);
            var env = EmbossObo.CatalogueEnvironment(files, EmbossRunEnvironment.Current.Configuration, context);
            EmbossDataInput oboin = new("obo", env), resourcein = new("resource", env);              // the two inputs of the program: each keeps the format of its first read
            foreach (string q in query.Split(','))
            {
                if (query.Length == 0)
                    break;
                if (q.Contains('*') && q.Replace("*", "").Length < 3)
                    throw new InvalidOperationException($"drfinddata -query '{q}': a wildcard keyword with fewer than three other characters matches most of the ontology; the reference program runs for minutes (hang), the result is not defined for the port.");
                foreach (string field in new[] { "id", "acc", "nam" })
                {
                    oboin.SetQuery($"edam-{field}:{q}");
                    while (oboin.Read())
                    {
                        var first = (oboin.Entry.Db, oboin.Entry.Id);
                        var list = new List<(string Db, string Id)> { first };
                        if (subclasses)
                            OboTree(env, first, list, []);
                        foreach (var (_, term) in list)
                        {
                            if (!obotable.Add(term))
                                continue;
                            resourcein.SetQuery($"drcat-edat:{term}");
                            while (resourcein.Read())
                            {
                                var res = resourcein.Entry.Resource!;
                                if (!found.Add(res.Id))
                                    continue;
                                string db = resourcein.Textin.Db;
                                sb.Append(format switch { "list" => db.Length > 0 ? $"{db}:{res.Id}\n" : $"{res.Id}\n", "basic" => BasicEntry(res), _ => res.Write() });
                            }
                        }
                    }
                }
            }

            return EmbossProgramBase.TextOutcome(name, sb.ToString(), EmbossRunResult.Join(ctx.Messages.Concat(context.Messages)));
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e) with { Files = EmbossProgramBase.OpenedFiles(name) };
        }
        catch (EmbossFatalException e)
        {
            // a query of the catalogue that the library cannot make (ajDie): what has been written stays in the output
            var partial = EmbossProgramBase.TextOutcome(name, sb.ToString(), EmbossRunResult.Join(ctx.Messages.Concat(context.Messages).Append(e.Message)));
            return partial with { ExitCode = 1 };
        }
    }

    // resourceoutWriteBasic
    private static string BasicEntry(EmbossResource r)
    {
        var sb = new StringBuilder();
        sb.Append("ID      ").Append(r.Id).Append('\n').Append("Name    ").Append(r.Name).Append('\n');
        if (r.Url.Length > 0)
            sb.Append("URL     ").Append(r.Url).Append('\n');
        return sb.Append('\n').ToString();
    }
}
