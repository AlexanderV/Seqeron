// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776     // the functions keep the control flow of seqAccessEnsembl and seqEnsemblQryFirst of ajseqdb.c

namespace Seqeron.Genomics.Emboss.SequenceFormats;


/// <summary>
/// The sequence access methods <c>ensembl</c> and <c>ensemblgenomes</c> (<c>seqAccessEnsembl</c> of <c>ajseqdb.c</c>): the sequences of exons, transcripts and translations of the Ensembl core databases of an SQL server. The first call
/// registers the databases of the server and collects the stable identifiers of the query; every read of the format <c>ensembl</c> then takes the next one. This port opens no connection: the rows of every statement come from
/// <see cref="EmbossRunEnvironment.ServerReplies"/> (see <see cref="EmbossSqlClient"/>). B09 WP113f.
/// </summary>
internal static class EmbossEnsemblAccess
{
    private enum Feature
    {
        None,
        Exon,
        Transcript,
        Translation,
    }

    public static EmbossQueryParse.ReadResult Access(EmbossQuery qry, EmbossQueryEnv env, EmbossFeatureReadContext context)
    {
        var registry = env.Ensembl(context);
        if (QryFirst(registry, qry, env, context) is { } found)
            return found;
        // the buffer without a file is left behind: when the input is read once more (a list), the reader calls the access again, which fails again
        return new EmbossQueryParse.ReadResult(false, null, "", false)
        {
            Lines = [],
            Nofile = true,
            Fetch = (_, reading) =>
            {
                registry.Sink.Context = reading;
                return QryFirst(registry, qry, env, reading) is not null;
            },
        };
    }

    // seqEnsemblQryFirst; null when it fails
    private static EmbossQueryParse.ReadResult? QryFirst(EnsRegistry registry, EmbossQuery qry, EmbossQueryEnv env, EmbossFeatureReadContext context)
    {
        if (qry.SvrName.Length > 0)
        {
            if (registry.LoadServerDefinition(qry.SvrName, env) == 0)
                return null;
        }
        else if (qry.DbName.Length > 0)
        {
            var definition = env.Names!.Database(qry.DbName);
            if (definition is null || EmbossQueryParse.Attribute(env, definition, "url") is not { } url)
            {
                context.Error($"seqEnsemblQryFirst could not get a URL for Ensembl database '{qry.DbName}'.");
                return null;
            }

            if (registry.LoadServer(EnsDbc.FromUrl(url, registry.Sink)) == 0)
                return null;
        }
        else
        {
            return null;
        }

        var search = new Search(registry, qry.DbName);
        var group = EnsGroup.Core;
        foreach (var field in qry.Fields)
        {
            switch (field.Field)
            {
                case "id":
                    search.Wildquery = field.Wildquery;
                    search.Generic(qry);
                    break;
                case "eid":
                    (search.Wildquery, search.Type) = (field.Wildquery, Feature.Exon);
                    break;
                case "pid":
                    (search.Wildquery, search.Type) = (field.Wildquery, Feature.Translation);
                    break;
                case "tid":
                    (search.Wildquery, search.Type) = (field.Wildquery, Feature.Transcript);
                    break;
                case "grp":
                    group = EnsRegistry.GroupFromStr(field.Wildquery);
                    if (group == EnsGroup.None)
                    {
                        context.Warn($"seqEnsemblQryFirst found an invalid Ensembl Database Adaptor Group value '{field.Wildquery}' in the AJAX Query Field '{field.Field}'.\n");
                        return null;
                    }

                    break;
            }
        }

        if (registry.Adaptor(group, qry.DbName) is not { } dba)
        {
            context.Warn($"seqEnsemblQryFirst could not get an Ensembl Database Adaptor for species name '{qry.DbName}'.\n");
            return null;
        }

        if (search.Type == Feature.None)
            return null;
        var identifiers = new Queue<string>(Identifiers(dba, search.Type, search.Wildquery, qry.QueryType));
        qry.QryDone = true;
        var type = search.Type;
        // the access gives the input no database name: the sequences print without one
        return new EmbossQueryParse.ReadResult(true, null, "", false)
        {
            Lines = [],
            Nofile = true,
            Fetch = (sequence, reading) => Fetch(registry, dba, type, identifiers, sequence, reading),
        };
    }

    // seqEnsemblQryFirstExon / Transcript / Translation
    private static IEnumerable<string> Identifiers(EnsDba dba, Feature type, string wildquery, EmbossQueryType query)
    {
        if (query == EmbossQueryType.Entry)
            return [wildquery];
        if (query is not (EmbossQueryType.Query or EmbossQueryType.All))
            return [];
        string table = type switch { Feature.Exon => "exon", Feature.Transcript => "transcript", _ => "translation" };
        var all = dba.Rows($"SELECT {table}.stable_id FROM {table}").Select(r => EnsColumn.Str(r, 0)).ToList();
        return query == EmbossQueryType.All ? all : all.Where(id => EmbossWild.Match(id, wildquery)).ToList();     // ajStrMatchWildS: the case counts
    }

    // seqAccessEnsembl: the next identifier; a sequence that is not found is read as an empty one; false when no identifier is left
    private static bool Fetch(EnsRegistry registry, EnsDba dba, Feature type, Queue<string> identifiers, EmbossSeq sequence, EmbossFeatureReadContext context)
    {
        registry.Sink.Context = context;
        if (!identifiers.TryDequeue(out string? identifier))
            return false;
        switch (type)
        {
            case Feature.Exon:
                if (EnsExon.ByStableId(dba, identifier) is { } exon)
                    Set(sequence, exon.DisplayId, exon.Sequence(), false);
                break;
            case Feature.Transcript:
                if (EnsTranscript.ByStableId(dba, identifier) is { } transcript)
                    Set(sequence, transcript.DisplayId, transcript.Sequence(), false);
                break;
            default:
                if (EnsTranslation.ByStableId(dba, identifier) is { } translation)
                    Set(sequence, translation.DisplayId, translation.Sequence() ?? "", true);
                break;
        }

        return true;
    }

    private static void Set(EmbossSeq sequence, string name, string bases, bool protein)
    {
        sequence.Name = name;
        sequence.Seq.Clear();
        sequence.Seq.Append(bases);
        if (protein)
            sequence.SetProt();
        else
            sequence.SetNuc();
    }

    // the query of the field "id": its type from the stable identifier schema of the species, else (for one entry) from the tables
    private sealed class Search(EnsRegistry registry, string species)
    {
        public string Wildquery = "";
        public Feature Type;

        // seqEnsemblQryFirstGeneric
        public void Generic(EmbossQuery qry)
        {
            foreach (var dba in registry.All(species))
            {
                if (dba.Group is not (EnsGroup.Core or EnsGroup.Vega or EnsGroup.OtherFeatures) || registry.Prefix(dba) is not { } prefix)
                    continue;
                string expression = dba.Group switch
                {
                    EnsGroup.Core => $"^{prefix}([EGTP])",
                    EnsGroup.Vega => "^OTT...([EGTP])",
                    _ => $"^{prefix}EST([EGTP])",
                };
                if (FirstGroup(expression, Wildquery) is not { } type)
                    continue;
                Type = type switch { "E" => Feature.Exon, "P" => Feature.Translation, "T" => Feature.Transcript, _ => Type };
            }

            if (Type != Feature.None)
                return;
            if (qry.QueryType == EmbossQueryType.Entry)
            {
                if (registry.Adaptor(EnsGroup.Core, species) is not { } core)
                    return;
                if (EnsExon.ByStableId(core, Wildquery) is not null)
                    Type = Feature.Exon;
                else if (EnsTranscript.ByStableId(core, Wildquery) is not null)
                    Type = Feature.Transcript;
                else if (EnsTranslation.ByStableId(core, Wildquery) is not null)
                    Type = Feature.Translation;
            }
            else
            {
                registry.Sink.Context.Warn("Since this species does not seem to have a stable identifier schema defined in the 'meta' table or the identifier type could not be established, only queries for single entries can be matched against Exons, Transcripts or Translations.");
            }
        }

        // ajRegCompC / ajRegExec / ajRegSubI(1) with the prefix of the meta table in the expression: null when it does not match. A prefix that gives no expression leaves no compiled one, and ajRegExec dies on it
        private static string? FirstGroup(string expression, string value)
        {
            EmbossPcre compiled;
            try
            {
                compiled = EmbossPcre.Compile(expression);
            }
            catch (EmbossPcreException)
            {
                throw new InvalidOperationException("The reference program dies by a fault here: the stable identifier prefix of the database gives no regular expression.");
            }

            return compiled.Exec(value, out string group) is null ? null : group;
        }
    }
}
