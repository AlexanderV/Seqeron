// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S1121, S3358, S3776, S107, S1854, S1066, S2325, S1172
namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Infrastructure;

/// <summary>
/// What the queries on the ontology <c>edam</c> and the data resource catalogue <c>drcat</c> read (B09 WP67, F309; WP113d): the databases of <c>emboss.standard</c> (method <c>emboss</c>: the indexes of the installation, read by
/// <see cref="EmbossBtreeCache"/> as <c>textAccessEmboss</c> reads them) or those a user's definition puts in their place answer <c>edam-nam:word</c>, <c>edam-isa:id</c>, <c>drcat-edat:id</c> ... through the data inputs
/// (<c>ajOboinQryS</c> / <c>ajResourceinQryS</c> + <c>ajOboinRead</c> / <c>ajResourceinRead</c>).
/// </summary>
public static class EmbossObo
{
    private static readonly Lazy<EmbossNames> StandardNames = new(() => EmbossNames.ParseWithStandard(null, null));

    /// <summary>The definitions of <c>emboss.standard</c> alone (a run without configuration files).</summary>
    internal static EmbossNames Standard => StandardNames.Value;

    internal const string InstallationDirectory = "/usr/share/EMBOSS/";

    private const string IndexDir = "/usr/share/EMBOSS/index/";
    public const string DataDir = "/usr/share/EMBOSS/data/";

    /// <summary>
    /// A file of the installation that the queries read, as latin-1 text: the indexes of <c>edam</c> and <c>drcat</c>, <c>EDAM.obo</c> and <c>DRCAT.dat</c> are part of the port; any other one is given by the caller
    /// (<see cref="EmbossRunEnvironment.InstallationFiles"/>). null = the installation has no such file.
    /// </summary>
    /// <exception cref="NotSupportedException">A file that a standard installation holds, neither part of the port nor given.</exception>
    internal static string? File(string path)
    {
        if (!path.StartsWith(InstallationDirectory, StringComparison.Ordinal))
            return null;
        string relative = path[InstallationDirectory.Length..].Replace("//", "/", StringComparison.Ordinal);
        string name = relative[(relative.LastIndexOf('/') + 1)..];
        if (path.StartsWith(IndexDir, StringComparison.Ordinal) || path.StartsWith(DataDir, StringComparison.Ordinal))
        {
            try
            {
                return EmbossDrcat.ReadResource(name + ".gz");
            }
            catch (InvalidOperationException)
            {
                // not one of the files of the port
            }
        }

        if (EmbossRunEnvironment.Current.InstallationFiles is { } installed)
            return installed.TryGetValue(relative, out string? text) ? text : null;
        // the other databases of emboss.standard (the ontologies and the taxonomy) and the ontology and taxonomy data files
        if ((path.StartsWith(IndexDir, StringComparison.Ordinal) && OtherDatabases.Contains(name.Split('.')[0])) || relative.StartsWith("data/OBO/", StringComparison.Ordinal) || relative.StartsWith("data/TAXONOMY/", StringComparison.Ordinal))
            throw new NotSupportedException($"The file '{relative}' of the EMBOSS installation is not part of this port: give it in {nameof(EmbossRunEnvironment)}.{nameof(EmbossRunEnvironment.InstallationFiles)}.");
        return null;
    }

    private static readonly HashSet<string> OtherDatabases = new(StringComparer.Ordinal) { "chebi", "eco", "go", "pw", "ro", "so", "swo", "taxon" };

    /// <summary>
    /// What a data input of a run reads: the files of the run, then those of the installation that the databases name, the definitions of the configuration (those of <c>emboss.standard</c> alone when the run has none) and the standard input.
    /// </summary>
    internal static EmbossDataEnvironment DataEnvironment(IReadOnlyDictionary<string, string> files, EmbossNames? names, string stdin, EmbossFeatureReadContext context, Func<string, long?> sequenceLength)
    {
        string? Text(string name) => EmbossSeqall.RunFileText(files, name) ?? File(name);
        var query = new EmbossQueryEnv
        {
            Files = name => name == "stdin" ? stdin : Text(name),
            Names = names,
            IsDatabase = name => names?.IsDatabase(name) ?? false,
            IsServer = name => names?.IsServerName(name) ?? false,
            Directory = dir => EmbossSeqall.ListDirectory(files, dir),
            Matching = pattern => EmbossSeqall.Matching(files, pattern),
        };
        return new EmbossDataEnvironment
        {
            Query = query,
            Context = context,
            Files = Text,
            Matching = pattern => EmbossSeqall.Matching(files, pattern),
            Stdin = stdin,
            SequenceLength = sequenceLength,
        };
    }

    /// <summary>
    /// The queries of a program on a catalogue (<c>edam</c>, <c>drcat</c>) with the definitions of the run: a user database of that name replaces the one of <c>emboss.standard</c>, and its type, format, access method,
    /// fields and files decide what the query reads and what the library reports.
    /// </summary>
    internal static EmbossDataEnvironment CatalogueEnvironment(IReadOnlyDictionary<string, string> files, EmbossNames? names, EmbossFeatureReadContext context)
        => DataEnvironment(files, names ?? Standard, EmbossRunEnvironment.Current.Stdin ?? "", context, _ => null);
}
