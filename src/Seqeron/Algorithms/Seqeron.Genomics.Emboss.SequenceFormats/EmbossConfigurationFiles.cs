// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
namespace Seqeron.Genomics.Emboss.SequenceFormats;

/// <summary>
/// The configuration files of a run (<c>ajNamInit</c> of <c>ajnam.c</c>, B09 WP110d, F434): after <c>emboss.standard</c> and the site's <c>emboss.default</c> (a file of the installation: <see cref="EmbossRunEnvironment.InstallationFiles"/>) the library reads <c>$EMBOSSRC/.embossrc</c> (the directory of the variable <c>EMBOSSRC</c>)
/// and then <c>$HOME/.embossrc</c> (unless the variable <c>EMBOSS_RCHOME</c> is set to anything but a true value); a variable defined by a later file replaces the earlier definition. In this port the home directory of a run is its work directory, so the
/// file is <c>.embossrc</c> among the files of the run, and <c>EMBOSSRC</c> names a subdirectory of it (<see cref="EmbossRunEnvironment.RcDirectory"/>). The messages name the work directory as <c>&lt;WORK&gt;</c>.
/// </summary>
public static class EmbossConfigurationFiles
{
    /// <summary>The site's configuration file in the data directory of the installation (<see cref="EmbossRunEnvironment.InstallationFiles"/>).</summary>
    internal const string SiteFile = "emboss.default";

    /// <summary>The name of the work directory in the messages of the library.</summary>
    internal const string WorkDirectory = "<WORK>";

    /// <summary>
    /// The definitions of the configuration files of the run; the messages the library prints while it reads them are in <see cref="EmbossNames.Messages"/> and the errors stop the program (<see cref="EmbossNames.ErrorCount"/>: <c>Died: Error(s) in configuration files</c>).
    /// </summary>
    /// <param name="files">The files of the run (the work directory).</param>
    /// <param name="environment">The environment of the run: <see cref="EmbossRunEnvironment.InstallationFiles"/>, <see cref="EmbossRunEnvironment.RcDirectory"/> and <see cref="EmbossRunEnvironment.RcHome"/>.</param>
    /// <param name="validate">The program asked for the validation of the definitions (<c>ajNamSetControl("namvalid")</c>: <c>showdb</c>).</param>
    public static EmbossNames Read(IReadOnlyDictionary<string, string> files, EmbossRunEnvironment environment, bool validate = false)
    {
        ArgumentNullException.ThrowIfNull(files);
        ArgumentNullException.ThrowIfNull(environment);
        var texts = new List<(string FileName, string ShortName, string Text)>();
        // the site's file of the installation is read first; this port has it when the caller supplies it
        if (environment.InstallationFiles is { } installation && installation.TryGetValue(SiteFile, out string? site))
            texts.Add((EmbossNamDisk.Installation + "/" + SiteFile, "global", site));
        if (environment.RcDirectory is { } dir)
        {
            string path = dir.TrimEnd('/') + "/.embossrc";
            if (files.TryGetValue(path, out string? special))
                texts.Add((WorkDirectory + "/" + path, "special", special));
        }

        // EMBOSS_RCHOME: ajStrToBool leaves false for every value it does not know (an empty value, "x"): the home file is then not read
        bool homeRc = true;
        if (environment.RcHome is not null)
            AcdCommandLine.TryToBool(environment.RcHome, out homeRc);
        if (homeRc && files.TryGetValue(".embossrc", out string? user))
            texts.Add((WorkDirectory + "/.embossrc", "user", user));
        return EmbossNames.ParseFiles(new EmbossNamDisk(files, environment).Open, texts, validate);
    }
}
