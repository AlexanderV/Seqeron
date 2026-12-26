// SPDX-License-Identifier: GPL-2.0-or-later
// This file is part of Seqeron.Mcp.EmbossSequenceFormats, licensed under the terms stated in LICENSE (this directory).
using System.ComponentModel;
using System.Text;
using ModelContextProtocol.Server;
using Seqeron.Mcp.Analysis.Tools;
using static Seqeron.Mcp.Analysis.Tools.AnalysisTools;

namespace Seqeron.Mcp.EmbossSequenceFormats.Tools;

public partial class EmbossSequenceFormatsTools
{
    [McpServerTool(Name = "drfinddata", Title = "Data — EMBOSS drfinddata (find data resources by the EDAM data type of their output)", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 drfinddata: the data resources of the catalogue DRCAT whose EDAM data terms match the keywords of query (comma separated; the identifier, the accession or a word of the name or a synonym of a term of the ontology edam; * is a wildcard): every term found and, with subclasses (default), all its descendants (is_a); every catalogue entry that lists such a term as EDAMdat is written once, in the order the indexes of the installation return them, in the outputFormat drcat (the entries as in DRCAT.dat), basic (identifier, name and URL) or list (drcat:IDENTIFIER). The EDAM ontology and the DRCAT catalogue are those of the EMBOSS 6.6.0 installation, embedded in the library. With files the configuration of the user's .embossrc is read first: a database edam or drcat that it defines replaces the catalogue, as in the program - its type, format, access method (emboss: index files of dbxobo / dbxresource, direct, emblcd; app, external and srs run a command that is not there), fields, restrictions and files (given in files, or those of the installation that it names) decide what the queries read and what the library reports; a walk over the subclasses that never ends is refused. wsdbfetch and ebeye give the messages of the program (the installed library has no SOAP). A database that is read through an OBDA index reads the index files given in files; one whose entries a server holds (url, dbfetch, srswww, seqhound or mrs with a url; entrez) is read from the replies given in serverReplies: the tool opens no connection. Equals the installed program on 1203 runs (standard output, error stream, exit status and written files byte for byte); an output directory, or an output file in a directory that does not exist (the reference program dies by a segmentation fault), is refused. B09 WP67 (F309), WP113d (F622).")]
    public static EmbossProgramToolResult Drfinddata(
        [Description("The keywords, comma separated: an EDAM identifier (1300 or EDAM_data:1300), a word of a term name (transcript) or a pattern with * (Al*); upper or lower case.")] string query,
        [Description("Also find the descendants of the terms (-subclasses, default true; false = -nosubclasses).")] bool subclasses = true,
        [Description("The output format (-oformat): drcat (default), basic or list.")] string? outputFormat = null,
        [Description("Configuration files of the user by name (file name -> text): .embossrc and the files it includes, and the data or index files of a database that it defines.")] IReadOnlyDictionary<string, string>? files = null,
        [Description("Files of the installation's directory /usr/share/EMBOSS by path below it (path -> text), e.g. data/OBO/so.obo: needed when a database definition of the user names a file of the installation other than those of edam and drcat.")] IReadOnlyDictionary<string, string>? installationFiles = null,
        CancellationToken cancellationToken = default,
        [Description("The replies of servers by what the program asks for (the tool opens no connection). HTTP (database entries, DAS, BioMart, http:// inputs): http://host:port/path?query -> the whole reply with its status line and header lines, one character per byte, null = the connection is refused. FTP inputs: ftp://host:port/path -> the text of the file, null = no such file; ftp://host:port with null = the connection is refused. SQL databases (methods sql, chado, ensembl / ensemblgenomes): the database address as the definition writes it (ensembl: client://[user[:password]@]host[:port]/ followed by the database name for a statement of one database), a blank and the statement -> the rows one to a line with the columns between tabs (\\N for NULL; \\t, \\n, \\\\ for a tab, a line end, a backslash in a value), or \\E and the message of the client library; the address alone with null = no connection. A request without a reply fails with a message that names it.")] IReadOnlyDictionary<string, string?>? serverReplies = null,
        [Description("Hosts that the resolver does not find (host -> its message, e.g. \"Name or service not known\").")] IReadOnlyDictionary<string, string>? unknownHosts = null)
    {
        if (string.IsNullOrWhiteSpace(query))
            throw new ArgumentException("The query cannot be empty", nameof(query));
        cancellationToken.ThrowIfCancellationRequested();
        var args = new List<string> { "-query", query };
        if (!subclasses)
            args.Add("-nosubclasses");
        if (!string.IsNullOrEmpty(outputFormat))
            args.AddRange(["-oformat", outputFormat]);
        args.AddRange(["-outfile", "stdout"]);
        return RunEmbossMultiProgram("drfinddata", args, files ?? new Dictionary<string, string>(), nameof(query), "stdout", new EmbossRunEnvironment { InstallationFiles = installationFiles, ServerReplies = serverReplies, UnknownHosts = unknownHosts });
    }
    [McpServerTool(Name = "dbtell", Title = "Data — EMBOSS dbtell (the definition of a database of the EMBOSS configuration or of a server)", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 dbtell: the definition of the database as the configuration holds it (the standard configuration of the installation: the ontologies chebi, eco, edam, edam_data, edam_format, edam_identifier, edam_operation, edam_topic, go, go_component, go_function, go_process, pw, ro, so, swo, the data resource catalogue drcat and the taxonomy taxon; with files also the user's .embossrc and the files it includes): the file that defines it, the access levels (id, query, all), the attributes and, with full, the aliases; an alias is reported as such; a name that only the DRCAT catalogue defines (embl, uniprot, pdb ...) gives the line 'defined in DRCAT'; any other name gives no output. A database drcat of the user replaces the catalogue that such a name is looked up in (its type, format, access method, fields and files, with their messages). With server the database is that of the cache file of the server (a standard server: srs, dkfz, ensembl, ensemblgenomes, das, biomart, mrs, mrs3, mrs4, entrez, ebeye, wsdbfetch, dbfetch; or a SERVER block of .embossrc): the attribute cachefile, by default server.NAME, read from files (.embossdata/server.NAME) or from installationFiles, the newer by the date in its first line, as the program chooses; attributes the database does not have are those of the server. The cache files of the installation are third-party data that Seqeron does not ship: give them in installationFiles (a run that needs one without them is refused). Equals the installed program on 2292 runs (standard output, error stream, exit status and written files byte for byte). B09 WP67 (F309), WP113 (F490), WP113c (F615 - F621), WP113d (F622).")]
    public static EmbossProgramToolResult Dbtell(
        [Description("The name of the database (any case), e.g. go_process, drcat, EMBL.")] string database,
        [Description("Verbose output (-full): the aliases of the database follow its definition.")] bool full = false,
        [Description("The name of a server (-server): the database is looked up in the cache file of this server.")] string? server = null,
        [Description("Configuration files of the user by name (file name -> text): .embossrc (DBNAME, SERVER, ALIAS, SET, IF, INCLUDE definitions), the files it includes, and server cache files as .embossdata/server.NAME (first line '# NAME 2024-05-01', then DBNAME and ALIAS definitions).")] IReadOnlyDictionary<string, string>? files = null,
        [Description("Files of the installation's data directory /usr/share/EMBOSS by path below it (path -> text), e.g. server.ensembl (needed for the cache files of the standard servers), the site file emboss.default or a data or index file that a database definition names. An empty object means an installation without such files.")] IReadOnlyDictionary<string, string>? installationFiles = null,
        CancellationToken cancellationToken = default)
    {
        cancellationToken.ThrowIfCancellationRequested();
        var args = new List<string> { "-database", database ?? "" };
        if (!string.IsNullOrEmpty(server))
            args.AddRange(["-server", server]);
        if (full)
            args.Add("-full");
        args.AddRange(["-outfile", "stdout"]);
        return RunEmbossMultiProgram("dbtell", args, files ?? new Dictionary<string, string>(), nameof(database), "stdout", new EmbossRunEnvironment { InstallationFiles = installationFiles });
    }
    [McpServerTool(Name = "showdb", Title = "Data — EMBOSS showdb (the databases of the EMBOSS configuration)", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 showdb: the table of the databases of the standard configuration of the installation (taxon, drcat and the ontologies), grouped by type and sorted by definition file and name, with the columns selected by qualifiers (-full all columns; -only with -type -id -query -all -comment -methods -taxscope -fields -numfields -aliases -numaliases -examples -numexamples -defined -release -heading -access to choose the columns; -noprotein -nonucleic -nosequence -nofeature -notext -notaxonomy -noresource -noobo -noxml and -nostandard -nouser -noinclude to leave databases out; -html for an HTML table); with database only that database (a name the configuration does not define stops the program). With files also the databases of the user's .embossrc and of the files it includes (with their checks and messages). Equals the installed program on 951 runs (standard output, error stream, exit status and written files byte for byte). B09 WP67 (F309), WP113 (F490).")]
    public static EmbossProgramToolResult Showdb(
        [Description("The name of one database to give information on (-database); default: all.")] string? database = null,
        [Description("Qualifiers as typed on the command line, e.g. \"-full -nodefined\" or \"-only -type -comment -noheading\".")] string? qualifiers = null,
        [Description("Configuration files of the user by name (file name -> text): .embossrc and the files it includes.")] IReadOnlyDictionary<string, string>? files = null,
        CancellationToken cancellationToken = default)
    {
        cancellationToken.ThrowIfCancellationRequested();
        var args = new List<string>();
        if (!string.IsNullOrEmpty(database))
            args.AddRange(["-database", database]);
        AddQualifierTokens(args, qualifiers);
        args.AddRange(["-outfile", "stdout"]);
        return RunEmbossMultiProgram("showdb", args, files ?? new Dictionary<string, string>(), nameof(database), "stdout");
    }
}
