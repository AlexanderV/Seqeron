// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S1121, S3358, S2325 // the readers keep the control flow of ajfeatread.c

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using System.Runtime.CompilerServices;
using Seqeron.Genomics.Infrastructure;

/// <summary>The input formats of feature tables (<c>featinformatDef</c> of <c>ajfeatread.c</c>).</summary>
public static class EmbossFeatureFormats
{
    /// <summary>name, EDAM term, alias, tried when the format is unknown, nucleotide, protein.</summary>
    public static readonly (string Name, string Obo, bool Alias, bool Try, bool Nuc, bool Prot)[] Table =
    [
        ("unknown", "0000", false, false, false, false), ("embl", "1927", false, true, true, false), ("em", "1927", true, false, true, false), ("genbank", "1936", true, false, true, false),
        ("gb", "1936", true, false, true, false), ("ddbj", "1936", true, false, true, false), ("refseq", "1958", false, true, true, false), ("refseqp", "0000", false, true, false, true),
        ("genpept", "0000", false, true, false, true), ("gff3", "1939", false, true, true, true), ("gff3emboss", "1939", false, false, true, true), ("gff2", "1938", false, true, true, true),
        ("gff", "1939", true, false, true, true), ("swiss", "1963", false, true, false, true), ("sw", "1963", true, false, false, true), ("uniprot", "2188", true, false, false, true),
        ("swissprot", "0000", true, true, false, true), ("pir", "1948", false, true, false, true), ("nbrf", "1948", true, false, false, true), ("dasgff", "1978", false, true, true, false),
        ("chado", "0000", false, true, true, false),
    ];

    /// <summary><c>feattabinformatFind</c>: the index of a format by its name (any case) or its EDAM term; -1 when unknown ("Unknown input format").</summary>
    public static int Find(string format)
    {
        if (format.Length == 0)
            return -1;
        string lower = format.ToLowerInvariant();
        for (int i = 0; i < Table.Length; i++)
        {
            if (lower == Table[i].Name || format == Table[i].Obo)
                return i;
        }

        return -1;
    }

    /// <summary>The reader of the format on a table (<c>featinformatDef[i].Read</c>).</summary>
    public static bool Read(EmbossSeqFeatureTable table, int format, EmbossFeatureLines file)
    {
        switch (Table[format].Name)
        {
            case "unknown" or "gff3" or "gff":
                return table.ReadGff3(file);
            case "embl" or "em" or "genbank" or "gb" or "ddbj":
                return table.ReadEmbl(file);
            case "refseq":
                return table.ReadFiveBlanks(file, false, false);
            case "refseqp":
                return table.ReadFiveBlanks(file, true, true);
            case "genpept":
                return table.ReadFiveBlanks(file, true, false);
            case "gff3emboss":
                return table.ReadGff3Old(file);
            case "gff2":
                return table.ReadGff2(file);
            case "swiss" or "sw" or "uniprot" or "swissprot":
                return table.ReadSwiss(file);
            case "pir" or "nbrf":
                return table.ReadPir(file);
            case "dasgff":
                return table.ReadDasgff(file);
            default:
                return false;                                  // chado: the data comes from a database only
        }
    }
}

/// <summary>
/// A feature input stream (<c>AjPFeattaball</c> / <c>ajFeattabinRead</c> / <c>feattabinRead</c> of <c>ajfeatread.c</c>): the tables of ONE file, read one after the other. With no format given every format that is tried for an unknown input is tried in turn on the
/// start of the buffer; the one that finds features is kept for the next tables. With a format the file is read UNBUFFERED: a reader that finds nothing ends the stream - unless the file was read to its end earlier (the other formats did read it), then
/// the library tries the rest of the buffer again, which makes it skip a table without features. A5-8c3e, B09 F241.
/// </summary>
public sealed class EmbossFeatureStream
{
    private EmbossFeatureLines _file;
    private readonly EmbossSeqFeatureTable? _made;
    private readonly EmbossFeatureReadContext _context;
    private int _format;
    private int _count;

    /// <param name="text">The text of the file.</param>
    /// <param name="format">The index of the input format in <see cref="EmbossFeatureFormats.Table"/>; 0 = find it.</param>
    /// <param name="context">The state of the feature library of the run.</param>
    public EmbossFeatureStream(string text, int format, EmbossFeatureReadContext context)
        : this(EmbossFeatureLines.FromText(text), format, context)
    {
    }

    internal EmbossFeatureStream(EmbossFeatureLines file, int format, EmbossFeatureReadContext context)
    {
        _file = file;
        _format = format;
        _context = context;
    }

    // the input of an access method that makes the table itself: it has no lines
    internal EmbossFeatureStream(EmbossSeqFeatureTable made, int format, EmbossFeatureReadContext context)
        : this(EmbossFeatureLines.FromText(""), format, context) => _made = made;

    /// <summary>The type string of the table the input reads into has been set: the library reads every table into the same one, so the type of a later table without one is the empty string, not the NULL one.</summary>
    internal StrongBox<bool> TypeTouched { get; init; } = new();

    /// <summary>The table is made by the access method: the input has no buffer, so the next read of a list goes to the next query.</summary>
    internal bool IsMade => _made is not null;

    /// <summary><c>feattabinQueryMatch</c>: the query of the input accepts the table (null: every table).</summary>
    internal Func<EmbossSeqFeatureTable, bool>? Match { get; init; }

    /// <summary><c>textin-&gt;Single</c>: the access method is called again for every table after the first; it gets the buffer as the last read left it and gives the buffer to read (null: the access fails).</summary>
    internal Func<EmbossFeatureLines, EmbossFeatureLines?>? More { get; init; }

    /// <summary><c>textin-&gt;ChunkEntries</c>: the access method is called again when the buffer is used up (null: it fails).</summary>
    internal Func<EmbossFeatureLines?>? Chunk { get; init; }

    /// <summary>The index of the format the stream reads (0 until it is found).</summary>
    public int Format => _format;

    /// <summary>The number of tables read.</summary>
    public int Count => _count;

    /// <summary><c>ajFeattabinRead</c>: the next table, or null when there is none (or the text is of no format).</summary>
    public EmbossSeqFeatureTable? Next()
    {
        if (_made is not null)
        {
            if (_count++ > 0)
                return null;                                     // the query of the input is done: every further read is refused before anything is asked
            _made.FormatName = EmbossFeatureFormats.Table[_format].Name;
            _made.Groups = 0;                                    // featReadChado copies the features, the start, the end and the length into the table of the caller: not the number of groups
            _made.TypeNull = !TypeTouched.Value;                 // nor the type
            return _made;
        }

        if (More is not null && _count > 0)
        {
            var buffer = More(_file);
            if (buffer is null)
                return null;
            Take(buffer);
        }

        _count++;
        if (!_file.Unbuffered)
        {
            // blank lines are skipped; the first line that is not white is given back
            string? line;
            while ((line = _file.Next()) is not null)
            {
                if (!IsWhite(line))
                {
                    _file.Clear(1);
                    break;
                }
            }
        }

        if (_format == 0)
        {
            for (int i = 1; i < EmbossFeatureFormats.Table.Length; i++)
            {
                if (!EmbossFeatureFormats.Table[i].Try)
                    continue;
                var table = TryRead(i, out _);
                if (table is not null)
                {
                    _format = i;
                    return Matches(table) ? table : Search();
                }
            }

            return null;
        }

        _file.SetUnbuffered();
        bool atEnd = _file.AtEnd;
        var first = TryRead(_format, out bool eof);
        if (first is not null)
        {
            if (atEnd)
                throw NeverStops();
            return Matches(first) ? first : Search();
        }

        // the file was read to its end before: the reading goes on with what is left of the buffer (a failure or the end of the file ends it)
        return eof ? Search() : null;
    }

    private static InvalidOperationException NeverStops() =>
        new("The reference program never stops here: a reader returns a table at the end of the file again and again (the last feature of a static pointer of the library).");

    private bool Matches(EmbossSeqFeatureTable table) => Match?.Invoke(table) ?? true;

    // feattabinRead after a table that the query does not accept, or an end of the file: the tables of the rest of the buffer until the query accepts one
    private EmbossSeqFeatureTable? Search()
    {
        if (_file.IsEmpty && Chunk is not null)
        {
            var buffer = Chunk();
            if (buffer is null)
                return null;
            Take(buffer);
        }

        while (!_file.IsEmpty)
        {
            bool atEnd = _file.AtEnd;
            var table = TryRead(_format, out _);
            if (table is null || Matches(table))
                return table;
            if (atEnd)
                throw NeverStops();
        }

        return null;
    }

    // another buffer of the same input: it keeps the mode of the one before
    private void Take(EmbossFeatureLines buffer)
    {
        if (_file.Unbuffered)
            buffer.SetUnbuffered();
        _file = buffer;
    }

    // feattabinReadFmt: a table, or null (the file is reset for the next try unless the file is unbuffered and at its end: <paramref name="eof"/>)
    private EmbossSeqFeatureTable? TryRead(int format, out bool eof)
    {
        eof = false;
        var table = new EmbossSeqFeatureTable(_context) { TypeNull = !TypeTouched.Value };
        if (EmbossFeatureFormats.Read(table, format, _file))
        {
            TypeTouched.Value |= table.Type.Length > 0;

            table.FormatName = EmbossFeatureFormats.Table[format].Name;
            return table;
        }

        if (table.Type.Length > 0)
            TypeTouched.Value = true;                    // ajFeattableClear of the shared table sets its type to the empty string, no longer the NULL one

        if (_file.Unbuffered && _file.End)
        {
            eof = true;
            return null;
        }

        _file.Reset();
        return null;
    }

    private static bool IsWhite(string s) => s.All(EmbossSeqFeatureTable.IsCSpace);
}
