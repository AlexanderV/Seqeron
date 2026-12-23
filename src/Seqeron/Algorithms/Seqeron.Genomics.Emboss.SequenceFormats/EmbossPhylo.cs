// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

/// <summary>The library stopped the program with a status of its own and a text without a newline (<c>ajMemCallocZero</c> that gets no memory).</summary>
public sealed class EmbossProgramAbortException(string message, int exitCode) : Exception(message)
{
    public int ExitCode { get; } = exitCode;
}

/// <summary>A file the library has opened with <c>ajFileNewInNameS</c> and reads line by line (<c>ajReadline</c>: a line always ends with a newline, the line is empty after the end of the file).</summary>
internal sealed class EmbossLineFile(string text, int start = 0)
{
    /// <summary>The whole text of the file.</summary>
    public string Text => text;

    /// <summary>The characters that have been read (the position in the standard input of a run).</summary>
    public int Position { get; private set; } = Math.Min(start, text.Length);

    /// <summary><c>ajFileIsEof</c>: a read has met the end of the file.</summary>
    public bool IsEof { get; private set; }

    /// <summary>The reader has closed the file (<c>ajFileClose</c>): a standard input that stays open is "in use" for the later prompts.</summary>
    public bool Closed { get; set; }

    /// <summary>The rest of the file is read by a reader that does not take lines.</summary>
    public void ReadToEnd()
    {
        Position = text.Length;
        IsEof = true;
    }

    /// <summary><c>ajReadline</c>.</summary>
    public bool Read(out string line)
    {
        if (Position >= text.Length)
        {
            IsEof = true;
            line = "";
            return false;
        }

        int end = text.IndexOf('\n', Position);
        line = end < 0 ? text[Position..] + "\n" : text[Position..(end + 1)];
        Position = end < 0 ? text.Length : end + 1;
        // the line is taken as C text (fgets, strlen): it ends at a NUL, and the newline is put back
        int nul = line.IndexOf('\0', StringComparison.Ordinal);
        if (nul >= 0)
            line = line[..nul] + "\n";
        return true;
    }

    /// <summary><c>ajReadlineTrim</c>: the line without its newline and a carriage return in front of it.</summary>
    public bool ReadTrim(out string line)
    {
        bool read = Read(out line);
        if (line.EndsWith('\n'))
            line = line[..^1];
        if (line.EndsWith('\r'))
            line = line[..^1];
        return read;
    }

    /// <summary>
    /// <c>ajFileNewInNameS</c>: <c>stdin</c>, else a wildcard (the first file of its directory that matches; the order of the directory is that of the file system, the port takes the first in ordinal order), else the name.
    /// Null = the file cannot be opened.
    /// </summary>
    /// <exception cref="NotSupportedException">The name ends in <c>|</c> and may be a command that exists (<see cref="EmbossQueryParse.PipeOutput"/>).</exception>
    public static EmbossLineFile? Open(IReadOnlyDictionary<string, string> files, string name, string stdin, int stdinPosition, EmbossFeatureReadContext context)
    {
        if (name == "stdin")
            return new EmbossLineFile(stdin, stdinPosition);
        if (name.EndsWith('|'))
            return new EmbossLineFile(EmbossQueryParse.PipeOutput(name, context));

        int slash = name.LastIndexOf('/');
        string wild = name[(slash + 1)..];
        if (wild.Contains('*', StringComparison.Ordinal) || wild.Contains('?', StringComparison.Ordinal))
        {
            string prefix = name[..(slash + 1)];
            if (prefix == "./")
                prefix = "";
            string? match = EmbossSeqall.Entries(files, prefix, entry => EmbossWild.Match(entry, wild)).FirstOrDefault();
            if (match is null)
                return null;
            string printed = (slash < 0 ? "./" : name[..(slash + 1)]) + match[prefix.Length..];            // a subdirectory: its first read ends the run
            return EmbossSeqall.InputText(files, match, printed) is { } found ? new EmbossLineFile(found) : null;
        }

        return EmbossSeqall.InputText(files, name) is { } text ? new EmbossLineFile(text) : null;
    }
}

/// <summary>
/// The readers of the data of the ACD types <c>tree</c>, <c>distances</c>, <c>frequencies</c>, <c>discretestates</c> and <c>properties</c> (<c>ajphylo.c</c>; B09 WP112y2): what <c>acdSetTree</c> ... leave behind -
/// the value of the item (<c>$(item)</c>), its calculated attributes and the messages of the library. The data itself is not kept (no program of the port reads it); the reads and writes of the library that decide what
/// it prints, and whether it dies by a fault, are.
/// </summary>
internal static class EmbossPhylo
{
    /// <summary>The attributes of the ACD item that the reader of its type takes.</summary>
    internal sealed record Attributes(int Size, bool Missing, bool Continuous, bool GeneData, int Length, string Characters);

    /// <summary>What a read leaves: <c>ValStr</c>, the calculated attributes, and whether the library dies when it frees the data at the end of the run.</summary>
    internal sealed record Value(string Text, Dictionary<string, string> Calculated, bool CrashAtExit = false);

    private const string Space = @"[ \t\n\f\r]";                 // \s of the regular expressions of the library
    private const string NotSpace = @"[^ \t\n\f\r]";

    private static readonly Regex DistFloat = New($@"^{Space}*(-?[0-9]+[.]?[0-9]*){Space}+(([0-9]+)[^0-9.])?");
    private static readonly Regex FreqFloat = New($@"^{Space}*([-]?[0-9]+[.]?[0-9]*){Space}+");
    private static readonly Regex FreqInt = New($@"^{Space}*([1-9][0-9]*)({Space}+[0-9 \t\n\f\r]*)$");
    private static readonly Regex FreqIndiv = New($@"^({NotSpace}.........){Space}+([1-9][0-9]*){Space}*$");
    private static readonly Regex StateInt = New($@"^{Space}+([1-9][0-9]*){Space}+([1-9][0-9]*){Space}+([1-9][0-9]*)?{Space}*$");
    private static readonly Regex StateState = New($@"^({NotSpace}.........){Space}*({NotSpace}.*)$");
    private static readonly Regex Token = New($"{NotSpace}+");
    private static readonly Regex TreeLength = New(":[0-9][0-9.]*");

    private static Regex New(string pattern) => new(pattern, RegexOptions.CultureInvariant);

    /// <summary>The calculated attributes of an item that has no value (an empty reply of a <c>nullok</c> item).</summary>
    public static Dictionary<string, string> Empty(string type) => type switch
    {
        "tree" => Calculated(("treecount", "0"), ("speciescount", "0"), ("haslengths", "N")),
        "distances" => Calculated(("distancecount", "0"), ("distancesize", "0"), ("replicates", "N"), ("hasmissing", "N")),
        "frequencies" => Calculated(("freqlength", "0"), ("freqsize", "0"), ("freqloci", "0"), ("freqgenedata", "N"), ("freqcontinuous", "N"), ("freqwithin", "N")),
        "discretestates" => Calculated(("discretelength", "0"), ("discretesize", "0"), ("discretecount", "0")),
        _ => Calculated(("propertylength", "0"), ("propertysize", "0")),
    };

    /// <summary><c>ajPhyloTreeRead</c> ... <c>ajPhyloPropRead</c>; null = the reader gives no data (its messages are in <paramref name="context"/>).</summary>
    /// <exception cref="InvalidOperationException">The reference dies by a fault (or reads memory it never set).</exception>
    /// <exception cref="EmbossProgramAbortException">The reference stops for a memory it cannot get.</exception>
    public static Value? Read(string type, EmbossLineFile? file, string name, Attributes attributes, EmbossFeatureReadContext context)
    {
        if (type == "properties")
            return Properties(file, name, attributes, context);
        if (file is null)
            return null;
        return type switch
        {
            "tree" => Tree(file, name, attributes, context),
            "distances" => Distances(file, name, attributes, context),
            "frequencies" => Frequencies(file, name, attributes, context),
            _ => States(file, name, attributes, context),
        };
    }

    private static Dictionary<string, string> Calculated(params (string Name, string Value)[] values) => values.ToDictionary(v => v.Name, v => v.Value, StringComparer.Ordinal);

    private static string Int(long value) => value.ToString(CultureInfo.InvariantCulture);

    private static string Flag(bool value) => value ? "Y" : "N";

    private static InvalidOperationException Fault(string what) => new($"The reference program dies by a fault or is undefined: {what}.");

    // a write of element 'index' into a block of 'count' elements: outside of it the reference damages its heap
    private static void Slot(long index, long count)
    {
        if (index < 0 || index >= count)
            throw Fault("a write outside a block of the phylogenetic data");
    }

    private static bool IsSpace(char c) => c is ' ' or '\t' or '\n' or '\v' or '\f' or '\r';

    private static bool IsWhite(string s) => s.All(IsSpace);

    private static string TrimWhite(string s) => s.Trim(' ', '\t', '\n', '\v', '\f', '\r');

    private static string TrimWhiteEnd(string s) => s.TrimEnd(' ', '\t', '\n', '\v', '\f', '\r');

    private static string Upper(string s) => string.Create(s.Length, s, static (span, text) =>
    {
        for (int i = 0; i < text.Length; i++)
            span[i] = text[i] is >= 'a' and <= 'z' ? (char)(text[i] - 32) : text[i];
    });

    private static Value? Tree(EmbossLineFile file, string name, Attributes a, EmbossFeatureReadContext context)
    {
        int size = a.Size, headCount = 0, count = 0;
        var first = ("", 0, false);
        var tree = new StringBuilder();
        while (true)
        {
            tree.Clear();
            while (file.ReadTrim(out string line))
            {
                if (count == 0 && tree.Length == 0 && AcdCommandLine.TryToInt(line, out headCount))
                {
                    if (size != 0 && size < headCount)
                        context.Warn($"Tree file '{name}' has {Int(headCount)} trees, expected {Int(size)}");
                    if (size != 0 && size > headCount)
                        context.Error($"Tree file '{name}' has {Int(headCount)} trees, required {Int(size)}");
                    file.ReadTrim(out line);
                }

                foreach (Match m in Token.Matches(line))
                    tree.Append(m.Value);
                if (tree.Length > 0 && tree[^1] == ';')
                    break;
            }

            if (tree.Length == 0 || tree[^1] != ';')
                break;                                                   // the end of the file: an unfinished tree is dropped
            string text = tree.ToString();
            if (count == 0)
                first = (text, 1 + text.Count(c => c == ','), TreeLength.IsMatch(text));
            count++;
            if (count == headCount || (size != 0 && size == count))
                break;
        }

        if (size != 0 && size != count)
        {
            context.Error($"Tree file '{name}' has {Int(count)} trees, required {Int(size)}");
            return null;
        }

        file.Closed = true;
        var (value, species, lengths) = first;
        return count == 0 ? null : new Value(value, Calculated(("treecount", Int(count)), ("speciescount", Int(species)), ("haslengths", Flag(lengths))));
    }

    private static Value? Distances(EmbossLineFile file, string name, Attributes a, EmbossFeatureReadContext context)
    {
        int count = 0, row = 0, column = 0, i = 0, matrices = 0;
        long line = 0;
        bool header = true, lower = false, upper = false, replicates = false, missing = false;
        var names = new Dictionary<int, string>();
        var first = (Size: 0, Replicates: false, Missing: false);
        string Name(int index) => names.GetValueOrDefault(index, "<null>");

        while (file.Read(out string text))
        {
            line++;
            if (IsWhite(text))
                continue;
            if (header)
            {
                string record = TrimWhite(text);
                if (!AcdCommandLine.TryToInt(record, out count))
                {
                    context.Error($"Distance file '{name}' line {Int(line)} bad header record '{record}'");
                    return null;
                }

                if (a.Size != 0 && count != a.Size)
                {
                    context.Error($"Distance file '{name}' line {Int(line)} found {Int(count)} expected {Int(a.Size)} rows '<null>'");
                    return null;
                }

                if (count < 0)
                    throw new EmbossProgramAbortException("Memory allocation failed in ajMemCallocZero", 255);
                if (count > 46340)
                    throw Fault("the number of cells of the distance matrix overflows");
                (row, column, i, header, replicates, missing) = (-1, 0, 0, false, false, false);
                names.Clear();
                continue;
            }

            if (i == 0 || !DistFloat.IsMatch(text))
            {
                if (row == 0)
                {
                    if (column == 0)
                        lower = true;
                    else if (column == count - 1)
                        upper = true;
                    else if (column != count)
                        context.Error($"Distance file {name}: line {Int(line)} Row '{Name(row)}' has {Int(column)} values");
                }
                else if (row > 0)
                {
                    if (lower)
                    {
                        if (column != row)
                            context.Error($"Distance file {name}: line {Int(line)} Row '{Name(row)}' has {Int(column)} values in lower-triangular format");
                    }
                    else if (upper)
                    {
                        if (i != 0)
                            context.Error($"Distance file {name}: line {Int(line)} Row '{Name(row)}' has {Int(column - row - 1)} values in upper-triangular format");
                    }
                    else if (column != count)
                    {
                        context.Error($"Distance file {name}: line {Int(line)} Row '{Name(row)}' has {Int(column)} values in square format");
                    }
                }

                row++;
                if (row > count)
                {
                    context.Error($"Distances file line {Int(line)} read beyond {Int(count)} rows");
                    return null;
                }

                Match word = Token.Match(text);
                int length = Math.Min(word.Length, 10);
                Slot(row, count);
                names[row] = TrimWhiteEnd(text[..length]);
                text = text[length..];
                i = column = upper ? row + 1 : 0;
            }

            for (Match m = DistFloat.Match(text); m.Success; m = DistFloat.Match(text))
            {
                CStr.ToFloat(m.Groups[1].Value, out float value);
                string replicate = m.Groups[3].Value;
                if (replicate.Length > 0)
                {
                    AcdCommandLine.TryToInt(replicate, out int n);
                    if (n != 0)
                    {
                        replicates = true;
                    }
                    else if (!a.Missing)
                    {
                        context.Error($"Distances file {name}: line {Int(line)} Zero ({replicate}) replicates for {Name(row)}");
                        return null;
                    }
                    else
                    {
                        missing = true;
                    }
                }

                if (value < 0.0)
                {
                    if (!a.Missing)
                    {
                        context.Error($"Distances file {name}: line {Int(line)} negative ({CFormat.Fixed(value, 6)}) value for {Name(row)}");
                        return null;
                    }

                    missing = true;
                }

                Slot((long)row * count + i, (long)count * count);
                i++;
                column++;
                if (i == count)
                    i = 0;
                text = text[m.Length..];
            }

            if (row == count - 1 && (lower || upper || column == count))
            {
                header = true;
                if (matrices++ == 0)
                    first = (count, replicates, missing);
            }
        }

        if (header && matrices == 0)
            throw Fault("the count of a distance file without a header line is never set");
        if (row != count - 1)
        {
            context.Error($"Distances file found {Int(row)} rows, expected {Int(count)}");
            return null;
        }

        file.Closed = true;
        if (matrices == 0)
            throw Fault("a distance file that gives no matrix");
        return new Value(name, Calculated(("distancecount", Int(matrices)), ("distancesize", Int(first.Size)), ("replicates", Flag(first.Replicates)), ("hasmissing", Flag(first.Missing))), CrashAtExit: true);
    }

    private const int Limit = 10_000_000;                       // the sizes of a header from which the allocations of the library are a matter of the machine

    private static Value? Frequencies(EmbossLineFile file, string name, Attributes a, EmbossFeatureReadContext context)
    {
        file.Read(out string text);
        Match head = FreqInt.Match(text);
        Match second = head.Success ? FreqInt.Match(head.Groups[2].Value) : Match.Empty;
        if (!second.Success)
        {
            context.Error($"Frequencies file {name}: Bad header line '{text}'");
            return null;
        }

        AcdCommandLine.TryToInt(head.Groups[1].Value, out int count);
        AcdCommandLine.TryToInt(second.Groups[1].Value, out int loci);
        if (count > Limit || loci > Limit)
            throw Fault("the sizes of the frequencies header");
        file.Read(out text);
        long frequencies = 0;
        bool continuous = false, within = false;
        if (FreqInt.IsMatch(text))
        {
            if (a.Continuous)
            {
                context.Error($"Frequencies file {name}: Has gene frequency data");
                return null;
            }

            for (int locus = 0; locus < loci; locus++)
            {
                Match allele = FreqInt.Match(text);
                if (!allele.Success)
                {
                    context.Error($"Frequencies file {name}: Bad allele header, expected {Int(loci)} allele counts, found {Int(locus)}");
                    return null;
                }

                AcdCommandLine.TryToInt(allele.Groups[1].Value, out int n);
                text = allele.Groups[2].Value;
                frequencies += n;
            }

            if (FreqInt.IsMatch(text))
            {
                context.Error($"Frequencies file {name}: Bad allele header, more than expected {Int(loci)} allele counts");
                return null;
            }

            file.Read(out text);
        }
        else
        {
            if (a.GeneData)
            {
                context.Error($"Frequencies file {name}: Has continuous character data");
                return null;
            }

            continuous = true;
            frequencies = loci;
            within = FreqIndiv.IsMatch(text);
        }

        if (frequencies > Limit || (long)count * frequencies > int.MaxValue / 4)
            throw Fault("the number of cells of the frequencies overflows");
        bool read = within ? FrequenciesWithin(file, name, context, text, count, loci) : FrequenciesAcross(file, name, context, text, count, loci, frequencies, continuous);
        file.Closed = read && !within;                          // the reader of the individuals returns without closing its file
        return !read
            ? null
            : new Value(name, Calculated(("freqlength", Int(frequencies)), ("freqsize", Int(count)), ("freqloci", Int(loci)), ("freqgenedata", Flag(!continuous)), ("freqcontinuous", Flag(continuous)), ("freqwithin", Flag(within))));
    }

    // the rows of individuals of continuous characters within species
    private static bool FrequenciesWithin(EmbossLineFile file, string name, EmbossFeatureReadContext context, string text, int count, int loci)
    {
        int row = -1, column = 0, individuals = 0;
        long expected = loci;
        do
        {
            Match species = FreqIndiv.Match(text);
            if (species.Success)
            {
                row++;
                if (row != 0 && column != expected)
                    context.Error($"Frequencies file {name}: Read {Int(column)} values for '<null>', expected {Int(expected)}");
                Slot(row, count);
                AcdCommandLine.TryToInt(species.Groups[2].Value, out individuals);
                if (individuals > Limit)
                    throw Fault("the number of individuals of a species");
                expected = (long)individuals * loci;
                column = 0;
            }

            for (Match m = FreqFloat.Match(text); m.Success; m = FreqFloat.Match(text))
            {
                Slot(column, individuals);
                text = text[m.Length..];
                column++;
            }
        }
        while (file.Read(out text));

        if (row == count - 1)
            return true;
        context.Error($"Frequencies file {name}: found {Int(row)} rows, expected {Int(count)}");
        return false;
    }

    private static bool FrequenciesAcross(EmbossLineFile file, string name, EmbossFeatureReadContext context, string text, int count, int loci, long frequencies, bool continuous)
    {
        bool all = continuous;
        int row = -1;
        long column = 0, cell = 0;
        var names = new Dictionary<int, string>();
        do
        {
            if (!FreqFloat.IsMatch(text))
            {
                row++;
                if (row == 1)
                {
                    if (column == frequencies)
                    {
                        all = true;
                    }
                    else if (!continuous && column == frequencies - loci)
                    {
                        all = false;
                    }
                    else
                    {
                        context.Error(continuous
                            ? $"Frequencies file {name}: Read {Int(column)} values, expected {Int(frequencies)}"
                            : $"Frequencies file {name}: Read {Int(column)} values, expected {Int(frequencies)} or {Int(frequencies - loci)}");
                        return false;
                    }
                }

                if (row > count)
                {
                    context.Error($"Frequencies file read beyond {Int(count)} rows");
                    return false;
                }

                if (row != 0 && column != (all ? frequencies : frequencies - loci))
                {
                    context.Error($"Frequencies file {name}: read only {Int(column)} rows for {names.GetValueOrDefault(row - 1, "<null>")}");
                    return false;
                }

                Slot(row, count);
                int length = Math.Min(text.Length, 10);
                names[row] = TrimWhiteEnd(text[..length]);
                text = text[length..];
                column = 0;
                cell = row * frequencies;
            }

            for (Match m = FreqFloat.Match(text); m.Success; m = FreqFloat.Match(text))
            {
                Slot(cell, count * frequencies);
                text = text[m.Length..];
                column++;
                cell++;
            }
        }
        while (file.Read(out text));

        if (row == count - 1)
            return true;
        context.Error($"Frequencies file {name}: found {Int(row)} rows, expected {Int(count)}");
        return false;
    }

    // the pattern of the characters of an ACD attribute "characters": a PCRE character class of the text as it is
    private static Regex Characters(string characters)
    {
        if (characters.Length == 0)
            return Token;
        string set = characters.Replace("[:alpha:]", "a-zA-Z", StringComparison.Ordinal).Replace("[:digit:]", "0-9", StringComparison.Ordinal).Replace("[:alnum:]", "a-zA-Z0-9", StringComparison.Ordinal)
            .Replace("[:upper:]", "A-Z", StringComparison.Ordinal).Replace("[:lower:]", "a-z", StringComparison.Ordinal);
        set = Regex.Replace(set, @"(?<!\\)\[", @"\[", RegexOptions.CultureInvariant);                  // '[' is a character of a class
        try
        {
            return new Regex("[" + set + "]+", RegexOptions.ECMAScript | RegexOptions.CultureInvariant);
        }
        catch (ArgumentException)
        {
            throw Fault($"the characters '{characters}' make no regular expression");
        }
    }

    private static Value? States(EmbossLineFile file, string name, Attributes a, EmbossFeatureReadContext context)
    {
        Regex pattern = Characters(a.Characters);
        int states = 0, firstSize = 0, firstLength = 0;
        while (file.Read(out string text))
        {
            Match head = StateInt.Match(text);
            if (!head.Success)
            {
                context.Error($"Discrete states file {name}: Bad header line '{text}'");
                return null;
            }

            AcdCommandLine.TryToInt(head.Groups[1].Value, out int size);
            AcdCommandLine.TryToInt(head.Groups[2].Value, out int length);
            var names = new Dictionary<int, string>();
            long read = 0;
            int species = 0;
            while (file.Read(out text))
            {
                if (read == 0 && StateState.Match(text) is { Success: true } state)
                {
                    Slot(species, size);
                    names[species] = TrimWhiteEnd(state.Groups[1].Value);
                    text = state.Groups[2].Value;
                }

                text = Upper(text);
                int start = 0;
                for (Match m = pattern.Match(text); m.Success; m = pattern.Match(text, start))
                {
                    string before = text[start..m.Index];
                    Slot(species, size);
                    read += m.Length;
                    bool firstMatch = start == 0;
                    start = m.Index + m.Length;
                    if (firstMatch && !IsWhite(before))
                        context.Error($"found bad state character(s) '{string.Concat(before.Where(c => !IsSpace(c)))}' for '{names.GetValueOrDefault(species, "<null>")}', expected [{a.Characters}]");
                    if (start < text.Length && !IsSpace(text[start]))
                        context.Error($"found bad state character '{text[start]}' for '{names.GetValueOrDefault(species, "<null>")}', expected [{a.Characters}]");
                }

                if (read == length)
                {
                    read = 0;
                    species++;
                }
                else if (read > length)
                {
                    context.Error($"Bad discrete states file b '{name}': read {Int(read)} states for '{names.GetValueOrDefault(species, "<null>")}', expected {Int(length)}");
                    return null;
                }
            }

            if (species != size)
            {
                context.Error($"Bad discrete states file '{name}': read {Int(species)} species, expected {Int(length)}");
                return null;
            }

            if (states++ == 0)
                (firstSize, firstLength) = (size, length);
        }

        file.Closed = true;
        return states == 0 ? null : new Value(name, Calculated(("discretelength", Int(firstLength)), ("discretesize", Int(firstSize)), ("discretecount", Int(states))), CrashAtExit: true);
    }

    private static Value? Properties(EmbossLineFile? file, string name, Attributes a, EmbossFeatureReadContext context)
    {
        Regex pattern = Characters(a.Characters);
        if (file is null)
        {
            // no such file: the name itself is the string of properties
            if (a.Size > 1)
            {
                context.Error($"Bad properties string '{name}': valid filename required to read {Int(a.Size)} sets");
                return null;
            }

            Match m = pattern.Match(name);
            if (!m.Success || m.Value != name)
                return null;
            if (m.Length != a.Length)
            {
                context.Error($"Bad properties string (not valid filename) '{name}': read {Int(m.Length)} properties, expected {Int(a.Length)}");
                return null;
            }

            return new Value(name, Calculated(("propertylength", Int(m.Length)), ("propertysize", "1")));
        }

        if (a.Size > 10_000)
            throw Fault("the number of sets of properties");
        var sets = new List<string>();
        int count = a.Size != 0 ? a.Size : 1;
        while (a.Size == 0 || sets.Count < count)
        {
            var set = new StringBuilder();
            bool done = false;
            int read = 0;
            while (!done && file.ReadTrim(out string text))
            {
                foreach (Match m in pattern.Matches(Upper(text)))
                {
                    set.Append(m.Value);
                    read += m.Length;
                }

                if (read == a.Length)
                    done = true;
                else if (read > a.Length)
                    context.Error($"Bad properties file '{name}': read {Int(read)} properties, expected {Int(a.Length)}");
            }

            if (!done)
            {
                if (read != 0)
                    context.Error($"End of properties file '{name}': after {Int(read)} properties, expected {Int(a.Length)}");
                else if (a.Size != 0)
                    context.Error($"End of properties file '{name}': after {Int(sets.Count)} sets, expected {Int(a.Size)}");
                else if (file.IsEof)
                    break;
            }

            sets.Add(set.ToString());
        }

        file.Closed = true;
        if (sets.Count == 0)
            throw Fault("a properties file that gives no set");
        return new Value(sets[0], Calculated(("propertylength", Int(a.Length)), ("propertysize", Int(sets.Count))));
    }
}
