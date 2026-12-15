// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Infrastructure;

/// <summary>
/// The EMBOSS 6.6 sequence-input qualifiers every program accepts for each of its sequence inputs (<c>-sbegin -send -sreverse -slower -supper -scircular -snucleotide -sprotein</c>;
/// <c>-sformat</c> selects the file format and has no meaning for the residue strings of this API, <c>-sask</c> prompts). Applied by <c>EmbossInputSequence.Read</c> (Alignment assembly)
/// exactly as the AJAX library does (audit A5-7, B09 F172): see that method for the order of the steps and the sources.
/// </summary>
public sealed record EmbossSequenceQualifiers
{
    /// <summary>
    /// The rules by which the qualifier text of the MCP tools is resolved (<see cref="ParseInputs"/>), for the tool descriptions.
    /// </summary>
    public const string CommandLineRules = "The text is resolved exactly as the EMBOSS program resolves it on its command line after the sequence arguments (ACD, 6.6.0): -sbegin1 3, -sbegin1=3, -nosreverse1, -sreverse1 N, any case, -/--/ prefix, "
        + "and every UNIQUE abbreviation (-sbeg1, -sre2; uniqueness is decided among all qualifiers of the program, an ambiguous or unknown one is refused). The number is the sequence (1, and 2 for the second sequence of a two-sequence program; 1 for a program with one sequence). "
        + "An unnumbered qualifier belongs to the LAST sequence given (-sbegin 3 is -sbegin2 3 in a two-sequence program) until a qualifier of another sequence ends that tie; after that it applies to all sequences. "
        + "-sformat selects the file format of the text; -ufo -fformat -fopenfile name the feature file of a program that takes the features of its sequences (diffseq: the files are given by the tool); -sask -squick -sdbname -sid -iquery are accepted without effect (residue strings have no file); any other qualifier or a stray word is refused.";

    /// <summary>No qualifier given (every field at its default): the sequence is used whole, as read.</summary>
    public static EmbossSequenceQualifiers None { get; } = new();

    /// <summary><c>-sbegin</c>: first position to use, 1-based; a negative value counts from the end (-1 = the last residue); 0 = the start.</summary>
    public int Begin { get; init; }

    /// <summary><c>-send</c>: last position to use, 1-based; a negative value counts from the end (-1 = the last residue); 0 = the end.</summary>
    public int End { get; init; }

    /// <summary><c>-sformat</c>: the input sequence format as typed (read by <see cref="EmbossEntryReader"/>: fasta, genbank, embl); null = the program finds the format itself.</summary>
    public string? Format { get; init; }

    /// <summary><c>-sreverse</c>: use the reverse complement (only for a nucleotide sequence; a protein is left alone). The range then refers to the ORIGINAL sequence.</summary>
    public bool Reverse { get; init; }

    /// <summary><c>-slower</c>: make the residues lower case.</summary>
    public bool Lower { get; init; }

    /// <summary><c>-supper</c>: make the residues upper case (<see cref="Lower"/> wins when both are set, as in the program).</summary>
    public bool Upper { get; init; }

    /// <summary><c>-scircular</c>: the sequence is circular. A flag of the sequence object that none of the sixteen alignment / pattern / repeat programs reads (measured on 6.6.0: the output is identical with and without it); kept for the record.</summary>
    public bool Circular { get; init; }

    /// <summary><c>-snucleotide</c>: the sequence is nucleotide whatever its letters say.</summary>
    public bool Nucleotide { get; init; }

    /// <summary><c>-sprotein</c>: the sequence is protein whatever its letters say (wins over <see cref="Nucleotide"/>, as in <c>ajSeqTypeCheckIn</c>).</summary>
    public bool Protein { get; init; }

    /// <summary>
    /// The qualifiers of one input from a command-line fragment such as <c>-sbegin1 3 -send1 20 -sreverse1 -slower1</c>, resolved as the ACD library of the EMBOSS programs does it (see <see cref="ParseInputs"/>) for a program
    /// that has no other qualifiers: <paramref name="suffix"/> is the number of the input (<c>1</c>, <c>2</c>; empty for a program with one sequence input). Use <see cref="ParseInputs"/> with the program name when the program is known
    /// (an abbreviation such as <c>-se</c> is only valid when it is unique among ALL qualifiers of the program).
    /// </summary>
    /// <exception cref="ArgumentException">Unknown / ambiguous qualifier, missing or invalid value, a token that is not a qualifier, a qualifier that is not a sequence qualifier, an input number that does not exist.</exception>
    public static EmbossSequenceQualifiers Parse(string? commandLine, string suffix = "")
    {
        int index = 0, inputs = 1;
        if (suffix.Length > 0)
        {
            if (!int.TryParse(suffix, System.Globalization.NumberStyles.None, System.Globalization.CultureInfo.InvariantCulture, out int n) || n is < 1 or > 2)
                throw new ArgumentException($"Input number '{suffix}' must be 1 or 2.", nameof(suffix));
            index = n - 1;
            inputs = 2;
        }

        return Resolve(EmbossAcdProfiles.SequenceOnly(inputs), commandLine)[index];
    }

    /// <summary>
    /// <see cref="Parse"/> for a program that reads its sequences from FILES (seqret, union, maskfeat ...): <c>-ioffset</c> (the byte position in the file where the reading starts), <c>-sid</c> (the name of every sequence), <c>-sdbname</c>, <c>-iquery</c>,
    /// <c>-squick</c> are kept in <see cref="Offset"/>, <see cref="EntryId"/>, <see cref="DbName"/>, <see cref="QueryFields"/>, <see cref="Quick"/> (A5-8c3h, B09 F255).
    /// </summary>
    public static EmbossSequenceQualifiers ParseFile(string? commandLine, string suffix = "")
    {
        int index = 0, inputs = 1;
        if (suffix.Length > 0)
        {
            if (!int.TryParse(suffix, System.Globalization.NumberStyles.None, System.Globalization.CultureInfo.InvariantCulture, out int n) || n is < 1 or > 2)
                throw new ArgumentException($"Input number '{suffix}' must be 1 or 2.", nameof(suffix));
            index = n - 1;
            inputs = 2;
        }

        return Resolve(EmbossAcdProfiles.SequenceOnly(inputs), commandLine, out _, allowReport: false, featureOutputs: false, fileInput: true)[index];
    }

    /// <summary>
    /// The sequence qualifiers of EVERY sequence input of an EMBOSS program from the command-line text that follows its sequence arguments (<c>needle a.fa b.fa -sbegin 3 -send2 5</c>: the text is <c>-sbegin 3 -send2 5</c>), as the ACD library
    /// resolves them (audit A6-2, B09 F177; <see cref="AcdCommandLine"/> for the rules): both <c>-sbegin1 5</c> (also for a program with one input) and <c>-sbegin=5</c>, <c>-nosreverse2</c>, <c>-sreverse2 N</c>, any unique abbreviation of a
    /// qualifier name (<c>-sbeg1</c>, <c>-sre2</c>; ambiguity is decided over all qualifiers of the program), and an unnumbered qualifier, which belongs to the sequence argument that precedes it (the LAST one, <c>-sbegin 3</c> after two files is
    /// <c>-sbegin2 3</c>) until a qualifier of another input or of the program ends that tie, and then applies to all inputs. <c>-sformat</c> / <c>-sask</c> / <c>-squick</c> / <c>-sdbname</c> / <c>-sid</c> / <c>-iquery</c> / <c>-ufo</c> / <c>-fformat</c> /
    /// <c>-fopenfile</c> are accepted (their values are not interpreted: residue strings have no file format, prompt or database; they are kept as the program accepts them); <c>-ioffset</c> must be 0.
    /// </summary>
    /// <param name="program">The EMBOSS program: needle, water, stretcher, matcher, supermatcher, needleall, merger, megamerger, seqmatchall, fuzznuc, fuzzpro, fuzztran, etandem, equicktandem, dotmatcher, distmat.</param>
    /// <param name="commandLine">The qualifier text; null or blank = none.</param>
    /// <returns>One entry per sequence input of the program (1 or 2), in parameter order.</returns>
    /// <exception cref="ArgumentException">Unknown program; a token the program would refuse (unknown or ambiguous qualifier, missing or invalid value, <c>no</c> prefix with a value) or that is not a qualifier of a sequence input.</exception>
    public static IReadOnlyList<EmbossSequenceQualifiers> ParseInputs(string program, string? commandLine)
    {
        ArgumentNullException.ThrowIfNull(program);
        return Resolve(EmbossAcdProfiles.Get(program), commandLine);
    }

    /// <summary>
    /// <see cref="ParseInputs"/> for a text that may also carry the qualifiers of the program's REPORT output (<c>-rformat -rname -rextension -rdirectory -raccshow -rdesshow -rscoreshow -rstrandshow -rusashow -rmaxall -rmaxseq</c>, with the
    /// output's number or without: <c>-rformat2 table</c>, <c>-rformat table</c>; audit A5-8b, B09 F184); every other qualifier is refused as in <see cref="ParseInputs"/>.
    /// </summary>
    /// <param name="program">The EMBOSS program.</param>
    /// <param name="commandLine">The qualifier text; null or blank = none.</param>
    /// <returns>The sequence qualifiers per input and the report qualifiers the text set.</returns>
    public static (IReadOnlyList<EmbossSequenceQualifiers> Inputs, EmbossReportQualifiers Report) ParseInputsAndReport(string program, string? commandLine) => ParseInputsAndReport(program, commandLine, false);

    /// <summary>
    /// <see cref="ParseInputsAndReport(string, string?)"/> that also takes the qualifiers of the program's FEATURE outputs (<c>-offormat -ofopenfile -ofname -ofextension -ofdirectory -ofsingle</c> of <c>-aoutfeat</c> / <c>-boutfeat</c>, with
    /// the output's number (<c>-offormat4</c>, <c>-offormat5</c> of diffseq) or without; A5-8c3c, B09 F220), returned in <see cref="EmbossReportQualifiers.FeatureOutputs"/>.
    /// </summary>
    public static (IReadOnlyList<EmbossSequenceQualifiers> Inputs, EmbossReportQualifiers Report) ParseInputsAndReport(string program, string? commandLine, bool featureOutputs)
    {
        ArgumentNullException.ThrowIfNull(program);
        var profile = EmbossAcdProfiles.Get(program);
        var inputs = Resolve(profile, commandLine, out var report, true, featureOutputs);
        return (inputs, report);
    }

    private static EmbossSequenceQualifiers[] Resolve(AcdProfile profile, string? commandLine) => Resolve(profile, commandLine, out _, allowReport: false);

    private static EmbossSequenceQualifiers[] Resolve(AcdProfile profile, string? commandLine, out EmbossReportQualifiers report, bool allowReport = true, bool featureOutputs = false, bool fileInput = false)
    {
        report = new EmbossReportQualifiers();
        var result = new EmbossSequenceQualifiers[profile.Inputs.Count];
        Array.Fill(result, None);
        if (string.IsNullOrWhiteSpace(commandLine))
            return result;
        var tokens = commandLine.Split([' ', '\t', '\r', '\n'], StringSplitOptions.RemoveEmptyEntries);
        var line = new AcdCommandLine(profile);
        line.Run(tokens);

        var sequenceItems = new HashSet<AcdItem>(profile.Inputs.SelectMany(i => i.Assoc));
        foreach (var (item, raw) in line.Assignments)
        {
            if (allowReport && item.Master is { Name: "outfile" } && ReportItems.Contains(item.Name))
            {
                report = ApplyReport(report, item, raw, commandLine);
                continue;
            }

            if (allowReport && item.Master is { Type: "features" or "featuresall" })
            {
                report = ApplyFeatureInput(report, item, raw, commandLine);
                continue;
            }

            if (featureOutputs && item.Master is { Name: "aoutfeat" or "boutfeat" } && FeatureItems.Contains(item.Name))
            {
                report = ApplyFeatureOutput(report, item, raw, commandLine);
                continue;
            }

            if (!sequenceItems.Contains(item))
                throw new ArgumentException($"-{item.Name} is not a sequence qualifier: this text takes the qualifiers of the sequence inputs only (-sbegin -send -sreverse -slower -supper -scircular -snucleotide -sprotein, with the input number, e.g. -sbegin1).", nameof(commandLine));
        }

        for (int k = 0; k < result.Length; k++)
        {
            var q = None;
            foreach (var item in profile.Inputs[k].Assoc)
            {
                string? raw = line.Value(item);
                if (raw is null)
                    continue;
                q = Apply(q, item, raw, commandLine, fileInput);
            }

            result[k] = q;
        }

        return result;
    }

    private static readonly HashSet<string> FeatureItems = ["offormat", "ofopenfile", "ofname", "ofextension", "ofdirectory", "ofsingle"];

    // the feature output of -aoutfeat is output 0, the one of -boutfeat output 1; -ofname / -ofextension / -ofdirectory / -ofsingle do not change what is written (a named default file name wins over them; the residue strings have no directory)
    private static EmbossReportQualifiers ApplyFeatureOutput(EmbossReportQualifiers q, AcdItem item, string raw, string commandLine)
    {
        int index = item.Master!.Name == "aoutfeat" ? 0 : 1;
        if (item.Type == "boolean" && !AcdCommandLine.TryToBool(raw, out _))
            throw new ArgumentException($"Invalid Y/N value '{raw}' for -{item.Name}.", nameof(commandLine));
        var outputs = q.FeatureOutputs is { Count: 2 } ? [.. q.FeatureOutputs] : new EmbossFeatureOutQualifiers[] { new(), new() };
        outputs[index] = item.Name switch
        {
            "offormat" => outputs[index] with { Format = raw },
            "ofopenfile" => outputs[index] with { OpenFile = raw },
            _ => outputs[index],
        };
        return q with { FeatureOutputs = outputs };
    }

    // the qualifiers of the FEATURES input of featreport / twofeat-like programs (acdSetFeatures): -fformat, -fopenfile, -iquery, -ioffset, -fask have no effect on the table that is read (the format is set on the wrong field of the input object, the others
    // are used by the database methods only), -fbegin / -fend give its range, -freverse flags the input as reversed (ajFeattableReverse does nothing for a table that is not flagged: measured on 6.6.0), -fcircular is not used
    private static EmbossReportQualifiers ApplyFeatureInput(EmbossReportQualifiers q, AcdItem item, string raw, string commandLine)
    {
        var f = q.FeatureInput ?? new EmbossFeatureInQualifiers();
        string suffix = item.PNum > 0 ? item.PNum.ToString(System.Globalization.CultureInfo.InvariantCulture) : "";
        if (item.Type == "integer")
        {
            if (!AcdCommandLine.TryToInt(raw, out int number))
                throw new ArgumentException($"Invalid integer value '{raw}' for -{item.Name}{suffix}.", nameof(commandLine));
            f = item.Name switch { "fbegin" => f with { Begin = number }, "fend" => f with { End = number }, _ => f with { Offset = number } };
        }
        else if (item.Type == "boolean")
        {
            if (!AcdCommandLine.TryToBool(raw, out bool flag))
                throw new ArgumentException($"Invalid Y/N value '{raw}' for -{item.Name}{suffix}.", nameof(commandLine));
            f = item.Name switch { "freverse" => f with { Reverse = flag }, "fcircular" => f with { Circular = flag }, _ => f with { Ask = flag } };
        }
        else
        {
            f = item.Name switch { "fformat" => f with { Format = raw }, "fopenfile" => f with { OpenFile = raw }, _ => f with { Query = raw } };
        }

        return q with { FeatureInput = f };
    }

    private static readonly HashSet<string> ReportItems = ["rformat", "rname", "rextension", "rdirectory", "raccshow", "rdesshow", "rscoreshow", "rstrandshow", "rusashow", "rmaxall", "rmaxseq"];

    private static EmbossReportQualifiers ApplyReport(EmbossReportQualifiers q, AcdItem item, string raw, string commandLine)
    {
        if (item.Type == "integer")
        {
            if (!AcdCommandLine.TryToInt(raw, out int number))
                throw new ArgumentException($"Invalid integer value '{raw}' for -{item.Name}.", nameof(commandLine));
            if (number < 0)
                throw new ArgumentException($"-{item.Name} must be 0 or more (0 = no limit).", nameof(commandLine));
            return item.Name == "rmaxall" ? q with { MaxAll = number } : q with { MaxSeq = number };
        }

        if (item.Type == "boolean")
        {
            if (!AcdCommandLine.TryToBool(raw, out bool flag))
                throw new ArgumentException($"Invalid Y/N value '{raw}' for -{item.Name}.", nameof(commandLine));
            return item.Name switch
            {
                "raccshow" => q with { ShowAccession = flag },
                "rdesshow" => q with { ShowDescription = flag },
                "rscoreshow" => q with { ShowScore = flag },
                "rstrandshow" => q with { ShowStrand = flag },
                _ => q with { ShowUsa = flag },
            };
        }

        return item.Name switch
        {
            "rformat" => q with { Format = raw },
            "rname" => q with { Name = raw },
            "rextension" => q with { Extension = raw },
            "rdirectory" => q with { Directory = raw },
            _ => q,
        };
    }

    /// <summary>The sequence qualifiers of the input <paramref name="master"/> from the values a resolved command line gave to its associated qualifiers (B09 WP61, F280).</summary>
    /// <exception cref="ArgumentException">A value that is not valid for its qualifier.</exception>
    internal static EmbossSequenceQualifiers FromAssociated(AcdItem master, Func<AcdItem, string?> value, bool fileInput)
    {
        var q = None;
        foreach (var item in master.Assoc)
        {
            string? raw = value(item);
            if (raw is not null)
                q = Apply(q, item, raw, "", fileInput);
        }

        return q;
    }

    private static EmbossSequenceQualifiers Apply(EmbossSequenceQualifiers q, AcdItem item, string raw, string commandLine, bool fileInput = false)
    {
        if (item.Type == "integer")
        {
            if (!AcdCommandLine.TryToInt(raw, out int number))
                throw new EmbossQualifierValueException(item.Name, $"Invalid integer value '{raw}'", $"Invalid integer value '{raw}' for -{item.Name}{(item.PNum > 0 ? item.PNum.ToString(System.Globalization.CultureInfo.InvariantCulture) : "")}.", nameof(commandLine));
            switch (item.Name)
            {
                case "sbegin":
                    return q with { Begin = number };
                case "send":
                    return q with { End = number };
                case "ioffset" when fileInput:
                    return q with { Offset = number };
                case "ioffset" when number != 0:
                    throw new ArgumentException("-ioffset must be 0: a residue string has no file to start reading at an offset.", nameof(commandLine));
                default:
                    return q;
            }
        }

        if (item.Type == "boolean")
        {
            if (!AcdCommandLine.TryToBool(raw, out bool flag))
                throw new EmbossQualifierValueException(item.Name, $"Invalid Y/N value '{raw}'", $"Invalid Y/N value '{raw}' for -{item.Name}{(item.PNum > 0 ? item.PNum.ToString(System.Globalization.CultureInfo.InvariantCulture) : "")}.", nameof(commandLine));
            return item.Name switch
            {
                "sreverse" => q with { Reverse = flag },
                "slower" => q with { Lower = flag },
                "supper" => q with { Upper = flag },
                "scircular" => q with { Circular = flag },
                "snucleotide" => q with { Nucleotide = flag },
                "sprotein" => q with { Protein = flag },
                "squick" => q with { Quick = flag },
                _ => q,                                    // sask: accepted, no effect
            };
        }

        return item.Name switch
        {
            "sformat" => q with { Format = raw },
            "ufo" => q with { FeaturesUfo = raw },
            "fformat" => q with { FeaturesFormat = raw },
            "fopenfile" => q with { FeaturesFile = raw },
            "sid" => q with { EntryId = raw },
            "sdbname" => q with { DbName = raw },
            "iquery" => q with { QueryFields = raw },
            _ => q,
        };
    }

    /// <summary><c>-sid</c>: the name given to every sequence read (<c>seqin-&gt;Entryname</c>); null = not given.</summary>
    public string? EntryId { get; init; }

    /// <summary><c>-sdbname</c>: the database name given to every sequence read; null = not given.</summary>
    public string? DbName { get; init; }

    /// <summary><c>-iquery</c>: a query on the input (<c>id</c>, <c>field:value</c>, <c>{a|b}</c>); null = not given.</summary>
    public string? QueryFields { get; init; }

    /// <summary><c>-squick</c> (<c>seqin-&gt;Minimal</c>): read the identifier and the sequence only: the swissprot reader takes the simple description of the DE lines and skips the other annotation lines (B09 WP112n, F460); the other readers do not use it.</summary>
    public bool Quick { get; init; }

    /// <summary><c>-ioffset</c>: the byte position of a file where the reading starts (<see cref="ParseFile"/>); 0 = the start.</summary>
    public int Offset { get; init; }

    /// <summary><c>-ufo</c>: the feature file of the sequence (<c>[format::]file</c>; A5-8c3e, B09 F241); null = not given.</summary>
    public string? FeaturesUfo { get; init; }

    /// <summary><c>-fformat</c>: the format of the feature file; null = not given.</summary>
    public string? FeaturesFormat { get; init; }

    /// <summary><c>-fopenfile</c>: the name of the feature file; null = not given.</summary>
    public string? FeaturesFile { get; init; }

    /// <summary>True when no qualifier differs from the default.</summary>
    public bool IsDefault => Begin == 0 && End == 0 && !Reverse && !Lower && !Upper && !Circular && !Nucleotide && !Protein;
}

/// <summary>The ACD sequence types of the programs (<c>acdSetSeq</c> type attribute): the check and the repair <c>ajSeqTypeCheckIn</c> applies to an input sequence.</summary>
public enum EmbossSequenceType
{
    /// <summary><c>any</c>: no check (the first sequence of the alignment programs).</summary>
    Any,
    /// <summary><c>gapany</c>: any sequence, gap characters kept (<c>distmat</c>, <c>consambig</c>, <c>showalign</c>).</summary>
    GapAny,
    /// <summary><c>dna</c>: a nucleotide sequence; <c>U</c> reads as <c>T</c>, <c>X</c> and <c>?</c> as <c>N</c> (<c>fuzznuc</c>, <c>fuzztran</c>, <c>etandem</c>, <c>equicktandem</c>, <c>megamerger</c>).</summary>
    Dna,
    /// <summary><c>nucleotide</c>: a nucleotide sequence (the second sequence of an alignment whose first sequence is not protein).</summary>
    Nucleotide,
    /// <summary><c>protein</c>: a protein sequence (<c>fuzzpro</c>).</summary>
    Protein,
    /// <summary><c>stopprotein</c>: a protein sequence with possible stops (the second sequence of an alignment whose first sequence is protein).</summary>
    StopProtein,
}

/// <summary>
/// A sequence after the EMBOSS reader and the range / orientation of its qualifiers (<c>EmbossInputSequence.Read</c> (Alignment assembly)): <c>ajSeqTrim</c> state.
/// </summary>
/// <param name="Residues">The residues the program works on: the sequence as read, case-changed, reverse-complemented and cut to the range (<c>ajSeqGetSeqC</c> after <c>ajSeqTrim</c>).</param>
/// <param name="Offset">Residues cut from the start of the (reversed) sequence (<c>ajSeqGetOffset</c>: the program adds it to every position it reports).</param>
/// <param name="Offend">Residues cut from the end (<c>ajSeqGetOffend</c>).</param>
/// <param name="Reversed">The sequence was reverse-complemented (<c>-sreverse</c> on a nucleotide sequence): reported positions then count down from the original end.</param>
/// <param name="Full">The sequence before the range was applied (as read, case-changed, reverse-complemented): <c>Offset + Residues.Length + Offend</c> residues.</param>
/// <param name="Begin">The range start as <c>ajSeqTrim</c> saw it after the reversal (<c>seq-&gt;Begin</c>: 1-based, negative = from the end, 0 = unset).</param>
/// <param name="End">The range end as <c>ajSeqTrim</c> saw it after the reversal.</param>
/// <param name="IsNucleotide"><c>ajSeqIsNuc</c> of the sequence as the ACD processing saw it (before the range): the forced type, else the letters.</param>
/// <param name="OffsetsNotSwapped">A reversed LATER member of a <c>seqall</c> stream: the program numbers it from the other end (the offsets are not swapped when the report counts the original strand), see <c>EmbossInputKind</c>.</param>
/// <param name="Trimmed">The range was applied (a begin or an end was given and the range was not empty after clipping, <c>ajSeqTrim</c> does nothing otherwise).</param>
public sealed record EmbossSequenceView(string Residues, int Offset, int Offend, bool Reversed, string Full, int Begin, int End, bool IsNucleotide, bool Trimmed, bool OffsetsNotSwapped = false)
{
    /// <summary>
    /// The 1-based inclusive range a program reports for the window <c>Residues[position .. position + length)</c> (0-based <paramref name="position"/> in <see cref="Residues"/>): <c>Offset + position + 1 .. Offset + position + length</c>
    /// on the sequence as used, and on the ORIGINAL strand of a reversed sequence <c>start &gt; end</c> is avoided by listing the lower position first (<c>Full.Length - Offset - position - length + 1 .. Full.Length - Offset - position</c>).
    /// </summary>
    /// <param name="position">0-based start of the window in <see cref="Residues"/>.</param>
    /// <param name="length">Length of the window.</param>
    public (int Start, int End) ReportedRange(int position, int length)
    {
        if (Reversed)
        {
            int end = Full.Length - Offset - position;
            return (end - length + 1, end);
        }

        return (Offset + position + 1, Offset + position + length);
    }
}

/// <summary>The qualifiers of the report output of an EMBOSS program (<c>-rformat -raccshow -rdesshow -rscoreshow -rstrandshow -rusashow -rmaxall -rmaxseq</c>) as resolved from a command-line text; null / default = the program's own default.</summary>
/// <param name="Format"><c>-rformat</c> as typed (null = the program's default format).</param>
/// <param name="ShowAccession"><c>-raccshow</c>.</param>
/// <param name="ShowDescription"><c>-rdesshow</c>.</param>
/// <param name="ShowScore"><c>-rscoreshow</c> (null = the default, Y).</param>
/// <param name="ShowStrand"><c>-rstrandshow</c> (null = the default, Y).</param>
/// <param name="ShowUsa"><c>-rusashow</c>.</param>
/// <param name="MaxAll"><c>-rmaxall</c> (0 = no limit).</param>
/// <param name="MaxSeq"><c>-rmaxseq</c> (0 = no limit).</param>
/// <param name="FeatureOutputs">The qualifiers of the feature outputs (<c>-aoutfeat</c>, <c>-boutfeat</c>) when the text was resolved with them (<see cref="EmbossSequenceQualifiers.ParseInputsAndReport(string, string?, bool)"/>); null = none.</param>
/// <param name="Name"><c>-rname</c>: the base of the default report file name (null = not given).</param>
/// <param name="Extension"><c>-rextension</c>: the extension of the default report file name.</param>
/// <param name="Directory"><c>-rdirectory</c>: the directory of a report file whose name has no directory.</param>
public sealed record EmbossReportQualifiers(string? Format = null, bool ShowAccession = false, bool ShowDescription = false, bool? ShowScore = null, bool? ShowStrand = null, bool ShowUsa = false, int MaxAll = 0, int MaxSeq = 0, IReadOnlyList<EmbossFeatureOutQualifiers>? FeatureOutputs = null,
    string? Name = null, string? Extension = null, string? Directory = null, EmbossFeatureInQualifiers? FeatureInput = null);

/// <summary>The associated qualifiers of a FEATURES input (<c>-fformat -fopenfile -iquery -ioffset -fask -fbegin -fend -freverse -fcircular</c>) as typed; null / default = not given.</summary>
public sealed record EmbossFeatureInQualifiers(string? Format = null, string? OpenFile = null, string? Query = null, int Offset = 0, bool Ask = false, int? Begin = null, int? End = null, bool Reverse = false, bool Circular = false);

/// <summary>The qualifiers of one feature output file of an EMBOSS program.</summary>
/// <param name="Format"><c>-offormat</c> as typed (null = not given).</param>
/// <param name="OpenFile"><c>-ofopenfile</c> (the file the program opens instead of the one named on the command line; null = not given).</param>
public sealed record EmbossFeatureOutQualifiers(string? Format = null, string? OpenFile = null);

/// <summary>
/// A value of a sequence qualifier (<c>-sbegin</c>, <c>-scircular</c> ...) is not valid: the library says <c>Error: <see cref="Detail"/></c> and ends the program on the qualifier (<c>Bad value for '-<see cref="Item"/>'</c>, B09 WP112l, F458).
/// An <see cref="ArgumentException"/> for the callers of the qualifier parser of the library API.
/// </summary>
/// <param name="item">The name of the qualifier without its number.</param>
/// <param name="detail">The text after <c>Error:</c> that the library prints.</param>
/// <param name="message">The text for the API caller.</param>
/// <param name="paramName">The parameter name.</param>
public sealed class EmbossQualifierValueException(string item, string detail, string message, string? paramName) : ArgumentException(message, paramName)
{
    /// <summary>The name of the qualifier without its number.</summary>
    public string Item { get; } = item;

    /// <summary>The text the library prints after <c>Error:</c>.</summary>
    public string Detail { get; } = detail;
}
