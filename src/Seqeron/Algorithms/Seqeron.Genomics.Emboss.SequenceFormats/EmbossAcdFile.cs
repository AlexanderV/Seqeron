// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

/// <summary>The level of an ACD list entry (<c>AcdELevel</c>).</summary>
internal enum AcdLevel
{
    Appl,
    Param,
    Qual,
    Var,
    Section,
    EndSection,
}

/// <summary>
/// One entry of <c>acdList</c> (<c>AcdOAcd</c>): the application, a general qualifier, a variable (<c>today</c>, <c>acdprotein</c>, <c>variable:</c>), a section, an item with its associated qualifiers (created BEFORE the item, <see cref="Assoc"/>) ...
/// </summary>
internal sealed class AcdNode
{
    public string Name = "";
    public string Token = "";

    /// <summary>The line of the ACD file (<c>acdLineNum</c> when the entry was made: the line of the <c>type:</c> word).</summary>
    public int LineNum;

    public AcdLevel Level;

    /// <summary>The type name of an item or the keyword of the other entries (<c>application</c>, <c>variable</c>, <c>section</c>, <c>endsection</c>, <c>relations</c>).</summary>
    public string TypeName = "";

    public EmbossAcdLibrary.TypeDef? Type;
    public bool Assoc;
    public int PNum;

    /// <summary>The attributes of the type (or of the keyword), in the order of its table.</summary>
    public string[] AttrStr = [];

    /// <summary>The attributes every item has (<c>DEF_DEFAULT</c> ... <c>DEF_COMMENT</c>); null for the entries that are no items.</summary>
    public string[]? DefStr;

    /// <summary>The default value as <c>acdProcess</c> saw it (before the command line changed it).</summary>
    public string OrigStr = "";

    public bool Defined;

    /// <summary>The first associated qualifier of the item (they precede it in the list) or, for the application, of the general qualifiers.</summary>
    public AcdNode? AssocQuals;

    /// <summary>The next entry of the list (<c>acdList</c>), null at the end.</summary>
    public AcdNode? Next;

    /// <summary>The value of a variable.</summary>
    public string? ValStr;

    public bool IsQtype => Level is AcdLevel.Qual or AcdLevel.Param;
    public bool IsStype => Level is AcdLevel.Section or AcdLevel.EndSection;

    public IReadOnlyList<EmbossAcdLibrary.AttrDef> AttrTable => Type is { } t && IsQtype ? t.Attributes : EmbossAcdLibrary.KeywordAttributes(TypeName);

    /// <summary><c>DEF_DEFAULT</c> .. : an item attribute by the table index.</summary>
    internal const int DefDefault = 0, DefInfo = 1, DefPrompt = 2, DefCode = 3, DefHelp = 4, DefParameter = 5, DefStandard = 6, DefAdditional = 7, DefMissing = 8, DefValid = 9, DefExpected = 10, DefNeeded = 11, DefKnowntype = 12, DefRelations = 13;

    /// <summary>The number of default attributes the library allocates for an item (<c>nDefAttr</c>): there are 19 (the last is <c>comment</c>), 18 places; a value of <c>comment</c> is written and read behind them.</summary>
    internal const int DefPlaces = 18;

    /// <summary><c>acdAttrValue</c>: the text of an attribute (a type attribute, else an attribute of every item) without the default of the table; null when the item has no such attribute.</summary>
    public string? AttrValue(string name)
    {
        var table = AttrTable;
        int i = EmbossAcdLibrary.FindAttribute(table, name);
        if (i >= 0)
            return AttrStr[i];
        if (DefStr is not null)
        {
            i = EmbossAcdLibrary.FindAttribute(EmbossAcdLibrary.DefaultAttributes, name);
            if (i >= 0)
                return DefStr[i];
        }

        return null;
    }

    /// <summary><c>acdAttrValueStr</c>: the text of an attribute, <paramref name="dflt"/> when it is empty (<paramref name="found"/> false then).</summary>
    public string AttrValueStr(string name, string dflt, out bool found)
    {
        var table = AttrTable;
        int i = EmbossAcdLibrary.FindAttribute(table, name);
        string? v = null;
        if (i >= 0)
        {
            v = AttrStr[i];
        }
        else if (DefStr is not null)
        {
            i = EmbossAcdLibrary.FindAttribute(EmbossAcdLibrary.DefaultAttributes, name);
            if (i >= 0)
                v = DefStr[i];
        }

        found = !string.IsNullOrEmpty(v);
        return found ? v! : dflt;
    }

    public string AttrValueStr(string name, string dflt) => AttrValueStr(name, dflt, out _);
}

/// <summary>The ACD file could not be read: the messages the library prints (<c>acdError</c>: <c>Error: File &lt;file&gt; line N: ...</c>) and status 1.</summary>
public sealed class EmbossAcdFileException(IReadOnlyList<string> messages) : Exception("The ACD file of the program is not valid.")
{
    public IReadOnlyList<string> Messages { get; } = messages;
}

/// <summary>
/// The ACD file of a program read as <c>acdParse</c> reads it (<c>ajacd.c</c>; B09 WP112u, F477): the whole language (application, sections, variables, relations and every item type with its attributes, the associated qualifiers
/// that an item creates and the attributes that set their defaults), the list of <c>acdList</c> (the general qualifiers, the application, <c>today</c>, <c>acdprotein</c>) and the parameter numbers of <c>acdProcess</c>.
/// The text of an ACD file is third-party prose (owner decision O-15): it is never part of the port, it comes with the files of the run (<c>acd/&lt;program&gt;.acd</c>).
/// </summary>
internal sealed class AcdFile
{
    /// <summary>The key of the ACD text of a program in the files of a run.</summary>
    public static string Key(string program) => "acd/" + program + ".acd";

    public string Program { get; }

    /// <summary>The path of the file in the messages of the library (<c>acdFName</c>).</summary>
    public string FileName { get; }

    public List<AcdNode> List { get; } = [];
    public int ParamCount { get; private set; }

    /// <summary>The warnings printed while the file was read.</summary>
    public List<string> Warnings { get; } = [];

    private AcdFile(string program, string fileName)
    {
        Program = program;
        FileName = fileName;
    }

    public AcdNode Application => List.First(n => n.Level == AcdLevel.Appl);

    /// <summary>The ACD text of <paramref name="program"/> in the files of a run, or null.</summary>
    public static string? TextOf(string program, IReadOnlyDictionary<string, string> files) => files.TryGetValue(Key(program), out string? text) ? text : null;

    private int _keywordLine;
    private Func<string, string?> _named = _ => null;
    private string _stage = "";
    private AcdNode? _current;
    private List<(string Word, int Line)> _words = [];
    private int _pos;
    private bool _quotes;

    private Exception Error(string text)
    {
        // acdError: acdLineNum, the line of the statement that is parsed (of its `type:` word; a word that is not read as a statement is reported at the statement before it), not that of the last word read
        int line = _keywordLine > 0 || _words.Count == 0 ? _keywordLine : _words[0].Line - 1;
        return new EmbossAcdFileException([$"Error: File {FileName} line {line}: {text}"]);
    }

    private Exception ErrorAcd(AcdNode thys, string text) => new EmbossAcdFileException([$"Error: File {FileName} line {thys.LineNum}: ({thys.Name}) {text}"]);

    private static string Format(string text) => text.Replace(" \\ ", "\n", StringComparison.Ordinal);

    /// <summary>Reads the ACD text of <paramref name="program"/> (<c>ajAcdInitPV</c>: the file is cut at <c>#</c>, split into words, parsed, then <c>acdProcess</c>).</summary>
    /// <param name="fileName">The path the messages name (<c>acdFName</c>).</param>
    /// <param name="named">The variables of <c>@(value:name)</c> in the flags that are read when the file is processed (null = none).</param>
    /// <exception cref="EmbossAcdFileException">The file is not valid ACD.</exception>
    public static AcdFile Parse(string program, string text, string fileName, Func<string, string?>? named = null)
    {
        var file = new AcdFile(program, fileName);
        if (named is not null)
            file._named = named;
        file._words = [];
        int lineNo = 0;
        foreach (string raw in text.Replace("\r\n", "\n", StringComparison.Ordinal).Split('\n'))
        {
            lineNo++;
            string line = raw.TrimEnd('\r');
            int hash = line.IndexOf('#', StringComparison.Ordinal);
            if (hash >= 0)
                line = line[..hash];
            foreach (string w in line.Split([' ', '\t', '\n', '\r'], StringSplitOptions.RemoveEmptyEntries))
                file._words.Add((w, lineNo));
        }

        // the last "line" of a text that ends with a newline is empty and holds no word
        try
        {
            file.ParseWords();
            file.Process();
        }
        catch (EmbossAcdFileException e) when (file.Warnings.Count > 0)
        {
            throw new EmbossAcdFileException([.. file.Warnings, .. e.Messages]);          // the warnings are printed as the library meets them
        }

        for (int i = 0; i + 1 < file.List.Count; i++)
            file.List[i].Next = file.List[i + 1];
        return file;
    }

    private bool Next(out string word)
    {
        if (_pos < _words.Count)
        {
            word = _words[_pos].Word;
            _pos++;
            return true;
        }

        word = "";
        return false;
    }

    private bool Peek(out string word)
    {
        if (_pos < _words.Count)
        {
            word = _words[_pos].Word;
            return true;
        }

        word = "";
        return false;
    }

    private static bool IsAlpha(string s) => s.Length > 0 && s.All(char.IsAsciiLetter);
    private static bool IsAlnum(string s) => s.Length > 0 && s.All(c => c == '_' || char.IsAsciiLetterOrDigit(c));       // ajStrIsAlnum takes '_' too

    private bool NextName(out string word)
    {
        if (Next(out word))
        {
            if (word.Length == 0 || word[^1] != ':')
            {
                if (word.Length > 0 && word[0] == ':')
                    throw Error($"Found ':' at start of word '{word}'");
                if (word.Length > 1 && word.IndexOf(':', 1) >= 1)
                    throw Error($"Expected space missing after ':' in '{word}'");
                throw Error($"Expected ':' not found after '{word}'");
            }

            word = word[..^1];
            if (!IsAlpha(word))
                return false;
            word = word.ToLowerInvariant();
            return true;
        }

        return false;
    }

    private string NextLower()
    {
        if (!Next(out string w))
            return "";
        if (w != w.ToLowerInvariant())
        {
            Warnings.Add($"Warning: Automatically converting '{w}' to lower case");
            w = w.ToLowerInvariant();
        }

        return w;
    }

    private string ParseName(string keyword)
    {
        string w = NextLower();
        if (IsAlnum(w))
            return w;
        throw Error($"Bad or missing {keyword} name '{w}'");
    }

    private string ParseAlpha(string keyword)
    {
        string w = NextLower();
        if (IsAlpha(w))
            return w;
        throw Error($"Bad or missing {keyword} alphabetic name '{w}'");
    }

    // acdParseValue
    private string ParseValue()
    {
        _quotes = false;
        if (!Next(out string strp))
            throw ErrorAcd(_current!, "Unexpected end of file, attribute value not found\n");
        char first = strp[0];
        if (first is not ('"' or '\''))
            return strp;
        _quotes = true;
        char endq = first;
        strp = strp[1..];
        string result = "";
        bool done = false;
        while (!done)
        {
            if (strp.Length > 0 && strp[^1] == endq)
            {
                strp = strp[..^1];
                done = true;
            }

            if (strp.Length > 0)
                result = result.Length > 0 ? result + " " + strp : strp;
            if (!done && !Next(out strp))
                throw ErrorAcd(_current!, "Unexpected end of file, no closing quote\n");
        }

        return result;
    }

    // acdIsLeftB
    private bool IsLeftB()
    {
        if (!Peek(out string w))
            return false;
        if (w[0] == '[')
        {
            if (w.Length == 1)
                _pos++;
            else
                _words[_pos] = (w[1..], _words[_pos].Line);
            return true;
        }

        return false;
    }

    // acdIsRightB: strValue is cut when it ends with ']'
    private bool IsRightB(ref string value)
    {
        if (value.Length > 0 && !_quotes && value[^1] == ']')
        {
            value = value[..^1];
            return true;
        }

        if (!Peek(out string w))
            throw ErrorAcd(_current!, "End of file looking for ']'");
        if (w[0] == ']')
        {
            if (w.Length == 1)
                _pos++;
            else
                _words[_pos] = (w[1..], _words[_pos].Line);
            return true;
        }

        return false;
    }

    private void ParseAttributes(AcdNode acd, string keyword, string name)
    {
        if (!IsLeftB())
            throw ErrorAcd(_current!, $"Failed to find '[' for {keyword} {name}\n");
        string empty = "";
        _quotes = false;
        bool done = IsRightB(ref empty);
        while (!done)
        {
            if (!NextName(out string attr))
                throw ErrorAcd(_current!, $"Bad or missing attribute name '{attr}'");
            attr = EmbossAcdLibrary.AttributeAlias(attr);
            string value = ParseValue();
            done = IsRightB(ref value);
            string fixedValue = Format(value);
            if (_stage == "qualifier")
                SetAttribute(acd, attr, fixedValue);
            else
                SetKeywordAttribute(acd, attr, fixedValue);
        }
    }

    private void AmbiguousWarning(string text, IReadOnlyList<EmbossAcdLibrary.AttrDef> table, string name)
    {
        var found = new List<string>();
        EmbossAcdLibrary.FindAttribute(table, name, found);
        if (found.Count > 1)
            Warnings.Add($"Warning: {text} {name} ({string.Join(',', found)})");
    }

    private AcdNode? FindAssoc(AcdNode thys, string name)
    {
        AcdNode? ret = null;
        int ifound = 0;
        var ambiguous = new List<string>();
        int index = thys.AssocQuals is null ? -1 : List.IndexOf(thys.AssocQuals);
        if (index < 0)
            return null;
        for (int i = index; i < List.Count && List[i].Assoc; i++)
        {
            var pa = List[i];
            if (pa.Name.StartsWith(name, StringComparison.Ordinal))
            {
                if (pa.Name == name)
                    return pa;
                ifound++;
                ret = pa;
                ambiguous.Add(pa.Name);
            }
        }

        if (ifound == 1)
            return ret;
        if (ifound > 1)
        {
            Warnings.Add($"Warning: Ambiguous name/token '{name}' ({string.Join(',', ambiguous)})");
            throw ErrorAcd(thys, $"Attribute or qualifier '{name}' ambiguous ({string.Join(',', ambiguous)})\n");
        }

        return null;
    }

    // acdSet: an attribute of a type, an attribute of every item, or the default of an associated qualifier
    private void SetAttribute(AcdNode thys, string attrib, string value)
    {
        var attrs = thys.Type!.Attributes;
        AcdNode? aqual = thys.AssocQuals is not null ? FindAssoc(thys, attrib) : null;
        AmbiguousWarning("Ambiguous attribute", attrs, attrib);
        if (thys.DefStr is not null)
            AmbiguousWarning("Ambiguous attribute", EmbossAcdLibrary.DefaultAttributes, attrib);
        int iattr = EmbossAcdLibrary.FindAttribute(attrs, attrib);
        int idef = thys.DefStr is not null ? EmbossAcdLibrary.FindAttribute(EmbossAcdLibrary.DefaultAttributes, attrib) : -1;
        if (iattr >= 0 && idef >= 0)
            throw ErrorAcd(thys, $"Duplicate type and default attribute '{attrib}'");
        if (aqual is not null)
        {
            if (iattr >= 0)
                throw ErrorAcd(thys, $"'{attrib}' matches attribute '{attrs[iattr].Name}' and associated qualifier '{aqual.Name}'");
            if (idef >= 0)
                throw ErrorAcd(thys, $"'{attrib}' matches default attribute '{EmbossAcdLibrary.DefaultAttributes[idef].Name}' and associated qualifier '{aqual.Name}'");
        }

        if (iattr >= 0)
        {
            Append(thys.AttrStr, iattr, attrs[iattr].Multiple, value);
            return;
        }

        if (idef >= AcdNode.DefPlaces)
            throw new InvalidOperationException($"The attribute '{attrib}' of the item '{thys.Name}': the reference program writes it behind the default attributes of the item (19 names, 18 places: valgrind reports it), its result is undefined.");

        if (idef >= 0)
        {
            Append(thys.DefStr!, idef, EmbossAcdLibrary.DefaultAttributes[idef].Multiple, value);
            return;
        }

        if (aqual is not null)
        {
            aqual.DefStr![AcdNode.DefDefault] = value;
            aqual.Defined = true;
            return;
        }

        throw ErrorAcd(thys, $"Attribute '{attrib}' unknown\n");
    }

    private static void Append(string[] target, int i, bool multiple, string value)
    {
        if (multiple)
            target[i] = target[i].Length > 0 ? target[i] + "|" + value : value;
        else
            target[i] = value;
    }

    private void SetKeywordAttribute(AcdNode thys, string attrib, string value)
    {
        var attrs = EmbossAcdLibrary.KeywordAttributes(thys.TypeName);
        AcdNode? aqual = thys.AssocQuals is not null ? FindAssoc(thys, attrib) : null;
        AmbiguousWarning("Ambiguous attribute", attrs, attrib);
        int iattr = EmbossAcdLibrary.FindAttribute(attrs, attrib);
        if (aqual is not null && iattr >= 0)
            throw ErrorAcd(thys, $"'{attrib}' matches attribute '{attrs[iattr].Name}' and qualifier '{aqual.Name}'");
        if (iattr >= 0)
        {
            Append(thys.AttrStr, iattr, attrs[iattr].Multiple, value);
            return;
        }

        if (aqual is not null)
        {
            aqual.DefStr![AcdNode.DefDefault] = value;
            aqual.Defined = true;
            return;
        }

        throw ErrorAcd(thys, $"Attribute '{attrib}' unknown\n");
    }

    private AcdNode NewNode(string name, string token)
    {
        var n = new AcdNode { Name = name, Token = token, LineNum = _keywordLine };          // acdLineNum: the line of the `type:` word of the definition
        List.Add(n);
        _current = n;
        return n;
    }

    private AcdNode NewKey(string keyword, string name, AcdLevel level)
    {
        var n = NewNode(name, name);
        n.Level = level;
        n.TypeName = keyword;
        n.AttrStr = [.. EmbossAcdLibrary.KeywordAttributes(keyword).Select(_ => "")];
        return n;
    }

    private AcdNode NewQualQual(string name, string type, string dflt)
    {
        var t = EmbossAcdLibrary.FindTypeExact(type)!;
        foreach (var pa in List)
        {
            if (pa.IsStype)
                continue;
            if (!pa.Assoc && (pa.Name == name || pa.Token == name))
                throw ErrorAcd(pa, pa.Name == pa.Token ? $"Associated qualifier '{name}' clashes with '{pa.Name}' in ACD file\n" : $"Associated qualifier '{name}' clashes with '{pa.Name}'/'{pa.Token}' in ACD file\n");
        }

        var n = NewNode(name, name);
        n.Level = AcdLevel.Qual;
        n.Assoc = true;
        n.TypeName = t.Name;
        n.Type = t;
        n.AttrStr = [.. t.Attributes.Select(_ => "")];
        n.DefStr = [.. EmbossAcdLibrary.DefaultAttributes.Select(_ => "")];
        if (dflt.Length > 0)
            n.DefStr[AcdNode.DefDefault] = dflt;
        return n;
    }

    private void FindTypeIndex(string type, out EmbossAcdLibrary.TypeDef? t)
    {
        t = EmbossAcdLibrary.FindType(type, out var ambiguous);
        if (t is null)
        {
            if (ambiguous.Count > 1)
                Warnings.Add($"Warning: ambiguous type {type} ({string.Join(',', ambiguous)})");
            throw Error($"unknown type: '{type}'\n");
        }
    }

    private AcdNode NewQual(string name, string token, ref string typeName)
    {
        FindTypeIndex(typeName, out var type);
        typeName = type!.Name;
        AcdNode? firstAssoc = null;
        foreach (var q in type.Qualifiers)
        {
            var qacd = NewQualQual(q.Name, q.Type, q.Default);
            firstAssoc ??= qacd;
        }

        // acdTestUnknown: the name and the token must be new; a name that starts like a known one is reported (acdFindAcdTest)
        if (FindTest(name, token) is { } known)
            throw ErrorAcd(known, name == token ? $"Name '{name}' not unique at line {_keywordLine}\n" : $"Name/Alias '{name}'/'{token}' not unique at line {_keywordLine}\n");

        var acd = NewNode(name, token);
        acd.Level = AcdLevel.Qual;
        acd.TypeName = type.Name;
        acd.Type = type;
        acd.AttrStr = [.. type.Attributes.Select(_ => "")];
        acd.DefStr = [.. EmbossAcdLibrary.DefaultAttributes.Select(_ => "")];
        if (firstAssoc is not null)
            acd.AssocQuals = firstAssoc;
        // for the first sequence the sequence type variable is set
        if (!_proteinVarSet && type.Name is "sequence" or "seqall" or "seqset" or "seqsetall" or "features")
        {
            _proteinVarSet = true;
            var v = NewKey("variable", "acdprotein", AcdLevel.Var);
            v.ValStr = $"$({name}.protein)";
            _current = acd;
        }

        return acd;
    }

    /// <summary>
    /// <c>acdFindAcdTest</c> (B09 WP112x): the entry of the list that has the name or the token; the warnings for a name (the first seven characters of it) that starts like a known one, or a known one that starts like it, and for a
    /// name that is that of a section, of the application or of a variable.
    /// </summary>
    private AcdNode? FindTest(string name, string token)
    {
        const int Unique = 7;
        string prefName = name.Length > Unique ? name[..Unique] : name;
        string prefToken = token.Length > Unique ? token[..Unique] : token;
        bool useToken = name != token;
        AcdNode? found = null;
        void Warn(string text) => Warnings.Add($"Warning: File {FileName} line {_keywordLine}: {text}");
        foreach (var pa in List)
        {
            if (pa.IsStype || pa.Level is AcdLevel.Appl or AcdLevel.Var)
            {
                string kind = pa.Level switch { AcdLevel.Appl => "application name", AcdLevel.Var => "variable name", _ => "known section" };
                if (pa.Name == name)
                    Warn($"Qualifier '{name}' matches {kind} '{pa.Name}'");
                continue;
            }

            if (pa.Name == name)
                found = pa;
            else if (pa.Name.StartsWith(prefName, StringComparison.Ordinal))
                Warn($"Qualifier '{name}' matches start of known '{pa.Name}'");
            else if (prefName.StartsWith(pa.Name, StringComparison.Ordinal))
                Warn($"Known qualifier '{pa.Name}' matches start of '{name}'");

            if (pa.Token != pa.Name)
            {
                if (pa.Token == name)
                    found = pa;
                else if (pa.Token.StartsWith(prefName, StringComparison.Ordinal))
                    Warn($"Qualifier '{name}' matches start of known token '{pa.Token}'");
            }

            if (!useToken)
                continue;

            if (pa.Name == token)
                found = pa;
            else if (prefToken.StartsWith(pa.Name, StringComparison.Ordinal))
                Warn($"Qualifier token '{token}' matches start of known '{pa.Name}'");
            else if (pa.Name.StartsWith(prefToken, StringComparison.Ordinal))
                Warn($"Known qualifier '{pa.Name}' matches start of token '{token}'");

            if (pa.Token != pa.Name)
            {
                if (pa.Token == token)
                    found = pa;
                else if (pa.Token.StartsWith(prefToken, StringComparison.Ordinal))
                    Warn($"Qualifier token '{token}' matches start of known token '{pa.Token}'");
            }
        }

        return found;
    }

    private bool _proteinVarSet;

    private AcdNode NewAppl(string name)
    {
        AcdNode? first = null;
        foreach (var q in EmbossAcdLibrary.GeneralQualifiers)
        {
            var qacd = NewQualQual(q.Name, q.Type, q.Default);
            first ??= qacd;
        }

        var acd = NewKey("application", name, AcdLevel.Appl);
        acd.AssocQuals = first;
        return acd;
    }

    private void ParseWords()
    {
        _pos = 0;
        int count = 0;
        while (_pos < _words.Count)
        {
            // acdParse: a name that is not of letters is a statement as well (no keyword and no type): the line counter stands at its word
            bool isName = NextName(out string type);
            count++;
            _keywordLine = _words[_pos - 1].Line;          // the line of the word that was read
            // acdStage: the keywords, then the item types (a type name or an unambiguous abbreviation)
            string stage = isName ? Stage(type) : "";
            if (count == 1 && stage != "application")
                throw Error("Application definition required at start");
            switch (stage)
            {
                case "application":
                    {
                        if (count != 1)
                            throw Error("Application definition allowed only at start");
                        _stage = "application";
                        string name = ParseName("application");
                        if (name != Program)
                            throw Error($"Application name '{name}' does not match filename '{Program}'");
                        var acd = NewAppl(name);
                        ParseAttributes(acd, "application", name);
                        var today = NewKey("variable", "today", AcdLevel.Var);
                        today.ValStr = "";
                        break;
                    }

                case "qualifier":
                    {
                        _stage = "qualifier";
                        string name = ParseAlpha("qualifier");
                        string alias;
                        if (Peek(out string next) && next[0] != '[')
                        {
                            alias = NextLower();
                            if (!IsAlpha(alias))
                                throw Error($"Bad syntax qualifier alias name '{alias}'");
                        }
                        else
                        {
                            alias = name;
                        }

                        string typeName = type;
                        var acd = NewQual(name, alias, ref typeName);
                        ParseAttributes(acd, "qualifier", name);
                        break;
                    }

                case "section":
                    {
                        _stage = "section";
                        string name = ParseName("section");
                        var acd = NewKey("section", name, AcdLevel.Section);
                        if (_sections.Contains(name))
                        {
                            // acdValidSectionFull: a section name is unique within its parents
                        }

                        _sections.Push(name);
                        ParseAttributes(acd, "section", name);
                        break;
                    }

                case "endsection":
                    {
                        _stage = "endsection";
                        string name = ParseName("endsection");
                        NewKey("endsection", name, AcdLevel.EndSection);
                        if (_sections.Count == 0)
                            throw Error($"Bad endsection '{name}', not in a section");
                        string open = _sections.Pop();
                        if (open != name)
                            throw Error($"Bad endsection '{name}', current section is '{open}'");
                        break;
                    }

                case "variable":
                    {
                        _stage = "variable";
                        string name = ParseName("variable");
                        string value = ParseValue();
                        var acd = NewKey("variable", name, AcdLevel.Var);
                        acd.ValStr = value;
                        break;
                    }

                case "relations":
                    {
                        _stage = "relations";
                        ParseName("relations");
                        // acdNewRel looks the keyword up as "relation" (the table holds "relations"): acdFindKeyC reports the keywords that do NOT begin with it as ambiguous and stops the program, so no relations: entry is ever read
                        Warnings.Add("Warning: ambiguous keyword relation (application,variable,section,endsection)");
                        throw Error("unknown keyword: 'relation'\n");
                    }

                default:
                    throw Error($"Unrecognized token '{type}'\n");
            }
        }

        if (_sections.Count > 0)
        {
            var msgs = new List<string>();
            while (_sections.Count > 0)
                msgs.Add($"Error: Section '{_sections.Pop()}' has no endsection");
            // acdParse: the line counter stands behind the line of the last statement (of the word counts it has passed), not at the end of the file
            msgs.Add($"Error: File {FileName} line {_keywordLine + 1}: Unclosed sections in ACD file");
            throw new EmbossAcdFileException(msgs);
        }
    }

    private readonly Stack<string> _sections = new();

    private string Stage(string token)
    {
        string[] keywords = ["application", "variable", "relations", "section", "endsection"];
        var found = new List<string>();
        foreach (string k in keywords)
        {
            if (k == token)
                return k;
            if (k.StartsWith(token, StringComparison.Ordinal))
                found.Add(k);
        }

        var types = new List<string>();
        foreach (var t in EmbossAcdLibrary.Types)
        {
            if (t.Name == token)
                return "qualifier";
            if (t.Name.StartsWith(token, StringComparison.Ordinal))
                types.Add(t.Name);
        }

        found.AddRange(types);
        if (found.Count == 1)
            return types.Count == 1 ? "qualifier" : found[0];
        if (found.Count > 1)
            throw Error($"ambiguous acd type {token} ({string.Join(',', found)})");
        return "";
    }

    // acdProcess: the parameters are numbered, a parameter is standard unless its standard attribute says otherwise; every default is remembered (OrigStr)
    private void Process()
    {
        int n = 0;
        foreach (var pa in List)
        {
            if (pa.DefStr is not null)
                pa.OrigStr = pa.DefStr[AcdNode.DefDefault];
            if (pa.Assoc || pa.DefStr is null)
                continue;
            string flag = pa.DefStr[AcdNode.DefParameter];
            if (AcdValues.Reference.IsMatch(flag))                              // acdVarTest
                throw ErrorAcd(pa, "'parameter' attribute cannot use a variable. It is used to define the command line before values have been set");
            flag = Functions(flag);                                             // acdAttrToBool: acdAttrResolve evaluates the functions
            if (flag.Length == 0)
                continue;
            if (!ToBool(flag, out bool isparam))
            {
                if (!int.TryParse(flag, NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out int iv))
                    throw ErrorAcd(pa, $"{pa.Name}: Bad attribute boolean value parameter = {flag}\n");
                isparam = iv != 0;
            }

            if (!isparam)
                continue;
            n++;
            pa.PNum = n;
            pa.Level = AcdLevel.Param;
            string standard = pa.DefStr[AcdNode.DefStandard];
            if (!AcdValues.Reference.IsMatch(standard))
            {
                string resolved = Functions(standard);
                if (resolved.Length == 0)
                    pa.DefStr[AcdNode.DefStandard] = "Y";
                else if (!ToBool(resolved, out _) && !AcdCommandLine.TryToInt(resolved, out _))
                    throw ErrorAcd(pa, $"{pa.Name}: Bad attribute boolean value standard = {resolved}\n");
            }
            if (pa.AssocQuals is not null)
            {
                int i = List.IndexOf(pa.AssocQuals);
                for (; i < List.Count && List[i].Assoc; i++)
                    List[i].PNum = n;
            }
        }

        ParamCount = n;
    }

    // the functions @(...) of a text that holds no variable (acdVarResolve)
    private string Functions(string text)
    {
        for (var f = AcdValues.Function.Match(text); f.Success; f = AcdValues.Function.Match(text))
            text = f.Groups[1].Value + EmbossAcdFunctions.Resolve(f.Groups[2].Value, Warnings.Add, _named) + text[(f.Index + f.Length)..];
        return text;
    }

    /// <summary><c>ajStrToBool</c>.</summary>
    internal static bool ToBool(string text, out bool value) => AcdCommandLine.TryToBool(text, out value);

    /// <summary>
    /// The qualifier table of the program as <see cref="AcdProfile.Parse(string, string)"/> reads it (<c>P name pnum type</c> ...), made from the ACD text: the parser of the port and the generated table of the programs
    /// are the same data (the test of the installed ACD files compares them).
    /// </summary>
    public string ProfileTable()
    {
        var sb = new StringBuilder();
        // parameters and qualifiers in the order of the file
        foreach (var n in List)
        {
            if (n.Assoc || !n.IsQtype)
                continue;
            sb.Append(n.Level == AcdLevel.Param ? $"P {n.Name} {n.PNum} {n.TypeName}\n" : $"Q {n.Name} {n.TypeName}\n");
        }

        foreach (var n in List)
        {
            if (n.Assoc || !n.IsQtype)
                continue;
            foreach (var q in n.Type!.Qualifiers)
                sb.Append($"A {n.Name} {q.Name} {n.PNum} {q.Type}\n");
        }

        foreach (var g in EmbossAcdLibrary.GeneralQualifiers)
            sb.Append($"G {g.Name} {g.Type}\n");
        sb.Append($"H {Program}\nH today\n");
        foreach (var n in List.Where(n => n.Level == AcdLevel.Var && n.Name is not "today" and not "acdprotein"))
            sb.Append($"H {n.Name}\n");
        if (List.Any(n => n.Name == "acdprotein" && n.Level == AcdLevel.Var))
            sb.Append("H acdprotein\n");
        foreach (var n in List)
        {
            if (n.Assoc || n.IsStype || n.Name == "today" || n.Name == "acdprotein" && n.Level == AcdLevel.Var)
                continue;
            sb.Append($"N {n.Name} {n.LineNum}\n");
        }

        return sb.ToString();
    }
}
