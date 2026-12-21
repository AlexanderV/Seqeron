namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The HTML entities that the title of a FASTA defline goes through in <c>blastp 2.12.0</c> (the toolkit's <c>NStr::HtmlDecode</c>, MEASURED from the program on our own inputs by
/// <c>scripts/alignment/generate_blastp_identifier_oracle.py</c>, group <c>identifier_titles</c>): <c>&amp;amp; &amp;lt; &amp;gt; &amp;quot; &amp;apos;</c>, the HTML 4 entities of the characters 160 .. 255 (the program prints them as the
/// single Latin-1 character), numeric references <c>&amp;#N;</c> / <c>&amp;#xH;</c>; a reference to a character above 255 (the other HTML 4 entities and numeric references) makes the XML writer fail: the program refuses the query.
/// The entities <c>&amp;Xi;</c> and <c>&amp;xi;</c> are not decoded (a quirk of the table). A reference to 0 becomes a NUL character that ends the title the program prints, a control character other than tab, line feed and carriage return is printed as '#'.
/// </summary>
internal static class BlastHtmlEntities
{
    private const string Latin1Names =
        "nbsp:160 iexcl:161 cent:162 pound:163 curren:164 yen:165 brvbar:166 sect:167 uml:168 copy:169 " +
        "ordf:170 laquo:171 not:172 shy:173 reg:174 macr:175 deg:176 plusmn:177 sup2:178 sup3:179 acute:180 " +
        "micro:181 para:182 middot:183 cedil:184 sup1:185 ordm:186 raquo:187 frac14:188 frac12:189 frac34:190 " +
        "iquest:191 Agrave:192 Aacute:193 Acirc:194 Atilde:195 Auml:196 Aring:197 AElig:198 Ccedil:199 " +
        "Egrave:200 Eacute:201 Ecirc:202 Euml:203 Igrave:204 Iacute:205 Icirc:206 Iuml:207 ETH:208 Ntilde:209 " +
        "Ograve:210 Oacute:211 Ocirc:212 Otilde:213 Ouml:214 times:215 Oslash:216 Ugrave:217 Uacute:218 " +
        "Ucirc:219 Uuml:220 Yacute:221 THORN:222 szlig:223 agrave:224 aacute:225 acirc:226 atilde:227 " +
        "auml:228 aring:229 aelig:230 ccedil:231 egrave:232 eacute:233 ecirc:234 euml:235 igrave:236 " +
        "iacute:237 icirc:238 iuml:239 eth:240 ntilde:241 ograve:242 oacute:243 ocirc:244 otilde:245 ouml:246 " +
        "divide:247 oslash:248 ugrave:249 uacute:250 ucirc:251 uuml:252 yacute:253 thorn:254 yuml:255";

    private const string RefusedNames =
        "Alpha Beta Chi Dagger Delta Epsilon Eta Gamma Iota Kappa Lambda Mu Nu OElig Omega Omicron Phi Pi " +
        "Prime Psi Rho Scaron Sigma Tau Theta Upsilon Yuml Zeta alefsym alpha and ang asymp bdquo beta bull " +
        "cap chi circ clubs cong crarr cup dArr dagger darr delta diams empty emsp ensp epsilon equiv eta " +
        "euro exist fnof forall frasl gamma ge hArr harr hearts hellip image infin int iota isin kappa lArr " +
        "lambda lang larr lceil ldquo le lfloor lowast loz lrm lsaquo lsquo mdash minus mu nabla ndash ne ni " +
        "notin nsub nu oelig oline omega omicron oplus or otimes part permil perp phi pi piv prime prod prop " +
        "psi rArr radic rang rarr rceil rdquo real rfloor rho rlm rsaquo rsquo sbquo scaron sdot sigma sigmaf " +
        "sim spades sub sube sum sup supe tau there4 theta thetasym thinsp tilde trade uArr uarr upsih " +
        "upsilon weierp zeta zwj zwnj";

    private static readonly Lazy<Dictionary<string, int>> Latin1 = new(() => Latin1Names.Split(' ', StringSplitOptions.RemoveEmptyEntries).Select(x => x.Split(':')).ToDictionary(x => x[0], x => int.Parse(x[1], System.Globalization.CultureInfo.InvariantCulture), StringComparer.Ordinal));

    private static readonly Lazy<HashSet<string>> Refused = new(() => new HashSet<string>(RefusedNames.Split(' ', StringSplitOptions.RemoveEmptyEntries), StringComparer.Ordinal));

    /// <summary>The character that stands for a character above 255 in a decoded title: the XML writer of the program cannot print it (see <see cref="Unprintable"/>).</summary>
    internal const char UnprintableMark = '\uFFFF';

    /// <summary>True when the decoded <paramref name="text"/> holds a character that the XML writer of the program cannot print: the program fails (message on stderr, a truncated report) when such a title is written.</summary>
    internal static bool Unprintable(string text) => text.Contains(UnprintableMark, StringComparison.Ordinal);

    /// <summary>Decodes the entities of <paramref name="text"/>; an entity of a character above 255 becomes <see cref="UnprintableMark"/> (the program stops only when it writes that title).</summary>
    internal static string Decode(string text)
    {
        if (!text.Contains('&', StringComparison.Ordinal))
            return text;
        var sb = new System.Text.StringBuilder(text.Length);
        int i = 0;
        while (i < text.Length)
        {
            char c = text[i];
            if (c != '&')
            {
                sb.Append(c);
                i++;
                continue;
            }

            int semi = text.IndexOf(';', i + 1);
            if (semi < 0)
            {
                sb.Append(c);
                i++;
                continue;
            }

            string entity = text[(i + 1)..semi];
            int code = Resolve(entity);
            if (code == -1)
            {
                sb.Append(c);
                i++;
                continue;
            }

            sb.Append(PrintedCharacter(code));
            i = semi + 1;
        }

        return sb.ToString();
    }

    // a control character other than tab, line feed and carriage return is printed as '#'; the NUL stays (it ends the title)
    private static char PrintedCharacter(int code)
    {
        if (code is 0 or 9 or 10 or 13 || code >= 32)
            return (char)code;
        return '#';
    }

    // the character of an entity name or numeric reference (without '&' and ';'); -1 when it is no entity
    private static int Resolve(string entity)
    {
        if (entity.Length == 0)
            return -1;
        if (entity[0] == '#')
        {
            bool hex = entity.Length > 1 && entity[1] == 'x';
            string digits = entity[(hex ? 2 : 1)..];
            if (digits.Length == 0 || !digits.All(hex ? char.IsAsciiHexDigit : char.IsAsciiDigit))
                return -1;
            if (digits.Length > 12 || !long.TryParse(digits, hex ? System.Globalization.NumberStyles.AllowHexSpecifier : System.Globalization.NumberStyles.None, System.Globalization.CultureInfo.InvariantCulture, out long value) || value > 255)
                return UnprintableMark;
            return (int)value;
        }

        switch (entity)
        {
            case "amp": return '&';
            case "lt": return '<';
            case "gt": return '>';
            case "quot": return '"';
            case "apos": return '\'';
        }

        if (Latin1.Value.TryGetValue(entity, out int latin))
            return latin;
        return Refused.Value.Contains(entity) ? UnprintableMark : -1;
    }
}
