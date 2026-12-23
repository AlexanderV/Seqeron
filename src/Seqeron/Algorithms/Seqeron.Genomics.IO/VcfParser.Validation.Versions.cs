using System.Globalization;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.IO;

// Rules of Validate that depend on the declared version: reserved key definitions, header lines (assembly,
// pedigreeDB, META, SAMPLE, PEDIGREE, ALT), and the structural variant, tandem repeat and phase-set rules of
// VCF 4.4. Sources: the VCF 4.1-4.5 specifications and EBI vcf-validator 0.10.2 (inc/vcf/file_structure.hpp,
// src/vcf/record.cpp, meta_entry.cpp, vcf*.ragel).
public static partial class VcfParser
{
    #region Reserved keys

    // vcf-validator's predefined tags, "key Number Type" (a '.' Number or Type admits any declared one). INFO SB
    // and FORMAT PP are not checked by that tool.
    private const string CommonInfo =
        "AA 1 String,AC A Integer,AF A Float,AN 1 Integer,BQ 1 Float,CIGAR A String,DB 0 Flag,DP 1 Integer," +
        "END 1 Integer,H2 0 Flag,H3 0 Flag,MQ 1 .,MQ0 1 Integer,NS 1 Integer,SOMATIC 0 Flag,VALIDATED 0 Flag," +
        "1000G 0 Flag,IMPRECISE 0 Flag,NOVEL 0 Flag,SVTYPE 1 String";

    // VCF 4.1 - 4.3 structural variant keys.
    private const string ClassicSvInfo =
        ",BKPTID . String,CICN 2 Integer,CICNADJ . Integer,CIEND 2 Integer,CILEN 2 Integer,CIPOS 2 Integer," +
        "CN 1 Integer,CNADJ . Integer,DBRIPID 1 String,DBVARID 1 String,DGVID 1 String,DPADJ . Integer," +
        "EVENT 1 String,HOMLEN . Integer,HOMSEQ . String,MATEID . String,MEINFO 4 String,METRANS 4 String," +
        "PARID 1 String,SVLEN . Integer";

    private static readonly Dictionary<string, (string Number, string Type)> ReservedInfo41 =
        ReservedKeys(CommonInfo + ClassicSvInfo);

    private static readonly Dictionary<string, (string Number, string Type)> ReservedInfo43 =
        ReservedKeys(CommonInfo + ClassicSvInfo + ",AD R Integer,ADF R Integer,ADR R Integer");

    private static readonly Dictionary<string, (string Number, string Type)> ReservedInfo44 = ReservedKeys(
        CommonInfo + ",AD R Integer,ADF R Integer,ADR R Integer,BKPTID A String,CICN . Float,CIEND . Integer," +
        "CILEN . Integer,CIPOS . Integer,CIRB . Integer,CIRUC . Float,CN A Float,DBRIPID A String," +
        "DBVARID A String,DGVID A String,EVENT A String,EVENTTYPE A String,HOMLEN A Integer,HOMSEQ A String," +
        "MATEID A String,MEINFO . String,METRANS . String,PARID A String,RB . Integer,RN A Integer," +
        "RUB . Integer,RUC . Float,RUL . Integer,RUS . String,SVCLAIM A String,SVLEN A Integer");

    private const string CommonFormat =
        "AHAP 1 Integer,CNQ 1 Float,DP 1 Integer,EC A Integer,FT 1 String,GL G Float,GP G Float,GQ 1 Integer," +
        "GT 1 String,HAP 1 Integer,HQ 2 Integer,MQ 1 Integer,NQ 1 Integer,PL G Integer,PQ 1 Integer,PS 1 Integer";

    private static readonly Dictionary<string, (string Number, string Type)> ReservedFormat41 =
        ReservedKeys(CommonFormat + ",CN 1 Integer,CNL . Float,GLE G String");

    private static readonly Dictionary<string, (string Number, string Type)> ReservedFormat43 =
        ReservedKeys(CommonFormat + ",AD R Integer,ADF R Integer,ADR R Integer,CN 1 Integer,CNL G Float,CNP G Float");

    private static readonly Dictionary<string, (string Number, string Type)> ReservedFormat44 = ReservedKeys(
        CommonFormat + ",AD R Integer,ADF R Integer,ADR R Integer,CICN 2 Float,CN 1 Float,CNL G Float," +
        "CNP G Float,PSL P String,PSO P Integer,PSQ P Integer");

    // VCF 4.5: the tables "Reserved INFO keys" and "Reserved genotype keys" and the ##INFO / ##FORMAT lines of the
    // structural variant sections. The base modification keys are in TryGetReserved.
    private static readonly Dictionary<string, (string Number, string Type)> ReservedInfo45 = ReservedKeys(
        "AA 1 String,AC A Integer,AD R Integer,ADF R Integer,ADR R Integer,AF A Float,AN 1 Integer,BQ 1 Float," +
        "CIGAR A String,DB 0 Flag,DP 1 Integer,END 1 Integer,H2 0 Flag,H3 0 Flag,MQ 1 Float,MQ0 1 Integer," +
        "NS 1 Integer,SB 4 Integer,SOMATIC 0 Flag,VALIDATED 0 Flag,1000G 0 Flag,IMPRECISE 0 Flag,NOVEL 0 Flag," +
        "SVTYPE 1 String,SVLEN A Integer,SVCLAIM A String,BKPTID A String,CICN . Float,CIEND . Integer," +
        "CILEN . Integer,CIPOS . Integer,CIRB . Integer,CIRUC . Float,CN A Float,DBRIPID A String," +
        "DBVARID A String,DGVID A String,EVENT A String,EVENTTYPE A String,HOMLEN A Integer,HOMSEQ A String," +
        "MATEID A String,MEINFO . String,METRANS . String,PARID A String,RB . Integer,RN A Integer," +
        "RUB . Integer,RUC . Float,RUL . Integer,RUS . String");

    private static readonly Dictionary<string, (string Number, string Type)> ReservedFormat45 = ReservedKeys(
        "AD R Integer,ADF R Integer,ADR R Integer,DP 1 Integer,EC A Integer,LEN 1 Integer,FT 1 String,GL G Float," +
        "GP G Float,GQ 1 Integer,GT 1 String,HQ 2 Integer,LA . Integer,LAA . Integer,LAD LR Integer," +
        "LADF LR Integer,LADR LR Integer,LEC LA Integer,LGL LG Float,LGP LG Float,LPL LG Integer," +
        "LPP LG Integer,MQ 1 Integer,PL G Integer,PP G Integer,PQ 1 Integer,PS 1 Integer,PSL P String," +
        "PSO P Integer,PSQ P Integer,CN 1 Float,CICN 2 Float,CNQ 1 Float,CNL G Float,CNP G Float," +
        "NQ 1 Integer,HAP 1 Integer,AHAP 1 Integer");

    // M[0-9]+[ACGTUN], DPM.., ADM.. and the named aliases of the ChEBI ids (VCF 4.5, base modifications).
    [GeneratedRegex("^(DP|AD)?M([0-9]+[ACGTUN]|5mC|5hmC|5fC|5caC|5hmU|5fU|5caU|6mA|8oxoG|XaoN)$")]
    private static partial Regex BaseModificationRegex();

    // The base a Number=M key is about is the last character of its ID.
    private static bool IsModificationBase(string key) => key.Length > 0 && key[^1] is 'A' or 'C' or 'G' or 'T' or 'U' or 'N';

    private static bool TryGetReserved(string fileFormat, bool info, string id, out (string Number, string Type) reserved)
    {
        reserved = default;
        if (ReservedDefinitions(fileFormat, info) is not { } table)
            return false;
        if (table.TryGetValue(id, out reserved))
            return true;
        if (info || fileFormat != "VCFv4.5" || BaseModificationRegex().Match(id) is not { Success: true } modification)
            return false;

        reserved = ("M", modification.Groups[1].Success ? "Integer" : "Float");
        return true;
    }

    // Null for versions whose definitions are not checked.
    private static Dictionary<string, (string Number, string Type)>? ReservedDefinitions(string fileFormat, bool info) =>
        fileFormat switch
        {
            "VCFv4.1" or "VCFv4.2" => info ? ReservedInfo41 : ReservedFormat41,
            "VCFv4.3" => info ? ReservedInfo43 : ReservedFormat43,
            "VCFv4.4" => info ? ReservedInfo44 : ReservedFormat44,
            "VCFv4.5" => info ? ReservedInfo45 : ReservedFormat45,
            _ => null
        };

    private static Dictionary<string, (string Number, string Type)> ReservedKeys(string table) =>
        table.Split(',').Select(e => e.Split(' '))
            .ToDictionary(e => e[0], e => (e[1], e[2]), StringComparer.Ordinal);

    // FORMAT Number values beyond integer, A, R, G and '.': P from VCF 4.4; LA, LR, LG and M from VCF 4.5.
    private static bool IsFormatOnlyNumber(string number, string fileFormat) =>
        number == "P" && IsVersionAtLeast(fileFormat, "VCFv4.4") ||
        number is "LA" or "LR" or "LG" or "M" && IsVersionAtLeast(fileFormat, "VCFv4.5");

    #endregion

    #region Structural variant types

    // "The first level type must be one of": DEL, INS, DUP, INV, CNV and, before VCF 4.4, BND. As vcf-validator,
    // only IDs with subtypes (a ':') are held to it, so that other symbolic alleles (<R>, <NON_REF>) stay free.
    private static bool HasValidSvType(string id, string fileFormat)
    {
        int colon = id.IndexOf(':');
        if (colon < 0 || !fileFormat.StartsWith("VCFv4.", StringComparison.Ordinal))
            return true;

        var type = id[..colon];
        return IsSvType(type) || type == "BND" && !IsVersionAtLeast(fileFormat, "VCFv4.4");
    }

    private static bool IsSvType(string type) => type is "DEL" or "INS" or "DUP" or "INV" or "CNV";

    // The type of a symbolic structural variant allele ("<DEL:ME:ALU>" -> "DEL"), otherwise null.
    private static string? SvTypeOf(string alt)
    {
        if (alt is not ['<', .., '>'])
            return null;

        var id = alt[1..^1];
        int colon = id.IndexOf(':');
        var type = colon < 0 ? id : id[..colon];
        return IsSvType(type) ? type : null;
    }

    #endregion

    #region Header lines

    // vcf-validator's "url" (scheme://authority...). An empty authority (file:///path, RFC 3986) is also taken.
    [GeneratedRegex(@"^[A-Za-z][^:/?#]+://([A-Za-z/]|[0-9]{1,3}(\.[0-9]{1,3}){3})")]
    private static partial Regex UrlRegex();

    // vcf-validator's "identifier": letters, digits, . _ - +, not punctuation only.
    [GeneratedRegex(@"^[0-9A-Za-z._+-]*[0-9A-Za-z][0-9A-Za-z._+-]*$")]
    private static partial Regex IdentifierRegex();

    // One entry of META Values=[a, b]: no white space, comma or angle bracket.
    [GeneratedRegex(@"^\[[^\s,<>\[\]]+(, ?[^\s,<>\[\]]+)*\]$")]
    private static partial Regex MetaValuesRegex();

    private sealed partial class HeaderValidation
    {
        private bool PedigreeWithoutId => fileFormat is "VCFv4.1" or "VCFv4.2";

        // ##META=<ID=...,Type=String,Number=.,Values=[...]> (§1.4.8); the order of the fields is free here, as the
        // specification's example writes Type before Number.
        private void CheckMetaLine(string id, Dictionary<string, MetaAttribute> attributes)
        {
            bool hasNumber = Require("META", id, attributes, "Number");
            bool hasType = Require("META", id, attributes, "Type");
            bool hasValues = Require("META", id, attributes, "Values");

            if (hasNumber && attributes["Number"].Value != ".")
                Add(VcfDiagnosticKind.InvalidMetaValue, id, $"##META '{id}' has Number=.");
            if (hasType && attributes["Type"].Value != "String")
                Add(VcfDiagnosticKind.InvalidMetaValue, id, $"##META '{id}' has Type=String.");
            if (hasValues && !MetaValuesRegex().IsMatch(attributes["Values"].Value))
                Add(VcfDiagnosticKind.InvalidMetaValue, id, $"##META '{id}' Values must be a [a, b] list.");
        }

        // vcf-validator: the ID is an identifier; VCF 4.1 / 4.2 lines also have Genomes, Mixture and Description.
        private void CheckSampleLine(string id, Dictionary<string, MetaAttribute> attributes)
        {
            if (!IdentifierRegex().IsMatch(id))
                Add(VcfDiagnosticKind.InvalidMetaValue, id, $"SAMPLE ID '{id}' is not an identifier.");

            if (fileFormat is "VCFv4.1" or "VCFv4.2")
            {
                Require("SAMPLE", id, attributes, "Genomes");
                Require("SAMPLE", id, attributes, "Mixture");
                Require("SAMPLE", id, attributes, "Description");
            }
        }

        // §1.4.9: ID with Original, Father and Mother, or Name_N (4.3+); VCF 4.1 / 4.2: genome=identifier pairs.
        // Further fields are allowed from 4.3 ("extra fields can be included after the default fields").
        private void CheckPedigree(Dictionary<string, MetaAttribute> attributes)
        {
            bool pairs = PedigreeWithoutId;
            var id = attributes.TryGetValue("ID", out var idAttribute) ? idAttribute.Value : "PEDIGREE";
            foreach (var (name, attribute) in attributes)
            {
                if ((pairs || name is "ID" or "Original" or "Father" or "Mother" || IsNameN(name)) &&
                    !IdentifierRegex().IsMatch(attribute.Value))
                {
                    Add(VcfDiagnosticKind.InvalidMetaValue, id, $"PEDIGREE {name}='{attribute.Value}' is not an identifier.");
                }
            }

            if (IsVersionAtLeast(fileFormat, "VCFv4.3") && !attributes.ContainsKey("Original") &&
                !(attributes.ContainsKey("Father") && attributes.ContainsKey("Mother")) &&
                !attributes.Keys.Any(IsNameN))
            {
                Add(VcfDiagnosticKind.MissingMetaAttribute, id, "##PEDIGREE needs Original, Father and Mother, or Name_N.");
            }
        }

        private static bool IsNameN(string name) =>
            name.StartsWith("Name_", StringComparison.Ordinal) && name.Length > 5 && name.Skip(5).All(char.IsAsciiDigit);
    }

    #endregion

    #region Structural variant and phase-set records (VCF 4.4)

    // IUPAC nucleotide codes (RUS).
    [GeneratedRegex("^[ACGTURYSWKMBDHVNacgturyswkmbdhvn]+$")]
    private static partial Regex IupacRegex();

    private sealed partial class ValidationContext
    {
        private void AddStructural(string field, string message) =>
            Add(VcfDiagnosticKind.InvalidStructuralVariant, field, message);

        private static bool IsBreakend(string alt) =>
            alt.Contains('[') || alt.Contains(']') || alt.Length > 1 && (alt[0] == '.' || alt[^1] == '.');

        // The values of an INFO field; null when the key is absent, has no value or is the single missing '.'.
        private static string[]? Values(Dictionary<string, string?> info, string key) =>
            info.TryGetValue(key, out var value) && value is not (null or ".") ? value.Split(',') : null;

        private static double? Number(string value) =>
            double.TryParse(value, NumberStyles.Float, CultureInfo.InvariantCulture, out double number) ? number : null;

        // AA: vcf-validator's pattern is printable characters without ',', ';' and '=' (a ',' is already a matter of
        // Number=1). VCF 4.1 / 4.2: "no white-space" in INFO. A literal '=' in other values is not reported, although
        // the specification excludes it: vcf-validator's passing corpus and htslib take it.
        private void CheckInfoCharacters(string key, string value)
        {
            if (key == "AA" && value.Contains('='))
                Add(VcfDiagnosticKind.InvalidCharacter, key, "INFO 'AA' has '=' in its value.");
            if (_version is "VCFv4.1" or "VCFv4.2" && value.Any(char.IsWhiteSpace))
                Add(VcfDiagnosticKind.InvalidCharacter, key, $"INFO '{key}' has white space in its value.");
        }

        // "Value should be one of DEL, INS, DUP, INV, CNV, BND" (vcf-validator, every version); '.' is missing.
        private void CheckSvType(Dictionary<string, string?> info)
        {
            if (info.TryGetValue("SVTYPE", out var type) && type is not (null or ".") && !IsSvType(type) && type != "BND")
                AddStructural("SVTYPE", $"SVTYPE '{type}' is not DEL, INS, DUP, INV, CNV or BND.");
        }

        // VCF 4.1 - 4.3: SVLEN is the "difference in length between REF and ALT alleles", positive for longer ALT
        // alleles and negative for shorter ones. As vcf-validator: one value per ALT, checked for base alleles and
        // for the sign of <INS>, <DUP> and <DEL>. A '.' value is missing.
        private void CheckSvLengthDifference(string reference, string[] alts, Dictionary<string, string?> info)
        {
            if (Values(info, "SVLEN") is not { } lengths || lengths.Length != alts.Length)
                return;

            for (int i = 0; i < alts.Length; i++)
            {
                if (!TryInteger(lengths[i], out long length))
                    continue;

                if (BasesRegex().IsMatch(alts[i]))
                {
                    if (length != alts[i].Length - reference.Length)
                        AddStructural("SVLEN", $"SVLEN {length} of allele {alts[i]} is not len(ALT) - len(REF) = {alts[i].Length - reference.Length}.");
                }
                else if (SvTypeOf(alts[i]) is "INS" or "DUP" ? length < 0 : SvTypeOf(alts[i]) == "DEL" && length > 0)
                {
                    AddStructural("SVLEN", $"SVLEN {length} has the wrong sign for allele {alts[i]}.");
                }
            }
        }

        // "For precise variants, END is POS + length of REF allele - 1". Records do not say that they are precise, and
        // vcf-validator's passing corpus has other END values, so before 4.5 the rule applies as in vcf-validator:
        // with IMPRECISE=0 (from 4.4, where symbolic alleles have their own END, only for spelled-out alleles).
        // VCF 4.5: END, when present, "must be set to the maximum end reference position" of REF, POS + SVLEN of the
        // symbolic structural variants and the FORMAT LEN blocks of <*>.
        private void CheckEnd(long position, string[] fields, string[] alts, Dictionary<string, string?> info)
        {
            if (Values(info, "END") is not [var text] || !TryInteger(text, out long end))
                return;

            long referenceEnd = position + fields[3].Length - 1;
            if (!_localAlleles)
            {
                if (info.TryGetValue("IMPRECISE", out var imprecise) && imprecise == "0" && end != referenceEnd &&
                    (!_structuralVariantRules || alts.All(a => BasesRegex().IsMatch(a))))
                {
                    AddStructural("END", $"END {end} of a precise variant is not POS + len(REF) - 1 = {referenceEnd}.");
                }

                return;
            }

            if (LongestEnd(position, referenceEnd, fields, alts, info) is long expected && end != expected)
                AddStructural("END", $"END {end} is not {expected}, the end of the longest allele.");
        }

        // Null when an allele leaves its end open (breakends, other symbolic alleles, a missing SVLEN or LEN).
        private static long? LongestEnd(
            long position, long referenceEnd, string[] fields, string[] alts, Dictionary<string, string?> info)
        {
            long longest = referenceEnd;
            var lengths = Values(info, "SVLEN");
            for (int i = 0; i < alts.Length; i++)
            {
                if (alts[i] == "*" || BasesRegex().IsMatch(alts[i]) || SvTypeOf(alts[i]) == "INS")
                    continue;

                if (alts[i] == "<*>")
                {
                    int len = fields.Length > 8 ? Array.IndexOf(fields[8].Split(':'), "LEN") : -1;
                    bool any = false;
                    for (int s = 9; len >= 0 && s < fields.Length; s++)
                    {
                        var values = fields[s].Split(':');
                        if (len < values.Length && TryInteger(values[len], out long block) && block is > 0 and <= int.MaxValue)
                        {
                            longest = Math.Max(longest, position + block - 1);
                            any = true;
                        }
                    }

                    if (!any)
                        return null;
                }
                else if (SvTypeOf(alts[i]) != null && lengths != null && i < lengths.Length &&
                         TryInteger(lengths[i], out long length) && length is >= -int.MaxValue and <= int.MaxValue)
                {
                    longest = Math.Max(longest, position + Math.Abs(length));
                }
                else
                {
                    return null;
                }
            }

            return longest;
        }

        private static bool TryInteger(string value, out long number) =>
            long.TryParse(value, NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out number);

        // VCF 4.5 local alleles: LAA lists distinct ALT indices, is present whenever a local-allele field has a value
        // and precedes every field but GT. Returns their number, or null when it cannot be told.
        private int? CheckLocalAlleles(string[] keys, string[] values, int altCount, int sample)
        {
            void Broken(string message) =>
                Add(VcfDiagnosticKind.InvalidGenotype, "LAA", message, sample: sample);

            bool HasValue(int k) => k < values.Length && values[k].Split(',').Any(v => v is not ("" or "."));

            int laa = Array.IndexOf(keys, "LAA");
            bool used = Enumerable.Range(0, keys.Length).Any(k =>
                _format.TryGetValue(keys[k], out var d) && d.Number is "LA" or "LR" or "LG" && HasValue(k));
            if (laa < 0 || laa >= values.Length)
            {
                if (used)
                    Broken("A local-allele field needs LAA.");
                return null;
            }

            if (laa != (keys[0] == "GT" ? 1 : 0))
                Broken("LAA precedes every field but GT.");
            if (values[laa] is "" or ".")
                return 0;

            var seen = new HashSet<int>();
            foreach (var item in values[laa].Split(','))
            {
                if (!int.TryParse(item, NumberStyles.None, CultureInfo.InvariantCulture, out int index) ||
                    index < 1 || index > altCount || !seen.Add(index))
                {
                    Broken($"LAA '{values[laa]}' is not a list of distinct 1-based ALT indices.");
                    return null;
                }
            }

            return seen.Count;
        }

        private void CheckStructuralVariants(string[] alts, Dictionary<string, string?> info, string[] formatKeys)
        {
            var types = Array.ConvertAll(alts, SvTypeOf);
            CheckSvLength(alts, types, info, formatKeys);
            CheckSvClaim(alts, types, info);
            CheckIntervals(alts, types, info);
            CheckTandemRepeats(alts, info);

            if (formatKeys.Contains("CICN") && !formatKeys.Contains("CN"))
                AddStructural("CICN", "FORMAT CICN is used only with CN.");
        }

        // "SVLEN must be specified for symbolic structural variant alleles" (as vcf-validator, the INFO key must be
        // present; a '.' value is taken); with FORMAT CN, "all <CNV>, <DEL> and <DUP> alleles must have the same
        // SVLEN".
        private void CheckSvLength(string[] alts, string?[] types, Dictionary<string, string?> info, string[] formatKeys)
        {
            if (types.Any(t => t != null) && !info.ContainsKey("SVLEN"))
                AddStructural("SVLEN", "A symbolic structural variant allele needs INFO SVLEN.");

            var lengths = Values(info, "SVLEN");
            if (lengths == null || lengths.Length != alts.Length || !formatKeys.Contains("CN"))
                return;

            if (lengths.Where((length, i) => types[i] is "CNV" or "DEL" or "DUP" && length != ".").Distinct().Count() > 1)
                AddStructural("SVLEN", "With FORMAT CN, all CNV, DEL and DUP alleles need the same SVLEN.");
        }

        // SVCLAIM: D, J or DJ for DEL / DUP (required); D for CNV; J or DJ for INS / INV; J for breakends; '.' for
        // other symbolic alleles (vcf-validator).
        private void CheckSvClaim(string[] alts, string?[] types, Dictionary<string, string?> info)
        {
            var claims = Values(info, "SVCLAIM");
            for (int i = 0; i < alts.Length; i++)
            {
                var claim = claims != null && i < claims.Length ? claims[i] : ".";
                bool valid = types[i] switch
                {
                    "DEL" or "DUP" => claim is "D" or "J" or "DJ",
                    "CNV" => claim is "D" or ".",
                    "INS" or "INV" => claim is "J" or "DJ" or ".",
                    _ when IsBreakend(alts[i]) => claim is "J" or ".",
                    _ when alts[i].StartsWith('<') && alts[i] != "<*>" => claim == ".",
                    _ => true
                };
                if (!valid)
                    AddStructural("SVCLAIM", $"SVCLAIM '{claim}' is not allowed for allele {alts[i]}.");
            }
        }

        // CIPOS, CIEND, CILEN, CICN: two values per ALT; MEINFO, METRANS: four. CIPOS intervals (and CIEND of
        // symbolic structural variants) span 0.
        private void CheckIntervals(string[] alts, string?[] types, Dictionary<string, string?> info)
        {
            if (alts.Length == 0)
                return;

            foreach (var (key, perAllele) in new[]
                     { ("CIPOS", 2), ("CIEND", 2), ("CILEN", 2), ("CICN", 2), ("MEINFO", 4), ("METRANS", 4) })
            {
                if (Values(info, key) is not { } values)
                    continue;

                if (values.Length != perAllele * alts.Length)
                    AddStructural(key, $"{key} needs {perAllele} values per ALT allele.");

                for (int i = 0; key is "CIPOS" or "CIEND" && i < values.Length; i++)
                {
                    if (key == "CIEND" && (i / 2 >= types.Length || types[i / 2] == null))
                        continue;
                    CheckBound(key, values[i], lower: i % 2 == 0);
                }
            }
        }

        private void CheckBound(string key, string value, bool lower)
        {
            if (Number(value) is double bound && (lower ? bound > 0 : bound < 0))
                AddStructural(key, $"{key} {(lower ? "lower" : "upper")} bound {value} does not span 0.");
        }

        // RN repeat sequences per allele ('.' is 0; without RN, 1 for <CNV:TR>) size RUS, RUL, RUC and RB; CIRUC
        // and CIRB hold two values per RUC / RB value; RUB holds sum(RUC) values.
        private void CheckTandemRepeats(string[] alts, Dictionary<string, string?> info)
        {
            int repeatAlleles = alts.Count(a => a == "<CNV:TR>");
            if (repeatAlleles > 0 && !info.ContainsKey("RUS") && !info.ContainsKey("RUL"))
                AddStructural("RUS", "A <CNV:TR> record needs RUS or RUL.");

            long sequences = Values(info, "RN") is { } rn
                ? rn.Sum(v => int.TryParse(v, NumberStyles.None, CultureInfo.InvariantCulture, out int n) ? (long)n : 0)
                : repeatAlleles;

            var units = Values(info, "RUS");
            var unitLengths = Values(info, "RUL");
            var counts = Values(info, "RUC");
            var bases = Values(info, "RB");
            foreach (var (key, values) in new[] { ("RUS", units), ("RUL", unitLengths), ("RUC", counts), ("RB", bases) })
            {
                if (values != null && values.Length != sequences)
                    AddStructural(key, $"{key} has {values.Length} values; RN gives {sequences}.");
            }

            for (int i = 0; units != null && i < units.Length; i++)
            {
                // "." and the empty string are missing values of a list of strings.
                if (units[i] is "" or ".")
                    continue;
                if (!IupacRegex().IsMatch(units[i]))
                    AddStructural("RUS", $"RUS '{units[i]}' is not a string of IUPAC nucleotide codes.");
                else if (unitLengths != null && i < unitLengths.Length && Number(unitLengths[i]) is double length &&
                         length != units[i].Length)
                    AddStructural("RUL", $"RUL {unitLengths[i]} is not the length of RUS '{units[i]}'.");
            }

            CheckRepeatInterval(info, "CIRUC", counts);
            CheckRepeatInterval(info, "CIRB", bases);
            CheckRepeatBases(info, counts);
        }

        private void CheckRepeatInterval(Dictionary<string, string?> info, string key, string[]? estimates)
        {
            if (Values(info, key) is not { } values)
                return;

            if (estimates != null && values.Length != 2 * estimates.Length)
                AddStructural(key, $"{key} needs two values for each {(key == "CIRB" ? "RB" : "RUC")} value.");

            for (int i = 0; i < values.Length; i++)
            {
                if (values[i] == ".")
                    continue;
                if (estimates == null || i / 2 >= estimates.Length || estimates[i / 2] == ".")
                    AddStructural(key, $"{key} value {values[i]} has no {(key == "CIRB" ? "RB" : "RUC")} value.");
                CheckBound(key, values[i], lower: i % 2 == 0);
            }
        }

        private void CheckRepeatBases(Dictionary<string, string?> info, string[]? counts)
        {
            if (!info.ContainsKey("RUB"))
                return;

            if (counts == null)
            {
                AddStructural("RUB", "RUB needs RUC.");
                return;
            }

            double units = 0;
            foreach (var count in counts)
            {
                if (count == ".")
                    continue;
                if (Number(count) is not double number || number != Math.Floor(number))
                {
                    AddStructural("RUC", $"With RUB, RUC '{count}' must be an integer.");
                    return;
                }

                units += number;
            }

            if (Values(info, "RUB") is { } values && values.Length != units)
                AddStructural("RUB", $"RUB has {values.Length} values; RUC gives {units}.");
        }

        // PSL: '.' for unphased alleles, never together with a PS value; PSO and PSQ: '.' where PSL is missing
        // (vcf-validator). The number of values (Number=P) is the ploidy.
        private void CheckPhasing(string[] keys, string[] values, int sample)
        {
            int psl = Array.IndexOf(keys, "PSL");
            var genotype = values[0];
            var phaseSets = psl >= 0 && psl < values.Length && values[psl] != "." ? values[psl].Split(',') : null;

            // An implicit first phasing indicator is '/' if any indicator is '/', otherwise '|'.
            var phased = new List<bool>();
            for (int i = genotype is ['/' or '|', ..] ? 0 : -1; i < genotype.Length; i++)
            {
                if (i < 0)
                    phased.Add(!genotype.Contains('/'));
                else if (genotype[i] is '/' or '|')
                    phased.Add(genotype[i] == '|');
            }

            for (int k = 1; k < keys.Length && k < values.Length; k++)
            {
                if (keys[k] is not ("PSL" or "PSO" or "PSQ") || values[k] == ".")
                    continue;

                var items = values[k].Split(',');
                if (items.Length != phased.Count && !_format.ContainsKey(keys[k]))
                    Add(VcfDiagnosticKind.ValueCount, keys[k], $"'{keys[k]}' needs one value per GT allele.", sample: sample);

                for (int i = 0; i < items.Length; i++)
                {
                    if (items[i] == ".")
                        continue;
                    if (keys[k] == "PSL" && i < phased.Count && !phased[i])
                        Add(VcfDiagnosticKind.InvalidPhasing, "PSL", $"Unphased allele {i + 1} has a phase set.", sample: sample);
                    else if (keys[k] != "PSL" && psl >= 0 && (phaseSets == null || i >= phaseSets.Length || phaseSets[i] == "."))
                        Add(VcfDiagnosticKind.InvalidPhasing, keys[k], $"'{keys[k]}' value {items[i]} has no PSL.", sample: sample);
                }
            }

            int ps = Array.IndexOf(keys, "PS");
            if (phaseSets != null && phaseSets.Any(v => v != ".") && ps >= 0 && ps < values.Length && values[ps] != ".")
                Add(VcfDiagnosticKind.InvalidPhasing, "PSL", "A genotype cannot have both PS and PSL.", sample: sample);
        }
    }

    #endregion
}
