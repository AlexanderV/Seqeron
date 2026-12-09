using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>The coding of one position of a NEXUS <c>standard</c> data matrix (<c>Bio.Nexus.StandardData</c>): <c>t</c> is <c>std</c>, <c>multi</c> (<c>(01)</c>) or <c>uncer</c> (<c>{01}</c>) and <c>d</c> the states.</summary>
public sealed record NexusCoding(string Type, IReadOnlyList<char> Data);

/// <summary>
/// <c>Bio.Nexus.StandardData.StandardData</c> of Biopython 1.88: the sequence of a NEXUS matrix of <c>datatype=standard</c> as a list of codings (<c>(ab)</c> multistate, <c>{ab}</c> uncertain). <see cref="Count"/> is
/// <c>len()</c>, <see cref="ToString"/> is <c>str()</c>.
/// </summary>
public sealed class NexusStandardData
{
    private readonly List<NexusCoding> _data = [];

    /// <summary>Codes the text.</summary>
    /// <exception cref="NexusException">A closing <c>)</c> or <c>}</c> without opening ("Improper character ) at position 3 of a coding sequence.").</exception>
    public NexusStandardData(string data)
    {
        ArgumentNullException.ThrowIfNull(data);
        bool multi = false;
        bool uncertain = false;
        string type = "std";
        var states = new List<char>();
        for (int pos = 0; pos < data.Length; pos++)
        {
            char coding = data[pos];
            if (multi)
            {
                if (coding == ')')
                {
                    multi = false;
                }
                else
                {
                    states.Add(coding);
                    continue;
                }
            }
            else if (uncertain)
            {
                if (coding == '}')
                {
                    uncertain = false;
                }
                else
                {
                    states.Add(coding);
                    continue;
                }
            }
            else if (coding == '(')
            {
                multi = true;
                type = "multi";
                continue;
            }
            else if (coding == '{')
            {
                uncertain = true;
                type = "uncer";
                continue;
            }
            else if (coding is ')' or '}')
            {
                throw new NexusException($"Improper character {coding} at position {pos} of a coding sequence.");
            }
            else
            {
                states.Add(coding);
            }

            _data.Add(new NexusCoding(type, states));
            type = "std";
            states = [];
        }
    }

    /// <summary><c>len(coding)</c>: the number of positions.</summary>
    public int Count => _data.Count;

    /// <summary><c>coding[i]</c>: the position (<c>raw()</c> is <see cref="Raw"/>).</summary>
    public NexusCoding this[int index] => _data[index];

    /// <summary><c>coding.raw()</c>.</summary>
    public IReadOnlyList<NexusCoding> Raw => _data;

    /// <summary><c>coding + other</c>: Python's <c>StandardData</c> has no <c>__add__</c> (a <c>TypeError</c>).</summary>
    internal static NexusStandardData Add() => throw new PythonTypeErrorException("unsupported operand type(s) for +=: 'StandardData' and 'StandardData'");

    /// <summary><c>str(coding)</c>.</summary>
    public override string ToString()
    {
        var sb = new StringBuilder();
        foreach (var c in _data)
        {
            if (c.Type == "multi")
                sb.Append('(').Append(string.Concat(c.Data)).Append(')');
            else if (c.Type == "uncer")
                sb.Append('{').Append(string.Concat(c.Data)).Append('}');
            else
                sb.Append(c.Data[0]);
        }

        return sb.ToString();
    }
}
