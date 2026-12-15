// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
namespace Seqeron.Genomics.Emboss.SequenceFormats;

using System.Text;

/// <summary>The run result of a <c>seqret</c>-style output.</summary>
public static class EmbossRunResults
{
    public static EmbossRunResult From(EmbossSeqretOutput o, string stdoutName = "stdout")
    {
        var files = new Dictionary<string, string>();
        string stdout = "", stderr = "";
        if (o.SingleFiles.Count > 0)
        {
            foreach (var (k, v) in o.SingleFiles)
                files[EmbossSequencePrograms.OutfileKey(k)] = v;
        }
        else if (o.SequenceFileName == stdoutName || o.SequenceFileName == "/dev/stdout" || o.SequenceFileName.Length == 0)
        {
            stdout = o.SequenceText;
        }
        else if (o.SequenceFileName is "stderr" or "/dev/stderr")
        {
            stderr = Interleave(o);                                  // the output goes to the error stream (written after the messages that were printed before it)
            return new EmbossRunResult(stdout, stderr, o.Died ? 1 : 0, FeatureFiles(o, files));
        }
        else if (o.SequenceFileName == "/dev/null")
        {
            // the output goes to the null device: no file is left behind
        }
        else if (o.SequenceText.Length > 0 || !o.Died)
        {
            files[EmbossSequencePrograms.OutfileKey(o.SequenceFileName)] = o.SequenceText;
        }

        return new EmbossRunResult(stdout, EmbossRunResult.Join(o.Messages) + stderr, o.Died ? 1 : 0, FeatureFiles(o, files));
    }

    // the feature file of -feature (a file that stays empty exists, too)
    private static Dictionary<string, string> FeatureFiles(EmbossSeqretOutput o, Dictionary<string, string> files)
    {
        if (o.FeatureOpened)
            files[o.FeatureFileName] = o.FeatureText;
        return files;
    }

    // the messages and the text of a sequence output on the error stream in the order of the run (the text of a write comes after the messages printed before the write)
    private static string Interleave(EmbossSeqretOutput o) => InterleaveStderr(o, 0);

    /// <summary>The messages after the first <paramref name="skip"/> and the text of the sequence output written to the error stream, in the order of the run (a program that printed other things before the output was opened).</summary>
    /// <param name="o">The closed sequence output.</param>
    /// <param name="skip">The number of messages that were printed before and are not part of the result.</param>
    public static string InterleaveStderr(EmbossSeqretOutput o, int skip)
    {
        string text = o.SequenceText;
        var messages = o.Messages.Skip(skip).ToList();
        if (o.StderrMarks.Count == 0)
            return EmbossRunResult.Join(messages) + text;
        var sb = new StringBuilder();
        int done = 0;
        for (int k = 0; k < o.StderrMarks.Count; k++)
        {
            var (count, offset) = o.StderrMarks[k];
            int next = k + 1 < o.StderrMarks.Count ? o.StderrMarks[k + 1].Offset : text.Length;
            count = Math.Min(Math.Max(count - skip, done), messages.Count);
            sb.Append(EmbossRunResult.Join(messages.Skip(done).Take(count - done)));
            done = count;
            sb.Append(text, Math.Min(offset, text.Length), Math.Max(0, Math.Min(next, text.Length) - Math.Min(offset, text.Length)));
        }

        sb.Append(EmbossRunResult.Join(messages.Skip(done)));
        return sb.ToString();
    }
}
