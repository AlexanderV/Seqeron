// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
namespace Seqeron.Genomics.Emboss.SequenceFormats;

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
            stderr = o.SequenceText;                                 // the output goes to the error stream (written after the messages that were printed before it)
        }
        else if (o.SequenceFileName == "/dev/null")
        {
            // the output goes to the null device: no file is left behind
        }
        else if (o.SequenceText.Length > 0 || !o.Died)
        {
            files[EmbossSequencePrograms.OutfileKey(o.SequenceFileName)] = o.SequenceText;
        }

        if (o.FeatureOpened)
            files[o.FeatureFileName] = o.FeatureText;                // the feature file of -feature (a file that stays empty exists, too)

        return new EmbossRunResult(stdout, EmbossRunResult.Join(o.Messages) + stderr, o.Died ? 1 : 0, files);
    }
}
