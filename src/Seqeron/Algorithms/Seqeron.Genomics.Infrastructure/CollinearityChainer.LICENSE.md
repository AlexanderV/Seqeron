# Provenance and licence - `CollinearityChainer.cs`

**Used by:** `ChromosomeAnalyzer.FindSyntenyBlocks`, `FindCollinearBlocks`, `FindCollinearBlocksWithinGenome`, `AlignCollinearBlocks`,
`FindTandemPairs` (CHROM-SYNT-001); `ComparativeGenomics.FindSyntenicBlocks*` and `CompareGenomes` (COMPGEN-SYNTENY-001).

## Source

MCScanX, https://github.com/wyp1125/MCScanX (branch `master`): Wang Y et al. (2012), Nucleic Acids Res 40:e49. The C# code follows

| MCScanX file | Author stated in the file | C# |
|--------------|---------------------------|----|
| `read_data.cc` (match filter) | H. Tang 2007, Y. Wang 2011 | `CollinearityChainer` |
| `dagchainer.cc` (chaining) | A. L. Delcher, B. Haas 2003, H. Tang 2007, Y. Wang 2011 | `CollinearityChainer` |
| `permutation.cc` (E-value) | H. Tang 2008 | `CollinearityChainer` |
| `msa.cc` (multiple alignment, tandem pairs) | Y. Wang 2011 | `ChromosomeAnalyzer.MultipleCollinearity.cs` |

**Changes:** rewritten in C#; a fixed order for equal chains; the additional options marked "Not in MCScanX"; the overlap test of
inverted chains uses the real ranks; the E-value of a single anchor is defined.
`tools/review/oracles/B19/synt_mcscanx_oracle.py` is a Python port of the same files.

## Licence

`LICENSE` of MCScanX (licence files fetched on 2026-12-23 with the User-Agent `Seqeron-review/1.0` from `raw.githubusercontent.com`; the holder is blank in the original):

> BSD 2-Clause License
>
> Copyright (c) 2024
>
> Redistribution and use in source and binary forms, with or without
> modification, are permitted provided that the following conditions are met:
>
> 1. Redistributions of source code must retain the above copyright notice, this
>    list of conditions and the following disclaimer.
>
> 2. Redistributions in binary form must reproduce the above copyright notice,
>    this list of conditions and the following disclaimer in the documentation
>    and/or other materials provided with the distribution.
>
> THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
> AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
> IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
> DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
> FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
> DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
> SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
> CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
> OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
> OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

**Note for the owner.** `dagchainer.cc` descends from DAGchainer (Haas BJ et al. 2004, Bioinformatics 20:3643), which its SourceForge
page lists under the Artistic License. MCScanX distributes the modified file under the BSD licence above without mentioning this.
