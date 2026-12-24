# Provenance and licence - program sources of `ChromosomeAnalyzer`

Third-party programs and papers that the code of `ChromosomeAnalyzer*.cs` and `MonomerDecomposer.cs` follows. Licence files fetched on 2026-12-23 with the User-Agent `Seqeron-review/1.0` from `raw.githubusercontent.com`.
The bundled sequences (Dfam and T2T-CHM13: CC0; Altemose et al. alignment: CC BY 4.0) are described in [README.md](README.md),
MCScanX and CNVkit in `CollinearityChainer.LICENSE.md` and `CopyNumberMath.LICENSE.md` of `Seqeron.Genomics.Infrastructure`.

## Code followed

| Project | Licence, copyright | Part followed | C# | Changes |
|---------|--------------------|---------------|----|---------|
| seqtk 1.5-r133, https://github.com/lh3/seqtk | MIT, "Copyright (c) 20082-2012 by Heng Li" (year as in the file) | `stk_telo` in `seqtk.c`, line by line | `AnalyzeTelomeres` | search length, presence by tract length, purity, variant units |
| Ginkgo, https://github.com/robertaboukhalil/ginkgo | BSD 2-clause, Copyright (c) 2015, Cold Spring Harbor Laboratory | `scripts/process.R`: "Determine Copy Number (SoS Method)", `lowess.gc` | `EstimatePloidyFromSegmentedDepth`, GC correction of `DetectAneuploidy` | arguments for the grid; bins without depth are left out instead of adding 1; the median depth is restored |
| SyRI 1.x, https://github.com/schneebergerlab/syri | MIT, Copyright (c) 2019 Manish Goel | model and constants of `syri.py`, `synsearchFunctions.pyx`, `inversions.pyx`, `tdfunc.pyx`, `findsv.pyx` (read, never run) | `DetectRearrangements` | written anew for blocks instead of alignments; differences are listed in its documentation comment |

The method `lowess.gc` was published by Baslan T et al. (2012), Nat Protoc 7:1024 (PMC5069701). That article has no open licence;
nothing was copied from it.

## Consulted; no code copied

| Source | Licence | Used for |
|--------|---------|----------|
| quarTeT 1.3.1, https://github.com/aaranyue/quarTeT | MIT, Copyright (c) 2026 Yunzhi Lin | default limits of CentroMiner in `FindCentromereCandidates`; run for comparison |
| teloscope 215ca96, https://github.com/vgl-hub/teloscope | MIT, Copyright (c) 2022 vgl-hub | documentation: minimum of four units in `FindInterstitialTelomericRepeats`; run for comparison |
| Gao S et al. (2023), Genome Biol 24:58, doi:10.1186/s13059-023-02900-5, with Additional file 1 | CC BY 4.0 | method and pseudocode of `AnnotateHigherOrderRepeats`. The code of the HiCAT program (GPL-2.0) was not read; it was only run to compare results. |
| Glunčić M et al. (2024), Int J Mol Sci 25:4395, doi:10.3390/ijms25084395 | CC BY 4.0 | definitions of variant and cascading copies; monomer order of Fig. S3 in a unit test |
| Melters DP et al. (2013), Genome Biol 14:R10, doi:10.1186/gb-2013-14-1-r10 | CC BY 2.0 | ranking rule of `FindCentromereCandidates` |
| Niimura Y, Gojobori T (2002), PNAS 99:797, PMC117385 | article, facts only | windows and mean GC contents of `PredictGBands` |

`MonomerDecomposer.cs` was written from the problem statement of Dvorkina T et al. (2020), doi:10.1093/bioinformatics/btaa454, but not as a
clean-room implementation: see "Licence note" in `docs/Validation/review-2026-09/B19.md`. It contains no code of the GPL-2.0 program.

## Test data

`tests/Seqeron/Seqeron.Genomics.Tests/TestData/Syri/plotsr_col_ler_chr5.tsv` is an excerpt of `example/col_lersyri.filtered.out` of plotsr,
https://github.com/schneebergerlab/plotsr (MIT, Copyright (c) 2019 Manish Goel). The notice is in the file.

## Licence texts

seqtk:

> The MIT License
> Copyright (c) 20082-2012 by Heng Li <lh3@me.com>
> Permission is hereby granted, free of charge, to any person obtaining
> a copy of this software and associated documentation files (the
> "Software"), to deal in the Software without restriction, including
> without limitation the rights to use, copy, modify, merge, publish,
> distribute, sublicense, and/or sell copies of the Software, and to
> permit persons to whom the Software is furnished to do so, subject to
> the following conditions:
> The above copyright notice and this permission notice shall be
> included in all copies or substantial portions of the Software.
> THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
> EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
> MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
> NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS
> BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN
> ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
> CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
> SOFTWARE.

Ginkgo:

> Copyright (c) 2015, Cold Spring Harbor Laboratory
> All rights reserved.
>
> Redistribution and use in source and binary forms, with or without
> modification, are permitted provided that the following conditions are met:
>
> * Redistributions of source code must retain the above copyright notice, this
>   list of conditions and the following disclaimer.
>
> * Redistributions in binary form must reproduce the above copyright notice,
>   this list of conditions and the following disclaimer in the documentation
>   and/or other materials provided with the distribution.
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

MIT License, as in SyRI, plotsr, quarTeT and teloscope:

> MIT License
>
> Copyright (c) <year and holder of the project, as listed above>
>
> Permission is hereby granted, free of charge, to any person obtaining a copy
> of this software and associated documentation files (the "Software"), to deal
> in the Software without restriction, including without limitation the rights
> to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
> copies of the Software, and to permit persons to whom the Software is
> furnished to do so, subject to the following conditions:
>
> The above copyright notice and this permission notice shall be included in all
> copies or substantial portions of the Software.
>
> THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
> IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
> FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
> AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
> LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
> OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
> SOFTWARE.
