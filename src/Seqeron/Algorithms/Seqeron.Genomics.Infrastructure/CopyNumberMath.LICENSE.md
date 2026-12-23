# Provenance and licence - `CopyNumberMath.cs`

**Used by:** `ChromosomeAnalyzer.DetectAneuploidy` (CHROM-ANEU-001) and the copy-number methods of the Annotation and Oncology libraries.

## Source

CNVkit, https://github.com/etal/cnvkit, file `cnvlib/call.py`: `_log2_ratio_to_absolute_pure`, `_log2_ratio_to_absolute`,
`log2_ratios`. Talevich E et al. (2016), PLoS Comput Biol 12:e1004873.

**Changes (Apache-2.0, section 4b):** translated to C#; reference and expected copies are arguments instead of being derived from the
chromosome names; arguments are validated.

## Licence

Notice in the `LICENSE` file of CNVkit (licence files fetched on 2026-12-23 with the User-Agent `Seqeron-review/1.0` from `raw.githubusercontent.com`; the project has no `NOTICE` file):

> Copyright (c) 2013-2018 Eric Talevich
> Copyright (c) 2013-2018 University of California
>
> Licensed under the Apache License, Version 2.0 (the "License");
> you may not use this file except in compliance with the License.
> You may obtain a copy of the License at
>
>     http://www.apache.org/licenses/LICENSE-2.0
>
> Unless required by applicable law or agreed to in writing, software
> distributed under the License is distributed on an "AS IS" BASIS,
> WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
> See the License for the specific language governing permissions and
> limitations under the License.

The full text of the Apache License 2.0 is in [Apache-2.0.txt](Apache-2.0.txt).
