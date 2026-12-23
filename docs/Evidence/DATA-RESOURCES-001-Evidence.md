# Evidence Artifact: DATA-RESOURCES-001

**Test Unit ID:** DATA-RESOURCES-001
**Algorithm:** Resource provider layer — descriptors, checksum verification, atomic/resumable cached download, offline mode, manual supply (GENCODE, GRCh38, UniProt, gnomAD, dbSNP, ClinVar, COSMIC, IEDB, IMGT/HLA, MHCflurry weights)
**Date Collected:** 2026-12-23

Research-grade, alpha, not for clinical or diagnostic use. All HTTP probes were made with `curl -A Seqeron-review/1.0` through the session proxy (TLS verification on). No account, e-mail or credential was sent anywhere. Nothing was downloaded in full except small files used to test checksum formats (see Dataset section); a 331 MB IEDB file was streamed once by accident (the server ignored `Range`, see S9) and deleted.

---

## Online Sources

### S1. GENCODE human release directory (EMBL-EBI FTP) — files, `MD5SUMS`, sizes

**URL:** https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/latest_release/ (directory index, `MD5SUMS`, `_README.TXT`); same files under `.../release_50/`
**Retrieved by:** `curl -sS` (index, MD5SUMS, README), `curl -I` (headers), full download of `gencode.v50.tRNAs.gtf.gz` (22 KB) + `md5sum -c`.
**Accessed:** 2026-12-23
**Authority rank:** 2 (publisher's own release directory)

**Key Extracted Points:**

1. **Current release:** `gencode.v50.*` (listing dated 2026-06-09). `latest_release/` and `release_50/` both serve the same file names; `latest_release/` is a moving alias (`gencode.v49.annotation.gtf.gz` under `latest_release/` returns **404**), `release_50/` is the stable path.
2. **Checksum file `MD5SUMS`** (HTTP 200, 3074 bytes, `ETag: "c02-653d1a645cdea"`, `Accept-Ranges: bytes`, `Last-Modified: Tue, 09 Jun 2026 12:56:03 GMT`). GNU `md5sum` untagged format `<32 hex><two spaces><file name>`; verbatim lines:
   - `2d273848c6068682fabea72fae4896a9  gencode.v50.annotation.gtf.gz`
   - `da1a11258be075cfa7af718162c894e7  GRCh38.primary_assembly.genome.fa.gz`
   - `780c013e525df4fcbe8ef85644f5e37c  GRCh38.p14.genome.fa.gz`
   - `509a89a4c3bb8c594baac50d4d57e589  gencode.v50.pc_translations.fa.gz`
   - `f25f0f9bd705f8374a9993382cb424b3  gencode.v50.tRNAs.gtf.gz`
   The file also lists itself-adjacent entries (`_README.TXT`) but not `MD5SUMS`.
3. **Checksum verified for real:** downloaded `gencode.v50.tRNAs.gtf.gz`; `md5sum` = `f25f0f9bd705f8374a9993382cb424b3`; `grep tRNAs.gtf MD5SUMS | md5sum -c` -> `OK`.
4. **Sizes (index) and exact bytes (HEAD):** `gencode.v50.annotation.gtf.gz` 119M, `Content-Length: 124527720`, `ETag: "76c2468-653d1a4fa2b04"`, `Last-Modified: Tue, 09 Jun 2026 12:55:41 GMT`, `Accept-Ranges: bytes`. `GRCh38.primary_assembly.genome.fa.gz` 806M, `Content-Length: 845635028`, `ETag: "32675dd4-653d1a4cfe89d"`, `Accept-Ranges: bytes`. `GRCh38.p14.genome.fa.gz` 856M; `gencode.v50.pc_translations.fa.gz` 20M; `gencode.v50.pc_transcripts.fa.gz` 124M; basic annotation GTF 76M.
5. **File name pattern:** `gencode.v{N}.annotation.gtf.gz`, `gencode.v{N}.primary_assembly.annotation.gtf.gz`, `gencode.v{N}.basic.annotation.gtf.gz`, `gencode.v{N}.chr_patch_hapl_scaff.annotation.gtf.gz`, `gencode.v{N}.pc_translations.fa.gz`, `GRCh38.primary_assembly.genome.fa.gz` (the genome FASTA name carries no release number: it is GRCh38 only, bound to the release by the directory). Same names with `.gff3.gz`.
6. **Server ETag is Apache `size-mtime` style** (`"c02-653d1a645cdea"` = hex length + hex mtime) — strong (no `W/`) but not a content hash; it is a usable `If-Range` validator, not a checksum.

### S2. GENCODE terms / data access page and `_README.TXT`

**URL:** https://www.gencodegenes.org/pages/data_access.html ; https://www.gencodegenes.org/human/ ; https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/latest_release/_README.TXT
**Retrieved by:** `curl -sS`, HTML tags stripped.
**Accessed:** 2026-12-23
**Authority rank:** 2 (publisher)

**Key Extracted Points:**

1. **Verbatim (data_access.html):** "All the GENCODE project data is open access and can be accessed by any of the following methods."
2. The page links "Terms of use" to `https://www.ebi.ac.uk/about/terms-of-use` (EMBL-EBI terms). **No CC BY 4.0 statement was found in `_README.TXT` (grep for licen/creative/CC returned nothing) nor on the GENCODE pages I could read.** Therefore the descriptor says "open access; EMBL-EBI terms of use apply; attribution by citing GENCODE" and does **not** claim CC BY 4.0 for GENCODE (see Assumptions: none, because the descriptor records only what is stated). The EBI terms page itself was not opened (see Unreachable).
3. `_README.TXT` (67 KB) documents columns and tags (e.g. `tag "Ensembl_canonical"`, `tag "MANE_Select"` families), confirming the GTF is the GENCODE format of `docs` at gencodegenes.org/pages/data_format.html.

### S3. UniProt reference proteomes (Homo sapiens UP000005640) — `RELEASE.metalink`, LICENSE

**URL:** https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000005640/ (index, `RELEASE.metalink`, `UP000005640_9606.fasta.gz`); https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/LICENSE; .../reference_proteomes/README
**Retrieved by:** `curl -sS` and `curl -I`.
**Accessed:** 2026-12-23
**Authority rank:** 2 (publisher)

**Key Extracted Points:**

1. **Release:** README says "Release 2026_04, 04-Nov-2026"; `RELEASE.metalink` `<version>2026_04</version>`. Files are "updated every eight weeks". `current_release/` is a moving alias; the previous release disappears from the path.
2. **Metalink as checksum source (XML, Metalink 3.0):** each `<file name=...>` has `<size>` and `<verification><hash type="md5">...`. Verbatim for the human proteome: `<file name="UP000005640_9606.fasta.gz">`, `<size>7740211</size>`, `<hash type="md5">90bbb81def853de76e402571f730d27c</hash>`; mirrors `ftp.expasy.org` (ch), `ftp.ebi.ac.uk` (uk), `ftp.uniprot.org` (us) listed as `ftp://` URLs. HTTPS HEAD of the same file: `Content-Length: 7740211` (= metalink size), `ETag: "761b33-65f7725c9e800"`, `Last-Modified: Wed, 04 Nov 2026 18:00:00 GMT`, `Accept-Ranges: bytes`.
3. **Directory contents** (`UP000005640/`): `UP000005640_9606.fasta.gz` 7.4M (canonical), `UP000005640_9606_additional.fasta.gz` 55M (isoforms), `.dat.gz` 128M, `.xml.gz` 182M, `.idmapping.gz` 37M, `.gene2acc.gz` 1.4M, `_DNA.fasta.gz` 20M, `RELEASE.metalink` 8.7K. Pattern: `Reference_Proteomes_{YYYY}_{NN}`, `{Division}/{UPID}/{UPID}_{taxid}[_additional|_DNA].{fasta|dat|xml}.gz`.
4. **Licence, verbatim `LICENSE`:** "We have chosen to apply the Creative Commons Attribution 4.0 International (CC BY 4.0) License (https://creativecommons.org/licenses/by/4.0/) to all copyrightable parts of our databases. All databases and documents in the UniProt FTP directory may be copied and redistributed freely, without advance permission, provided that this copyright statement is reproduced with each copy." The metalink repeats `<license><name>Creative Commons Attribution 4.0 International (CC BY 4.0)</name>`.

### S4. NCBI ClinVar FTP (GRCh38 VCF) and `.md5`

**URL:** https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/ (index, `clinvar.vcf.gz`, `clinvar.vcf.gz.md5`, `clinvar_20261221.vcf.gz(.md5)`, `clinvar_papu.vcf.gz(.md5)`); https://ftp.ncbi.nlm.nih.gov/pub/clinvar/README.txt ; README_VCF.txt
**Retrieved by:** `curl -sS`, `curl -I`, full download of `clinvar_papu.vcf.gz` (73 KB) + `md5sum`.
**Accessed:** 2026-12-23
**Authority rank:** 2 (publisher)

**Key Extracted Points:**

1. **Floating and dated names:** `clinvar.vcf.gz` (always the latest; `Last-Modified: Wed, 23 Dec 2026 04:31:51 GMT`, `Content-Length: 202509693`, `Accept-Ranges: bytes`, **no ETag header**) and an immutable dated copy `clinvar_20261221.vcf.gz` (same size, same mtime). Plus `.tbi` index and `_papu` (patch/alt/PAR/unplaced) companion VCF. README: "Data on the ftp site are updated monthly and weekly. Monthly: usually the first Thursday of the month. Weekly: usually on Mondays" (README.txt lines 61-67); VCF files "are generated weekly" (README_VCF.txt line 28).
2. **`.md5` file format** (verbatim): `cda874a91e880fcf3e1eb70f103a2fd6  /netmnt/vast01/clinvar_gtr/ftp_test_MGG_REPORT/vcv_xml_product/vcf_GRCh38/clinvar_20261221.vcf.gz` — the second column is the **server-side absolute path of the dated file, not the local name**, and `clinvar.vcf.gz.md5` names `clinvar_20261221.vcf.gz`. A verifier must take only the 32-hex digest and compare it with the digest of the downloaded bytes; matching by file name would fail. Real check: `clinvar_papu.vcf.gz.md5` = `3ff83d17c5065a9383467ffe9baa48dc  /netmnt/.../clinvar_20261221_papu.vcf.gz`; `md5sum clinvar_papu.vcf.gz` = `3ff83d17c5065a9383467ffe9baa48dc` (match). The digest file `Content-Length: 132`, `Content-Type: application/x-gzip` (wrong type for a text file — content type must not be trusted).
3. **Statement on checksums (README.txt line 498, verbatim):** "We are providing md5 checksum files to validate file downloads to ensure your ftp transfer is complete. ... When you download the file generate an md5 hash and compare to the value in our md5 checksum file ... In the linux enviroment, the utility is likely md5sum."
4. **Ranged request:** `Range: bytes=0-9` -> `HTTP/1.1 206`, `Content-Range: bytes 0-9/202509693`, `Content-Length: 10`.
5. **Licence/terms:** ClinVar has no separate licence file. NCBI policies page (https://www.ncbi.nlm.nih.gov/home/about/policies/) states verbatim: "NCBI itself places no restrictions on the use or distribution of the data contained therein. Nor do we accept data when the submitter has requested restrictions on reuse or redistribution. However, some submitters of the original data ... may claim patent, copyright, or other intellectual property rights ... NCBI cannot provide comment or unrestricted permission concerning the use, copying, or distribution of the information contained in the molecular databases." and "Information that is created by or for the US government on this site is within the public domain." -> descriptor: "NCBI policy: no NCBI restrictions; submitter claims possible; attribution requested"; **not** declared plain "public domain".

### S5. NCBI dbSNP FTP (build 157) — VCF, `.md5`, `CHECKSUMS`

**URL:** https://ftp.ncbi.nlm.nih.gov/snp/latest_release/ ; .../VCF/ (`GCF_000001405.40.gz`, `.md5`, `.tbi`, `.tbi.md5`, `CHECKSUMS`) ; .../release_notes.txt
**Retrieved by:** `curl -sS`, `curl -I`.
**Accessed:** 2026-12-23
**Authority rank:** 2 (publisher)

**Key Extracted Points:**

1. **Release:** `release_notes.txt` first line "dbSNP build 157 release notes", Homo sapiens (9606), "Total RS: 1206053617". Directory listing dated 2025-01-15 (dbSNP is not updated weekly).
2. **Files:** `GCF_000001405.40.gz` (GRCh38.p14 accessions, listing "28G", `Content-Length: 29552227779`, `Last-Modified: Thu, 16 Jan 2025 02:27:10 GMT`, `Accept-Ranges: bytes`, no ETag), `GCF_000001405.25.gz` (GRCh37.p13, 26G), `.tbi` 3.0M, `JSON/` directory (refsnp JSON).
3. **Checksum files:** per-file `.md5` containing the **bare GNU form with the local name**: `6a6f313e92a39c337571174dad12cfe1  GCF_000001405.40.gz` (and `ba10bcbae4f0ad9b01244efdd564d6e2  GCF_000001405.40.gz.tbi`), plus an aggregate `CHECKSUMS` file (224 bytes) with the same four lines. So three different md5 layouts occur among NCBI products (ClinVar server path, dbSNP local name).
4. **Licence:** same NCBI policy as S4 (no NCBI restrictions; submitters may claim rights).

### S6. gnomAD — terms, cloud buckets, object checksums

**URL:** https://raw.githubusercontent.com/broadinstitute/gnomad-browser/main/browser/about/policies/terms.md (source of the page https://gnomad.broadinstitute.org/policies; the website is a JavaScript application and returns no text to `curl`); https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/exomes/gnomad.exomes.v4.1.sites.chr1.vcf.bgz (+ `.tbi`); https://storage.googleapis.com/storage/v1/b/gcp-public-data--gnomad/o?prefix=release/4.1/vcf/exomes/ ; https://registry.opendata.aws/broad-gnomad/ ; https://gnomad.broadinstitute.org/news/changelog/
**Retrieved by:** `curl -sS` / `curl -I`.
**Accessed:** 2026-12-23
**Authority rank:** 2 (publisher, terms text as in the browser's own repository)

**Key Extracted Points:**

1. **Licence, verbatim:** "The primary data from the gnomAD exomes and genomes are available free of restrictions under the Creative Commons Zero Public Domain Dedication ... you can use it for any purpose without legally having to give attribution. However, we request that you actively acknowledge and give attribution". **The licence is CC0 1.0, not ODbL.** Also verbatim: "Some annotations may have restrictions on usage. For instance, SpliceAI annotations ... are provided with permission under a CC BY NC 4.0 license for academic and non-commercial use" and "All users of gnomAD data agree to not attempt to reidentify participants." And: "we ask that you refrain from incorporating 'gnomAD' ... into the name of your tool".
2. **Where the VCFs live:** Google Cloud bucket `gcp-public-data--gnomad`; `https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/exomes/gnomad.exomes.v4.1.sites.chr1.vcf.bgz` -> 200, `Content-Length: 18789775480` (18.8 GB for chr1 alone), `Accept-Ranges: bytes`, `ETag: "848be4d85c953bc73a8e4f0c97026a72"`, `Last-Modified: Wed, 17 Apr 2024 00:04:54 GMT`. AWS Open Data registry entry lists the licence field as "MIT; terms of use" (refers to the code; the data terms are S6.1). Changelog 2021-07-08/08-09: VCFs removed from Broad's own bucket and served by the cloud public-dataset programmes; Hail tables in requester-pays buckets.
3. **Checksums come from HTTP headers, not a checksum file:** `x-goog-hash: md5=hIvk2FyVO8c6jk8MlwJqcg==` (base64 of the 16 raw bytes; hex `848be4d85c953bc73a8e4f0c97026a72` — I decoded it and it equals the ETag) and `x-goog-hash: crc32c=ImkCQA==`; the JSON API returns `md5Hash`, `crc32c`, `size`, `etag` per object. For composite objects the md5 is absent/ETag is not a hash (GCS behaviour; not observed on these two objects, so not asserted).
4. **File name pattern:** `release/{ver}/vcf/{exomes|genomes}/gnomad.{exomes|genomes}.v{ver}.sites.{chrN}.vcf.bgz` plus `.tbi`; v4.1 shown. No single combined file; per-chromosome shards (the descriptor must therefore be able to be a *set* of files).

### S7. IPD-IMGT/HLA (EMBL-EBI FTP) — `md5checksum.txt`, `LICENCE.md`, `release_version.txt`

**URL:** https://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/ (`md5checksum.txt`, `LICENCE.md`, `README.md`, `release_version.txt`, `hla_prot.fasta`, `hla_nuc.fasta`, `Allelelist.txt`, `hla.dat.zip`, `hla_gen.fasta.zip`, `Alignments_Rel_3660.zip`)
**Retrieved by:** `curl -sS`, `curl -I`, Range tests, download of `hla_prot.fasta` (15 MB) and `LICENCE.md`; `md5sum -c`.
**Accessed:** 2026-12-23
**Authority rank:** 2 (publisher)

**Key Extracted Points:**

1. **Checksum file `md5checksum.txt`** (`Content-Length: 1041`, `ETag: "411-65de2506a9ebe"`) uses the **BSD/tagged format** `MD5 (<file name>) = <hex>`. Verbatim: `MD5 (hla_prot.fasta) = d760405788f614bb43fc90e59228eab7`, `MD5 (hla_nuc.fasta) = d439f282973168f0b2c12508e277c870`, `MD5 (Allelelist.txt) = a12bfb4eba8525ce89884c5bb944c178`, `MD5 (hla.dat.zip) = d854cf6b3b63a12e3de178aa411c7d35`, `MD5 (LICENCE.md) = cdf14fc241b51d7bdab12bbba0791e78`. **Corner case:** it lists itself: `MD5 (md5checksum.txt) = d41d8cd98f00b204e9800998ecf8427e` = the MD5 of the empty string; the real file's MD5 is `dd32993d0dcfe2299005d25bf4229156`. The self-entry can never verify and must be skipped. It also names `Alignments_Rel_3660.zip` (release-numbered name = **3.66.0**) while `release_version.txt` says version 3.63.0, dated 2026-01-14 (verbatim: `# version: IPD-IMGT/HLA 3.63.0`) — the checksum list and the version file disagree on the release, so the release id must be read from one declared source and the mismatch must not be silently resolved.
2. **Verified:** `hla_prot.fasta` downloaded, `md5sum` = `d760405788f614bb43fc90e59228eab7` = listed; `LICENCE.md` = `cdf14fc241b51d7bdab12bbba0791e78` = listed; `md5sum -c` on the converted list (`sed -E 's/^MD5 \((.*)\) = (.*)$/\2  \1/'`) printed `OK` for both. `md5sum --tag` emits exactly this tagged form.
3. **Sizes (HEAD):** `hla_prot.fasta` `Content-Length: 14965890`, `ETag: "e45c82-65de2506a7f7e"`, `Accept-Ranges: bytes`, `Last-Modified: Thu, 15 Oct 2026 15:00:53 GMT`; `hla_nuc.fasta` 43164140 bytes; `release_version.txt` 275 bytes.
4. **Ranged behaviour (real):** `Range: bytes=0-99` -> 206 `Content-Range: bytes 0-99/14965890`, `Content-Length: 100`; `Range: bytes=100-199` + `If-Range: "e45c82-65de2506a7f7e"` (matching ETag) -> 206 `Content-Range: bytes 100-199/14965890`; same with `If-Range: "stale-etag"` -> **200 with the full 14965890 bytes** (range ignored, as RFC 9110 requires); `Range: bytes=999999999-` -> **416**.
5. **Licence, verbatim `LICENCE.md`:** "We have chosen to apply the Creative Commons Attribution-NoDerivs License to all copyrightable parts of our databases ... free to copy, distribute, display and make commercial use of the databases in all legislations, provided you give us credit by citing the following; Barker DJ ... The IPD-IMGT/HLA Database: recent developments in sequence submission, Nucleic Acids Research (2026), 54(D1): D1152-D1158 ..." and "**We are strongly opposed to the mirroring of the data** contained on our sites ... and would ask that rather than mirror the information, appropriate links are provided" and "If you intend to distribute a modified version of our data, you must ask us for permission first". => **CC BY-ND + no-mirroring request: the library must not bundle/commit/mirror it, and must not offer a transformed copy as a redistributable artefact.**
6. **README.md:** the Latest branch is mirrored on GitHub (`ANHIG/IMGTHLA`); a *testing* branch "should not be used for clinical or diagnostic work"; from Release 3.56.0 large files are ZIP-compressed (hla.dat.zip, hla_gen.fasta.zip); `release_version.txt` header names `https://raw.githubusercontent.com/ANHIG/IMGTHLA/Latest/release_version.txt`.

### S8. COSMIC (Wellcome Sanger Institute) — licence and download mechanism

**URL:** https://www.cosmickb.org/licensing/ ; https://cancer.sanger.ac.uk/cosmic/download/cosmic ; https://cancer.sanger.ac.uk/cosmic/license (redirects to the licensing page)
**Retrieved by:** `curl -sSL` (page text and the embedded JSON of the download page); one unauthenticated `GET https://cancer.sanger.ac.uk/cosmic/file_download/GRCh38/cosmic/v105/cancer_gene_census.csv` (no credential sent).
**Accessed:** 2026-12-23
**Authority rank:** 2 (publisher)

**Key Extracted Points:**

1. **Licence, verbatim:** "Activities that require a licence: R&D in a commercial setting; Commercial product or service; Patient services and clinical reporting. If your use case falls within these descriptions, you will require a commercial licence." "COSMIC data is free for the academic community, enabling those educating and conducting research in non-profit settings". "All users must be registered". Download page: "As part of COSMIC's strategy, we offer Non-Commercial and Commercial licences to users. Non-Commercial users: Register and Login to download data from this page. Commercial users: Contact QIAGEN about obtaining a commercial license to access and download the data."
2. **Mechanism:** downloads need login ("Download in Browser", "Scripted Downloads" with credentials-based help, "Filtered Downloads"). An **unauthenticated GET** of `.../file_download/GRCh38/cosmic/v105/cancer_gene_census.csv` answered `HTTP/2 302 location: https://cancer.sanger.ac.uk/cosmic/login` and then `200 text/html` (the login page). **Corner case:** the final status is 200 with an HTML body — a provider must not treat 200 as success; it must refuse (redirect to login / `text/html` for a non-HTML descriptor / checksum mismatch).
3. **Release and checksums:** the page's embedded JSON lists files with `"is_authorised":false`, `"release_event":"v105"`, `"genome":"GRCh38"`, `"release_date":"2026-11-17T10:22:30Z"` and `"checksums":[{sha1},{sha256},{md5}]`, e.g. `Cosmic_Breakpoints_Tsv_v105_GRCh37.tar` sha256 `d66ee698e6b9fddb07fbb4ead294d3dabbba8dce3e661da7e5555c7eb4fba787`, md5 `1ec9a3e6f02e6bebf02eda11e744050b`, size "9.8 MB". File name pattern `Cosmic_{Product}_{Tsv|Vcf}_v{N}_{GRCh37|GRCh38}.tar`. Checksums are therefore published (sha256 preferred) but the file is only obtainable after registered login.
4. **Design consequence:** COSMIC is a `ManualOnly` resource: `RequiresRegistration = true`, `AutoDownloadAllowed = false`, `Redistributable = false`; the provider accepts a caller-supplied local path (and optional caller-supplied sha256) and never contacts the host.

### S9. IEDB database export

**URL:** https://www.iedb.org/database_export_v3.php ; https://www.iedb.org/downloader.php?file_name=doc/mhc_ligand_full_single_file.zip ; https://iedb.org/terms_of_use_v3.php
**Retrieved by:** `curl -sSL` (page source), `curl -I`, one `GET` with `Range: bytes=0-99`.
**Accessed:** 2026-12-23
**Authority rank:** 2 (publisher)

**Key Extracted Points:**

1. **Licence (machine-readable metadata in the export page):** the page embeds JSON-LD `"http://purl.org/dc/terms/license": "https://creativecommons.org/licenses/by/4.0/"` -> CC BY 4.0. The human terms page `terms_of_use_v3.php` is rendered by JavaScript and returned no readable text to `curl` or WebFetch (see Unreachable); a WebSearch snippet quoting "NIAID places no restrictions" is **not** used.
2. **Download endpoint:** `downloader.php?file_name=doc/mhc_ligand_full_single_file.zip` -> `HTTP/1.1 200`, `Content-Disposition: attachment; filename=mhc_ligand_full_single_file.zip`, `Content-Type: application/x-unknown`, **no `Content-Length`, no `ETag`, no `Accept-Ranges`, no `Last-Modified`** (dynamic PHP). A `Range: bytes=0-99` request returned **200 and the whole 331,374,903-byte body** (the server ignores Range). So IEDB cannot be resumed, has no checksum file, and has no pre-download size: integrity can only be a caller- or catalogue-supplied digest, and a partial file must be restarted from zero. The export page footer shows the data date "December 20, 2026".
3. **No checksum is published** on the pages I could read; the descriptor leaves `Checksum = null` (unverified, status reported as such).

### S10. MHCflurry — `downloads.yml`, LICENSE, PyPI metadata (sdist 2.5.45)

**URL:** https://pypi.org/pypi/mhcflurry/json ; sdist https://files.pythonhosted.org/packages/85/1c/818dc7dbf95aa998efbb0f37544009e797f67de971a8215c2f6d89cca1ec/mhcflurry-2.5.45.tar.gz (sha256 `e747ece7856e9fa99a5c0cd5749e316e97201bbdc80a3eb4b838c9c2222bbe6e`, verified) containing `mhcflurry/downloads.yml`, `mhcflurry/downloads.py`, `mhcflurry/cli/downloads_command.py`, `LICENSE`
**Retrieved by:** `curl` (PyPI JSON, sdist), `sha256sum -c`, `tar xzf`; `curl -I` of the release assets.
**Accessed:** 2026-12-23
**Authority rank:** 3 (reference implementation and the tool's own catalogue; licence text rank 1 as a legal text)

**Key Extracted Points:**

1. **Licence:** `LICENSE` is the Apache License 2.0 text; PyPI `license_expression: Apache-2.0`. Trained weights are distributed by the same project; no separate licence file for them was found in the sdist (not asserted beyond "released with MHCflurry").
2. **Catalogue (verbatim `downloads.yml`):** `current-release: 2.3.0`, `current-compatibility-version: 2`; entries
   - `name: models_class1_presentation`, `url: https://github.com/openvax/mhcflurry/releases/download/2.3.0/models_class1_presentation.20260928.tar.bz2`, `sha256: 768e360832b3d45dfe9d5e8cde4ffcb90abdb87773ca65f3a86ba7cc20f614db`, `size: 160356140`, `default: true`
   - `name: models_class1_pan`, `.../2.3.0/models_class1_pan.selected.20260928.tar.bz2`, `sha256: cad3f90a84ef532b72758c00e98513421de3a74d2e0c81bfe1c3de46565d05ef`, `size: 180934105`, `default: false`
   - `name: models_class1_processing`, `.../2.3.0/models_class1_processing.selected.20260928.tar.bz2`, `sha256: a5d8fcd8836a97628db51b4b31098a27e0f16b4b8536a3e3312ea14a6afa75a4`, `size: 177897116`
   - older entries (`data_curated`, `allele_sequences`, `models_class1_pan_unselected`, ...) have **no sha256/size**; `data_evaluation`/`data_predictions` use `part_urls:` (multi-part `.tar.bz2.part.aa ...`); some URLs are `http://github.com/...`.
3. **Integrity rule in code (`downloads.py::get_download_integrity`):** "Returns `(None, None)` for historical unpinned entries. Raises `ValueError` if only one of `sha256` or `size` is supplied." — sha256 and size are pinned **together or not at all**.
4. **Resume policy in code (`install_download`):** "Only enable resumable transfers for single-archive entries with trusted integrity metadata; never enable resume on unpinned or unpinned split parts." Offline is forwarded: `offline` override, else env `OPENVAX_OFFLINE` / `DATACACHE_OFFLINE`. Local override env `MHCFLURRY_DOWNLOADS_DIR`, data root `MHCFLURRY_DATA_DIR` / `OPENVAX_DATA_CACHE`; default `platformdirs.user_data_dir`. `--already-downloaded-dir` = the manual-supply path (files located by URL basename).
5. **Live hosting check (`curl -I`):** `https://github.com/openvax/mhcflurry/releases/download/2.3.0/models_class1_presentation.20260928.tar.bz2` -> **302** to `release-assets.githubusercontent.com/...?...se=2026-12-23T08%3A44%3A15Z` (a short-lived signed URL, so the redirect target must not be cached as the identity) then 200, `Content-Length: 160356140` (equals the pinned `size`), `Accept-Ranges: bytes`, `ETag: "0x8DF1D6C4130D35F"`, `Last-Modified: Mon, 28 Sep 2026 14:24:49 GMT`. Same for `data_curated.20231023.tar.bz2` (77540318 bytes, `ETag: "0x8DBD402CC93C21E"`).
6. The repo's MHC-WEIGHTS-001 therefore needs: sha256+size pinned, redirect-following, `.tar.bz2` archives (extract is the weight-pack unit's job, not this layer's).

### S11. datacache 2.0.0 (OpenVax) — reference implementation of verified, atomic, resumable download

**URL:** https://pypi.org/pypi/datacache/json ; sdist https://files.pythonhosted.org/packages/ad/66/b47085332b48ff36aae317304a76406a7b32a3c4330c511d23a2b089114a/datacache-2.0.0.tar.gz (sha256 `461343120201571b6e80a554b72b0cea986545608967eda7c45a0ba9a336621e`, verified; licence Apache-2.0 per PyPI)
**Retrieved by:** `curl`, `sha256sum -c`, `tar xzf`; read `resume.py`, `offline.py`, `download.py`, `bundle_store.py`.
**Accessed:** 2026-12-23
**Authority rank:** 3 (reference implementation; behaviour is cross-checked against RFC 9110 in S12)

**Key Extracted Points:**

1. **Resume contract (`resume.py` docstring):** "Hash- or strong-ETag-validated HTTP downloads with private partials." `CannotResume` is raised "when the server sends no strong ETag (without a trusted SHA-256), encodes a response in decoded mode, answers ranges inconsistently or with an unexpected status ... `resume="auto"` catches this exception and downloads the file in full instead. The installed file is unchanged." `validate_resume`: "A resumable download needs an expected_size, an HTTP or HTTPS URL ...".
2. **Request shape (`_attempt`):** headers `Accept-Encoding: identity`; if `offset > 0`: `Range: bytes=<offset>-` and, if the stored validator is an ETag, `If-Range: <that ETag>`. Response handling: `416` with a non-zero offset -> discard the partial, restart from 0; `206` -> require `Content-Range` to match `bytes (\d+)-(\d+)/(\d+)` **exactly** `(offset, expected_size-1, expected_size)` and the validator (and content-encoding) to be unchanged, else reset and restart once, else `CannotResume`; `200` -> `seek(0); truncate()` (server ignored Range: start over); any other status -> `CannotResume`; a chunk that would make the file exceed `expected_size` -> `FileValidationError('download exceeds expected_size')`; a short body -> connection error (incomplete).
3. **Validator rules:** a usable `If-Range` validator is `{"header": "ETag"|"Last-Modified", "value"}` with no CR/LF and, for ETag, `strong_etag` (no `W/`); without an `expected_sha256` a *strong ETag is mandatory* to resume (a `Last-Modified`-only server is refused); with a trusted sha256 the final digest is the safety net.
4. **Offline (`offline.py`):** env keys checked in order `DATACACHE_OFFLINE`, `OPENVAX_OFFLINE`; truthy `1/true/yes/on`, falsy `0/false/no/off/""`; any other value raises `ValueError`; explicit `offline=False` overrides the environment; `OfflineError(OSError)`; "Cache hits and `file://` URLs are never blocked"; remote schemes `http, https, ftp, ftps`.
5. **Atomic publish (`bundle_store.py` docstring):** the new bundle is built "in a hidden staging directory, checks it, then renames it into `bundles/`. A rename happens completely or not at all"; single files via `os.replace`; "Failed downloads ... leave any existing destination unchanged and remove staging files (when resume is enabled, only the private resumable partial is kept and never exposed at the final destination)"; "A corrupt cache hit raises `FileValidationError`; use `force=True` for an explicit repair". Resume state key = sha256(url) + expected sha256 + expected size: a changed expectation invalidates the partial.

### S12. RFC 9110 "HTTP Semantics" (June 2022)

**URL:** https://www.rfc-editor.org/rfc/rfc9110.txt
**Retrieved by:** `curl` (10785 lines), sections read from the text.
**Accessed:** 2026-12-23
**Authority rank:** 1 (IETF Internet Standard, STD 97)

**Key Extracted Points (verbatim):**

1. **§14.2 Range:** "A server MAY ignore the Range header field." "If all of the preconditions are true, the server supports the Range header field ... and that ranges-specifier is satisfiable ..., the server SHOULD send a 206 (Partial Content) response". Unsatisfiable -> "the server SHOULD send a 416 (Range Not Satisfiable) response."
2. **§14.1.2 Byte ranges:** "The first-pos value ... gives the offset of the first byte in a range. The last-pos value gives the offset of the last byte in the range; that is, the byte positions specified are inclusive. Byte offsets start at zero." "If the last-pos value is absent, or if the value is greater than or equal to the current length ..., the byte range is interpreted as the remainder of the representation". "If the representation data has a content coding applied, each byte range is calculated with respect to the encoded sequence of bytes".
3. **§13.1.5 If-Range:** "If-Range = entity-tag / HTTP-date". "A client MUST NOT generate an If-Range header field in a request that does not contain a Range header field." "A client MUST NOT generate an If-Range header field containing an entity tag that is marked as weak." "A client MUST NOT generate an If-Range header field containing an HTTP-date unless the client has no entity tag for the corresponding representation and the date is a strong validator". Evaluation: entity-tag true only on "exactly matches the ETag ... using the strong comparison function"; "A recipient of an If-Range header field MUST ignore the Range header field if the If-Range condition evaluates to false." (= a full 200 comes back); "the If-Range comparison is by exact match, including when the validator is an HTTP-date".
4. **§8.8.3.2 Strong comparison:** "two entity tags are equivalent if both are not weak and their opaque-tags match character-by-character"; table: `W/"1"` vs `W/"1"` = no match (strong), `"1"` vs `"1"` = match.
5. **§8.8.2.2 Last-Modified** "is implicitly weak unless it is possible to deduce that it is strong", e.g. the client's cache entry "includes a Date value which is at least one second after the Last-Modified value".
6. **§14.4 Content-Range:** `Content-Range = range-unit SP ( range-resp / unsatisfied-range )`, `range-resp = incl-range "/" ( complete-length / "*" )`, `unsatisfied-range = "*/" complete-length`. "A Content-Range field value is invalid if it contains a range-resp that has a last-pos value less than its first-pos value, or a complete-length value less than or equal to its last-pos value. The recipient of an invalid Content-Range MUST NOT attempt to recombine the received content with a stored representation." 416 SHOULD carry `Content-Range: bytes */1234` (current length). Examples: `bytes 42-1233/1234`, `bytes 42-1233/*`.
7. **§15.3.7 206:** "A client MUST inspect a 206 response's Content-Type and Content-Range field(s) to determine what parts are enclosed". Single part: server "MUST generate a Content-Range header field". A Content-Length in a 206 is the part length, not the complete length.
8. **§14.3 Accept-Ranges:** "a client MUST NOT assume that receiving an Accept-Ranges field means that future range requests will return partial responses"; `Accept-Ranges: none` is reserved; a client MAY issue range requests without it.
9. **§15.5.17 note:** "many implementations will respond with the entire selected representation in a 200 (OK) response ... clients cannot depend on receiving a 416 ... even when it is most appropriate."

### S13. GNU coreutils manual — md5sum / checksum output formats

**URL:** https://www.gnu.org/software/coreutils/manual/html_node/md5sum-invocation.html ; https://www.gnu.org/software/coreutils/manual/html_node/cksum-output-modes.html
**Retrieved by:** `curl` (retried after proxy resets).
**Accessed:** 2026-12-23
**Authority rank:** 2 (official manual of the reference implementation)

**Key Extracted Points (verbatim):**

1. **Untagged format (default):** "For each file, we print the checksum, a space, a flag indicating binary or text input mode, and the file name. Binary mode is indicated with '*', text mode with ' ' (space)." -> `<hex>␠␠<name>` (text) or `<hex>␠*<name>` (binary).
2. **Tagged format:** "digest_name (file name) = digest", selected with `--tag` (verified live: `md5sum --tag hla_prot.fasta` -> `MD5 (hla_prot.fasta) = d760...`).
3. **Escaping:** "if file contains a backslash, newline, or carriage return, the line is started with a backslash, and each problematic character in the file name is escaped with a backslash".
4. **Security note:** MD5 "should not be considered secure against malicious tampering"; use sha2 where the publisher provides it. md5sum "is a legacy interface to the more modern cksum".

---

## Documented Corner Cases and Failure Modes

### From the publishers (S1-S10)

1. **Moving alias vs immutable path:** GENCODE `latest_release/` (name changes with the release, 404 for the old name), UniProt `current_release/` (older release vanishes), ClinVar `clinvar.vcf.gz` (replaced weekly; dated copy `clinvar_YYYYMMDD.vcf.gz` is stable). A descriptor must keep `Release` explicit and resolve an alias only at fetch time, recording the resolved release in the cache metadata.
2. **Checksum file formats differ:** GENCODE untagged two-space; IMGT BSD-tagged `MD5 (name) = hex`; ClinVar untagged but second column is a *server path*; dbSNP untagged bare local name; UniProt XML metalink (name + size + md5); COSMIC JSON (sha1/sha256/md5 behind login); gnomAD no file, base64 md5/crc32c in `x-goog-hash` and JSON API. A single parser must accept untagged (`  ` and ` *`), tagged, base64-md5 and metalink input.
3. **Self-referencing and mismatching entries:** IMGT `md5checksum.txt` lists itself with the empty-string MD5 `d41d8cd98f00b204e9800998ecf8427e`; it lists `Alignments_Rel_3660.zip` while `release_version.txt` says 3.63.0.
4. **ClinVar md5 file name column is a remote path;** comparing basenames fails; use the digest only (and the dated file for reproducibility).
5. **200 with HTML for an auth wall (COSMIC):** HTTP success is not file success.
6. **No Range support (IEDB):** `Range` ignored with a 200 and a 331 MB body; no `Content-Length`/`ETag`.
7. **Content-Type is unreliable:** ClinVar `.md5` served as `application/x-gzip`; IEDB `application/x-unknown`. Never choose a decoder from Content-Type.
8. **Redirects to signed, expiring URLs** (GitHub release assets, `se=...` timestamp): validators (ETag/size) are taken from the final response; the redirect URL must not be persisted as the resource URL.
9. **Server-side ETag is not a hash:** Apache `size-mtime` (GENCODE, IMGT, UniProt) and Azure `0x8D...` (GitHub assets) tags; GCS ETag equals hex md5 for non-composite objects; NCBI FTP (ClinVar, dbSNP) sends **no ETag at all** (only `Last-Modified`).
10. **Huge files:** gnomAD v4.1 exome chr1 18.8 GB; dbSNP 29.5 GB; GENCODE genome 845 MB; UniProt tarball 331G. Disk-space precheck and streaming hash (never read whole file into memory) are required.
11. **Licence-driven refusals:** COSMIC (registration/commercial licence), IMGT/HLA CC BY-ND + no-mirroring request, gnomAD SpliceAI annotations CC BY-NC, ClinVar/dbSNP submitter rights possible.

### From RFC 9110 (S12)

1. Server may ignore `Range` -> must accept a 200 to a ranged request and restart from byte 0 (truncate the partial).
2. `If-Range` with a stale validator -> full 200, not an error and not a 412 (observed live at IMGT).
3. Weak ETag (`W/"..."`) must never be sent in `If-Range`; `Last-Modified` only if no ETag and strong.
4. 416 -> `Content-Range: bytes */<len>`; if the stored partial is longer than or equal to the length the resource may have shrunk/changed -> discard the partial.
5. Invalid `Content-Range` (last < first, or length <= last) -> must not be appended.
6. A 206 whose range start differs from the requested offset must not be appended.
7. `Content-Length` of a 206 is the part length, not the file size.

### From datacache (S11)

1. No expected size -> resume refused; no strong ETag and no sha256 -> resume refused (download in full, `auto`).
2. Downloaded bytes beyond expected size -> abort and delete the partial.
3. Existing destination must survive a failed refresh; a corrupt cache hit must be reported, not silently re-downloaded, unless `force`.
4. Offline: cache hits and local files work; any remote URL raises; invalid env value raises.

---

## Test Datasets

### Dataset: Real published checksum files (format fixtures)

**Source:** S1, S4, S5, S6, S7, S10 (all retrieved 2026-12-23). Small excerpts are quoted verbatim in the Key Extracted Points above and may be copied into the test as string literals with the citation; no large file is committed.

| Fixture | Format | Content (verbatim) | Verified against real bytes |
|---|---|---|---|
| GENCODE `MD5SUMS` line | untagged, 2 spaces | `f25f0f9bd705f8374a9993382cb424b3  gencode.v50.tRNAs.gtf.gz` | yes, file downloaded, `md5sum -c` OK |
| IMGT `md5checksum.txt` lines | BSD tagged | `MD5 (hla_prot.fasta) = d760405788f614bb43fc90e59228eab7`; `MD5 (md5checksum.txt) = d41d8cd98f00b204e9800998ecf8427e` (self, never verifies) | yes for hla_prot.fasta and LICENCE.md |
| ClinVar `.md5` | untagged, server path | `3ff83d17c5065a9383467ffe9baa48dc  /netmnt/vast01/clinvar_gtr/ftp_test_MGG_REPORT/vcv_xml_product/vcf_GRCh38/clinvar_20261221_papu.vcf.gz` | yes, `clinvar_papu.vcf.gz` md5 equal |
| dbSNP `.md5` | untagged, bare name | `6a6f313e92a39c337571174dad12cfe1  GCF_000001405.40.gz` | not downloaded (29.5 GB); format only |
| UniProt metalink fragment | XML | `<file name="UP000005640_9606.fasta.gz"><size>7740211</size><verification><hash type="md5">90bbb81def853de76e402571f730d27c</hash>` | size equals HEAD Content-Length; bytes not hashed |
| gnomAD GCS header | base64 md5 | `md5=hIvk2FyVO8c6jk8MlwJqcg==` = hex `848be4d85c953bc73a8e4f0c97026a72` (decoded with `base64.b64decode(...).hex()`) | equals the object's ETag |
| COSMIC JSON fragment | JSON checksums | `{"algorithm":"sha256","hash":"d66ee698e6b9fddb07fbb4ead294d3dabbba8dce3e661da7e5555c7eb4fba787"}` for `Cosmic_Breakpoints_Tsv_v105_GRCh37.tar` | not downloadable without login |
| MHCflurry catalogue | YAML | `models_class1_presentation` sha256 `768e36...614db`, size 160356140 | size equals live `Content-Length`; bytes not hashed (160 MB) |
| GNU md5sum known answers | — | MD5("") = `d41d8cd98f00b204e9800998ecf8427e` (appears in IMGT file as the empty-file digest) | — |

### Dataset: Live HTTP transcripts (reference behaviour for the fake handler)

**Source:** S7 (IMGT `hla_prot.fasta`, 14965890 bytes, `ETag: "e45c82-65de2506a7f7e"`), S4 (ClinVar, 202509693 bytes), S9 (IEDB).

| Request | Observed response |
|---|---|
| `GET Range: bytes=0-99` | `206`, `Content-Range: bytes 0-99/14965890`, `Content-Length: 100`, `ETag` echoed |
| `GET Range: bytes=100-199` + `If-Range: "e45c82-65de2506a7f7e"` | `206`, `Content-Range: bytes 100-199/14965890` |
| `GET Range: bytes=100-199` + `If-Range: "stale-etag"` | `200`, `Content-Length: 14965890` (full) |
| `GET Range: bytes=999999999-` | `416` |
| ClinVar `GET Range: bytes=0-9` | `206`, `Content-Range: bytes 0-9/202509693`, no ETag in response |
| IEDB `GET Range: bytes=0-99` | `200`, full body, no `Content-Length`, no `Accept-Ranges` |
| COSMIC unauthenticated file GET | `302 -> /cosmic/login`, final `200 text/html` |
| GitHub release asset | `302` to expiring signed URL, then `200`, `Accept-Ranges: bytes`, `ETag: "0x8DF1D6C4130D35F"` |

### Dataset: Resource inventory (descriptor values taken from S1-S10)

| Id | Release / version (2026-12-23) | URL pattern | Format / compression | Checksum | Licence / status | Auto-download? |
|---|---|---|---|---|---|---|
| `gencode.annotation.gtf` | v50 (Jun 2026) | `https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_{N}/gencode.v{N}.annotation.gtf.gz` (124527720 B) | GTF, gzip | MD5 untagged `MD5SUMS` | "open access", EBI terms (no CC BY text found) | yes |
| `gencode.pc_translations` | v50 | `.../gencode.v{N}.pc_translations.fa.gz` | FASTA, gzip | MD5SUMS | same | yes |
| `grch38.primary_assembly` | v50 dir | `.../release_{N}/GRCh38.primary_assembly.genome.fa.gz` (845635028 B) | FASTA, gzip | MD5SUMS | same | yes |
| `uniprot.human.proteome` | 2026_04, UP000005640 | `https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000005640/UP000005640_9606.fasta.gz` (7740211 B) | FASTA, gzip | MD5 in metalink | CC BY 4.0 | yes |
| `clinvar.vcf.grch38` | 2026-12-21 weekly | `https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar_{YYYYMMDD}.vcf.gz` (+ `.md5`, `.tbi`) | VCF, bgzip | MD5 untagged w/ server path | NCBI policy | yes |
| `dbsnp.vcf.grch38` | build 157 | `https://ftp.ncbi.nlm.nih.gov/snp/latest_release/VCF/GCF_000001405.40.gz` (29552227779 B) | VCF, bgzip | `.md5` bare name | NCBI policy | yes (very large) |
| `gnomad.exomes.vcf` | v4.1 | `https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/exomes/gnomad.exomes.v4.1.sites.{chr}.vcf.bgz` | VCF, bgzip, per chromosome | base64 md5 header | CC0 1.0 (SpliceAI annotations CC BY-NC) | yes (huge) |
| `cosmic.*` | v105 (2026-11-17) | `https://cancer.sanger.ac.uk/cosmic/file_download/{GRCh37|GRCh38}/cosmic/v{N}/{file}` after login | TSV in tar | sha256/sha1/md5 on the web page | registration + commercial licence | **no** (manual only) |
| `iedb.mhc_ligand_full` | export 2026-12-20 | `https://www.iedb.org/downloader.php?file_name=doc/mhc_ligand_full_single_file.zip` | CSV, zip | none published | CC BY 4.0 (JSON-LD) | yes, non-resumable |
| `imgthla.hla_prot` / `hla_nuc` / `Allelelist` | IPD-IMGT/HLA 3.63.0 (version file) | `https://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/{file}` | FASTA/TXT/zip | BSD-tagged `md5checksum.txt` | CC BY-ND, mirroring discouraged | yes (fetch for own use, never bundle) |
| `mhcflurry.models_class1_presentation` | 2.3.0 | `https://github.com/openvax/mhcflurry/releases/download/2.3.0/models_class1_presentation.20260928.tar.bz2` (160356140 B) | tar.bz2 | sha256 `768e3608...20f614db` pinned with size | Apache-2.0 | yes |

---

## Assumptions

None open. The decisions below are *derived from the sources above* and listed so the TestSpec marks them verifiable, not assumed:

1. Descriptor licence fields record only what a publisher states; GENCODE is recorded as "open access / EMBL-EBI terms" (S2), not CC BY 4.0, because no CC BY text was found. (If the owner wants CC BY 4.0 recorded, the EBI terms page must be opened first.)
2. Resource ids and URL patterns are the ones in the inventory above; release numbers are *parameters* (never hard-coded latest), because aliases move (S1, S3, S4).
3. Cache-layout names, the on-disk metadata file name and the `.partial` suffix are an implementation choice, not a sourced fact; the TestSpec must test their behaviour (atomic publish, no partial under the final name) and not their spelling. This is a design choice, not an ASSUMPTION about external behaviour.

---

## Recommendations for Test Coverage

All tests use an injected `HttpMessageHandler` and a temp directory; no network, no wall clock.

### MUST

1. **MUST Test (checksum parse, untagged):** `f25f0f9bd705f8374a9993382cb424b3  gencode.v50.tRNAs.gtf.gz` -> (md5, that hex, that name); `<hex> *<name>` binary flag accepted. — Evidence: S1.2, S13.1.
2. **MUST Test (checksum parse, tagged):** `MD5 (hla_prot.fasta) = d760405788f614bb43fc90e59228eab7` -> same record; and the self entry `MD5 (md5checksum.txt) = d41d8cd98f00b204e9800998ecf8427e` is skipped/ignored for verification. — Evidence: S7.1, S13.2.
3. **MUST Test (ClinVar server-path line):** `3ff83d17c5065a9383467ffe9baa48dc  /netmnt/.../clinvar_20261221_papu.vcf.gz` is verified against bytes by digest alone, local name `clinvar_papu.vcf.gz` accepted. — Evidence: S4.2.
4. **MUST Test (known digest):** MD5 of empty input = `d41d8cd98f00b204e9800998ecf8427e`; MD5/SHA-256 of a fixed byte string equals the independently computed value (the test writes the expected value from `md5sum`/`sha256sum` of the same literal, recorded in the test comment). — Evidence: S7.1, S13.
5. **MUST Test (mismatch):** wrong digest -> verification failure, the downloaded file is deleted/not published, an existing cached file is untouched. — Evidence: S11.5, S4.3.
6. **MUST Test (atomic publish):** after success the final path exists with the full content; during the transfer (handler that stalls/throws mid-body) the final path does not exist; after failure no file under the final name. — Evidence: S11.5.
7. **MUST Test (Range request shape):** resume of a partial of `n` bytes sends `Range: bytes=n-` and, when the stored validator is a strong ETag, `If-Range: <that ETag>`; never `If-Range` without `Range`; never a weak ETag. — Evidence: S12.3, S11.2.
8. **MUST Test (206 accept):** `206`, `Content-Range: bytes 100-199/14965890`, offset 100 -> bytes appended; a `Content-Range` whose first-pos != offset, last < first, or complete-length <= last, or complete-length != expected size -> partial discarded, restart from 0. — Evidence: S12.6, S11.2.
9. **MUST Test (200 to a ranged request):** server ignores `Range` / stale `If-Range` -> response `200` full body replaces the partial (truncate), final file correct. — Evidence: S12.1/12.3, S7.4.
10. **MUST Test (416):** `416` with `Content-Range: bytes */N` for a non-zero offset -> partial discarded and a fresh full request from 0. — Evidence: S12.6, S7.4, S11.2.
11. **MUST Test (resume refusal):** no strong ETag and no pinned sha256 (e.g. only `Last-Modified`, as at NCBI) -> full download, never a ranged request; unknown expected size -> same. — Evidence: S11.1/11.3, S4.1.
12. **MUST Test (size guard):** body longer than the declared size -> abort, delete partial; shorter -> incomplete error, partial kept only as a resumable partial, never at the final name. — Evidence: S11.2.
13. **MUST Test (offline):** offline flag or env var (`1/true/yes/on`) + any http/https/ftp URL -> `OfflineException`-type error with no handler call; cached/verified file and a local path still returned; invalid env value -> error; explicit `false` overrides env. — Evidence: S11.4.
14. **MUST Test (manual supply):** caller path + optional expected sha256 -> verified and registered in the cache without any handler call; wrong digest -> failure; missing path -> clear error. — Evidence: S10.4 (`--already-downloaded-dir`), S8.4.
15. **MUST Test (COSMIC refusal):** a `cosmic.*` descriptor has `RequiresRegistration = true`, `AutoDownloadAllowed = false`, `Redistributable = false`; `FetchAsync` throws a licence/registration error **before any request**; the manual path works. — Evidence: S8.1, S8.4.
16. **MUST Test (auth-wall response):** a handler that answers `302 -> /login` then `200 text/html` for a non-HTML resource -> failure (not cached). — Evidence: S8.2.
17. **MUST Test (descriptor facts):** inventory rows are exactly as sourced: e.g. `gencode.v50.annotation.gtf.gz` size 124527720; UniProt human fasta size 7740211 and md5 `90bbb81def853de76e402571f730d27c`; MHCflurry `models_class1_presentation` sha256 `768e360832b3d45dfe9d5e8cde4ffcb90abdb87773ca65f3a86ba7cc20f614db` + size 160356140 (sha256 and size pinned together; one without the other is rejected); gnomAD licence CC0, IMGT/HLA CC BY-ND "do not mirror", UniProt CC BY 4.0, IEDB CC BY 4.0, MHCflurry Apache-2.0. — Evidence: S1, S3, S6.1, S7.5, S9.1, S10.2-3.
18. **MUST Test (redirect):** a `302` to another host is followed and validators come from the final response; the redirect URL is not stored as the resource identity. — Evidence: S10.5, S12 (general).
19. **MUST Test (cache hit):** an already verified file is returned with no handler call; a corrupted cached file (digest mismatch) raises and is not silently replaced unless `force`. — Evidence: S11.5.

### SHOULD

1. **SHOULD Test (base64 md5):** `hIvk2FyVO8c6jk8MlwJqcg==` decodes to `848be4d85c953bc73a8e4f0c97026a72`; a handler returning `x-goog-hash: md5=...` verifies the body. — Rationale/Evidence: S6.3 (decoded value = real ETag).
2. **SHOULD Test (metalink parse):** the UniProt XML fragment yields (name, size 7740211, md5 `90bbb81d...`). — Evidence: S3.2.
3. **SHOULD Test (COSMIC JSON checksum parse):** sha256 preferred over sha1/md5 when several are given. — Evidence: S8.3, S13.4.
4. **SHOULD Test (Content-Type ignored):** `.md5` served as `application/x-gzip` still parsed as text. — Evidence: S4.2.
5. **SHOULD Test (IEDB-style):** response with no `Content-Length`/`ETag`/`Accept-Ranges` and a `Range` request answered `200` -> download works only via restart; with a pinned sha256 it verifies, without one the result is reported "unverified". — Evidence: S9.2-3.
6. **SHOULD Test (`Accept-Ranges: none`/absent):** do not attempt a ranged request when the server said `none`; a missing header alone does not forbid it (RFC), but resume policy still needs a strong ETag/sha256. — Evidence: S12.8.
7. **SHOULD Test (weak ETag):** `W/"x"` is never sent in `If-Range`. — Evidence: S12.3, S12.4.
8. **SHOULD Test (disk space precheck):** declared size larger than free space -> early error, nothing written. — Evidence: S10 (size pinned), S11 (`space.py` raises `InsufficientSpaceError`), S1/S5/S6 sizes.
9. **SHOULD Test (alias resolution):** `latest`-style release resolved once and recorded in metadata; an old release name in `latest_release/` 404 is a clear error. — Evidence: S1.1, S3.1.
10. **SHOULD Test (concurrency):** two concurrent fetches of one resource yield one download and one valid file. — Evidence: S11.5 (file lock/private partial).
11. **SHOULD Test (cancel):** a cancelled token leaves no final file and a resumable partial. — Evidence: S11.5.
12. **SHOULD Test (IMGT release mismatch):** `Alignments_Rel_3660.zip` name vs `release_version.txt` 3.63.0 is surfaced as a warning, not silently reconciled. — Evidence: S7.1.

### COULD

1. **COULD Test (escaped name lines):** GNU escaped file names with a leading backslash. — S13.3.
2. **COULD Test (multi-part sources):** MHCflurry `part_urls` order/assembly then aggregate digest. — S10.2, S11.
3. **COULD Test (gnomAD shard set):** a descriptor expanding to 24 chromosome shards. — S6.4.
4. **COULD Test (Last-Modified-only validator):** accepted for `If-Range` only when no ETag and a sha256 is pinned. — S12.5, S11.3.
5. **COULD Test (real-network smoke, marked and excluded from the fast tier):** HEAD of the small files (`gencode ... tRNAs.gtf.gz`, `hla_prot.fasta`) against the live servers. — S1, S7 (documented in the hand-off package, not run in CI).

---

## Unreachable / not opened (not cited as evidence)

- https://www.ebi.ac.uk/about/terms-of-use (EMBL-EBI terms referenced by GENCODE): **not opened**; GENCODE licence text is therefore limited to the GENCODE sentence in S2.
- https://gnomad.broadinstitute.org/downloads and `/policies`: JavaScript application, no text via curl/WebFetch; the terms text was read from the project's own repository source file (S6) instead.
- IEDB terms page `terms_of_use_v3.php` and `help.iedb.org` (TLS certificate name mismatch, not bypassed): not readable; IEDB licence taken from the export page's embedded JSON-LD only (S9.1). A WebSearch snippet claiming "NIAID places no restrictions" and data.gov/Red Hat catalogue entries (ODbL / CC BY 4.0) were seen but **not opened and not cited**.
- https://cancer.sanger.ac.uk scripted-download help page (login required; no credential used): the exact authenticated download protocol is not documented here; COSMIC stays manual-only.
- `pooch` documentation/source: not opened (datacache and mhcflurry already provide a rank-3 reference; pooch adds nothing needed).
- dbSNP and ClinVar full files, gnomAD multi-GB shards, MHCflurry weight archives: only headers inspected; their bytes were not hashed.
- The Metalink 3.0 specification itself: not opened (the UniProt file was read as a data sample only).

## References

1. Fielding R, Nottingham M, Reschke J (eds) (2022). RFC 9110 HTTP Semantics (STD 97). https://www.rfc-editor.org/rfc/rfc9110.txt (sections 8.8.2.2, 8.8.3.2, 13.1.5, 14.1.2, 14.2, 14.3, 14.4, 15.3.7, 15.5.17)
2. GNU coreutils manual, md5sum / cksum output modes. https://www.gnu.org/software/coreutils/manual/html_node/cksum-output-modes.html ; https://www.gnu.org/software/coreutils/manual/html_node/md5sum-invocation.html
3. GENCODE human release 50 FTP directory and MD5SUMS. https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/ ; https://www.gencodegenes.org/pages/data_access.html
4. UniProt reference proteomes 2026_04, RELEASE.metalink and LICENSE. https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000005640/RELEASE.metalink ; https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/LICENSE
5. NCBI ClinVar FTP README and vcf_GRCh38. https://ftp.ncbi.nlm.nih.gov/pub/clinvar/README.txt ; https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/
6. NCBI Website and Data Usage Policies. https://www.ncbi.nlm.nih.gov/home/about/policies/
7. NCBI dbSNP build 157 FTP. https://ftp.ncbi.nlm.nih.gov/snp/latest_release/ (release_notes.txt, VCF/)
8. gnomAD Terms of use (source text). https://raw.githubusercontent.com/broadinstitute/gnomad-browser/main/browser/about/policies/terms.md ; bucket https://storage.googleapis.com/gcp-public-data--gnomad/ ; AWS registry https://registry.opendata.aws/broad-gnomad/
9. IPD-IMGT/HLA FTP, LICENCE.md, md5checksum.txt, release_version.txt. https://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/ (Barker DJ et al. Nucleic Acids Res 2026;54(D1):D1152-D1158, as cited in LICENCE.md)
10. COSMIC licensing and download pages. https://www.cosmickb.org/licensing/ ; https://cancer.sanger.ac.uk/cosmic/download/cosmic
11. IEDB database export. https://www.iedb.org/database_export_v3.php
12. O'Donnell T, Rubinsteyn A, et al. MHCflurry (sdist 2.5.45, Apache-2.0): downloads.yml, downloads.py, cli/downloads_command.py. https://pypi.org/project/mhcflurry/ ; https://github.com/openvax/mhcflurry
13. datacache 2.0.0 (OpenVax, Apache-2.0): resume.py, offline.py, download.py, bundle_store.py. https://pypi.org/project/datacache/

---

## Change History

- **2026-12-23**: Initial documentation (U1, Sources).
