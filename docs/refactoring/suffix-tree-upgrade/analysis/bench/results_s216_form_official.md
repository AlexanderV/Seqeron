# Hand-off form (package s1b-handoff, work package 1b.9f)

Generated 2026-12-15T05:17:39Z by package commit `unknown`. The numbers below are what the scripts measured; send `form.json` back (by hand: nothing is sent anywhere).

## Environment

| item | value |
|---|---|
| arch | x86_64 |
| image_arch | unknown |
| process_arch | X64 |
| emulation | no |
| kernel | 6.18.44-fc-v1782 |
| cores | 4 |
| cpu_limit | max |
| mem_total_bytes | 16868556800 |
| cgroup_version | 1 |
| cgroup_memory_limit | 14338273280 |
| fs_type | ext2/ext3/ext4 |
| disk_free_bytes | 37535195136 |
| dotnet | 10.0.14 |
| crc32c_hardware | True |
| crc32c_instruction | Sse42.X64.Crc32 |
| crc32c_table_equals_hardware | True |
| rssanon_source | proc |
| preflight_result | OK |

## Run dna-n100000000: dna, n = 100,000,000, resume off, 4 threads

| item | value |
|---|---|
| attempts (exit codes) | 0 |
| seconds inside the build (sum) / wall (sum) | 19.709 / 19.717 |
| phase seconds | scan 0.2, pack 0.3, ph1 0.3, ph23 6.3, ph45 9.3, bwt 2.2, psi 0.7, crc 0.3, seal 0.0 |
| container bytes | 1325019393 (13.25 per symbol) |
| peak scratch bytes (build counter) / sampled on disk | 1200000000 / 1200025600 |
| peak of everything on the volume (sampled) | 2525052928 |
| RssAnon peak MB: build's own sampler / independent sampler (proc) | 154.128384 / 154.128384 (gate 320) |
| container SHA-256 | `d6717e642c1b1a1e51118b1d3c91154f0f1a61fcac89eb150b728c52b719b916` |
| e8-verify --container | pass, 5.593394 s |
| Structure level | pass, 30.089139835 s |
| queries | pass: 1500 queries, search mismatches 0, engine skipped / mismatches 0 |

## Run dna-n100000000-b: dna, n = 100,000,000, resume off, 4 threads

| item | value |
|---|---|
| attempts (exit codes) | 0 |
| seconds inside the build (sum) / wall (sum) | 20.422 / 20.434 |
| phase seconds | scan 0.2, pack 0.5, ph1 0.3, ph23 6.5, ph45 9.3, bwt 2.4, psi 0.8, crc 0.3, seal 0.0 |
| container bytes | 1325019393 (13.25 per symbol) |
| peak scratch bytes (build counter) / sampled on disk | 1200000000 / 1015443456 |
| peak of everything on the volume (sampled) | 2340470784 |
| RssAnon peak MB: build's own sampler / independent sampler (proc) | 152.645632 / 152.645632 (gate 320) |
| container SHA-256 | `d6717e642c1b1a1e51118b1d3c91154f0f1a61fcac89eb150b728c52b719b916` |
| e8-verify --container | pass, 5.008653 s |
| Structure level | pass, 27.336666061 s |
| queries | pass: 1500 queries, search mismatches 0, engine skipped / mismatches 0 |

## Run dna-n100000000-core: dna, n = 100,000,000, resume off, 4 threads

| item | value |
|---|---|
| attempts (exit codes) | 0 |
| seconds inside the build (sum) / wall (sum) | 15.122 / 15.13 |
| phase seconds | scan 0.2, pack 0.3, ph1 0.3, ph23 6.0, ph45 8.1, crc 0.2, seal 0.0 |
| container bytes | 925016321 (9.25 per symbol) |
| peak scratch bytes (build counter) / sampled on disk | 1200000000 / 1008021504 |
| peak of everything on the volume (sampled) | 1933045760 |
| RssAnon peak MB: build's own sampler / independent sampler (proc) | 154.021888 / 154.021888 (gate 320) |
| container SHA-256 | `4741f0ba8eb71a296fdd45af545ace0be5d38b7f7a4473703530847dc8c0e84a` |
| e8-verify --container | pass, 4.606274 s |
| Structure level | pass, 20.974678565 s |
| queries | pass: 1500 queries, search mismatches 0, engine skipped / mismatches 0 |

## Run dna-n100000000-core-b: dna, n = 100,000,000, resume off, 4 threads

| item | value |
|---|---|
| attempts (exit codes) | 0 |
| seconds inside the build (sum) / wall (sum) | 16.147 / 16.155 |
| phase seconds | scan 0.2, pack 0.3, ph1 0.3, ph23 6.4, ph45 8.7, crc 0.2, seal 0.0 |
| container bytes | 925016321 (9.25 per symbol) |
| peak scratch bytes (build counter) / sampled on disk | 1200000000 / 1116217344 |
| peak of everything on the volume (sampled) | 2041241600 |
| RssAnon peak MB: build's own sampler / independent sampler (proc) | 154.701824 / 154.673152 (gate 320) |
| container SHA-256 | `4741f0ba8eb71a296fdd45af545ace0be5d38b7f7a4473703530847dc8c0e84a` |
| e8-verify --container | pass, 5.232285 s |
| Structure level | pass, 25.446845436 s |
| queries | pass: 1500 queries, search mismatches 0, engine skipped / mismatches 0 |

## Run dna-n500000000: dna, n = 500,000,000, resume on, 4 threads

| item | value |
|---|---|
| attempts (exit codes) | 0 |
| seconds inside the build (sum) / wall (sum) | 130.249 / 130.26 |
| phase seconds | scan 0.7, pack 1.5, ph1 2.1, ph23 39.0, ph45 57.6, bwt 20.6, psi 4.7, crc 1.6, seal 0.0 |
| container bytes | 6625019137 (13.25 per symbol) |
| peak scratch bytes (build counter) / sampled on disk | 6000000000 / 5987676160 |
| peak of everything on the volume (sampled) | 12612702208 |
| RssAnon peak MB: build's own sampler / independent sampler (proc) | 165.548032 / 165.548032 (gate 320) |
| container SHA-256 | `ab8da4b17cbf71226784d6214cd1707a03073fdbc33531c4f33e5c8358c6cfed` |
| e8-verify --container | pass, 32.843067 s |
| Structure level | pass, 164.172517703 s |
| queries | pass: 1500 queries, search mismatches 0, engine skipped / mismatches 0 |

## Run dna-n500000000-b: dna, n = 500,000,000, resume off, 4 threads

| item | value |
|---|---|
| attempts (exit codes) | 0 |
| seconds inside the build (sum) / wall (sum) | 133.923 / 133.931 |
| phase seconds | scan 0.7, pack 1.6, ph1 1.9, ph23 41.0, ph45 58.2, bwt 24.2, psi 4.6, crc 1.5, seal 0.0 |
| container bytes | 6625019137 (13.25 per symbol) |
| peak scratch bytes (build counter) / sampled on disk | 6000000000 / 5939322880 |
| peak of everything on the volume (sampled) | 12564348928 |
| RssAnon peak MB: build's own sampler / independent sampler (proc) | 158.584832 / 158.584832 (gate 320) |
| container SHA-256 | `ab8da4b17cbf71226784d6214cd1707a03073fdbc33531c4f33e5c8358c6cfed` |
| e8-verify --container | pass, 32.48568 s |
| Structure level | not_run, None s |
| queries | not_run: None queries, search mismatches None, engine None / mismatches None |

## Run dna-n500000000-core: dna, n = 500,000,000, resume off, 4 threads

| item | value |
|---|---|
| attempts (exit codes) | 0 |
| seconds inside the build (sum) / wall (sum) | 95.304 / 95.313 |
| phase seconds | scan 0.7, pack 1.6, ph1 1.7, ph23 34.2, ph45 55.8, crc 1.2, seal 0.0 |
| container bytes | 4625016065 (9.25 per symbol) |
| peak scratch bytes (build counter) / sampled on disk | 6000000000 / 6000193536 |
| peak of everything on the volume (sampled) | 10625216512 |
| RssAnon peak MB: build's own sampler / independent sampler (proc) | 159.5392 / 159.5392 (gate 320) |
| container SHA-256 | `585e0c4b653bc034f0ee8a14d13b99e49a1f86294210d42784c40176f6363517` |
| e8-verify --container | pass, 40.078551 s |
| Structure level | pass, 178.619690514 s |
| queries | pass: 1500 queries, search mismatches 0, engine skipped / mismatches 0 |

## Run dna-n500000000-core-b: dna, n = 500,000,000, resume off, 4 threads

| item | value |
|---|---|
| attempts (exit codes) | 0 |
| seconds inside the build (sum) / wall (sum) | 104.307 / 104.32 |
| phase seconds | scan 0.8, pack 1.6, ph1 1.8, ph23 40.2, ph45 58.7, crc 1.1, seal 0.0 |
| container bytes | 4625016065 (9.25 per symbol) |
| peak scratch bytes (build counter) / sampled on disk | 6000000000 / 5935087616 |
| peak of everything on the volume (sampled) | 10560110592 |
| RssAnon peak MB: build's own sampler / independent sampler (proc) | 165.654528 / 165.654528 (gate 320) |
| container SHA-256 | `585e0c4b653bc034f0ee8a14d13b99e49a1f86294210d42784c40176f6363517` |
| e8-verify --container | pass, 32.406197 s |
| Structure level | not_run, None s |
| queries | not_run: None queries, search mismatches None, engine None / mismatches None |

## Run dna-n500000000-f: dna, n = 500,000,000, resume on, 4 threads

| item | value |
|---|---|
| attempts (exit codes) | 0 |
| seconds inside the build (sum) / wall (sum) | 139.973 / 139.982 |
| phase seconds | scan 0.7, pack 1.7, ph1 2.5, ph23 42.5, ph45 60.2, bwt 24.6, psi 4.1, crc 1.6, seal 0.0 |
| container bytes | 6625019137 (13.25 per symbol) |
| peak scratch bytes (build counter) / sampled on disk | 6000000000 / 6000189440 |
| peak of everything on the volume (sampled) | 12625215488 |
| RssAnon peak MB: build's own sampler / independent sampler (proc) | 166.350848 / 166.33856 (gate 320) |
| container SHA-256 | `ab8da4b17cbf71226784d6214cd1707a03073fdbc33531c4f33e5c8358c6cfed` |
| e8-verify --container | pass, 33.021992 s |
| Structure level | pass, 169.283695657 s |
| queries | pass: 1500 queries, search mismatches 0, engine skipped / mismatches 0 |

## Run genome-n100000000: genome, n = 100,000,000, resume off, 4 threads

| item | value |
|---|---|
| attempts (exit codes) | 0 |
| seconds inside the build (sum) / wall (sum) | 20.363 / 20.371 |
| phase seconds | scan 0.2, pack 0.4, ph1 0.9, ph23 6.5, ph45 8.6, bwt 2.5, psi 0.9, crc 0.3, seal 0.0 |
| container bytes | 1348644448 (13.49 per symbol) |
| peak scratch bytes (build counter) / sampled on disk | 1200000000 / 1200025600 |
| peak of everything on the volume (sampled) | 2537553920 |
| RssAnon peak MB: build's own sampler / independent sampler (proc) | 183.312384 / 183.312384 (gate 320) |
| container SHA-256 | `18f5e260c66f91ba9eb285e9cd15a5949772af133706d7a4e1923aa026eeb4c1` |
| e8-verify --container | pass, 6.590704 s |
| Structure level | pass, 24.906658769 s |
| queries | pass: 1500 queries, search mismatches 0, engine skipped / mismatches 0 |

## Run genome-n100000000-b: genome, n = 100,000,000, resume off, 4 threads

| item | value |
|---|---|
| attempts (exit codes) | 0 |
| seconds inside the build (sum) / wall (sum) | 25.834 / 25.842 |
| phase seconds | scan 0.2, pack 0.4, ph1 1.3, ph23 7.9, ph45 10.6, bwt 4.3, psi 0.8, crc 0.3, seal 0.0 |
| container bytes | 1348644448 (13.49 per symbol) |
| peak scratch bytes (build counter) / sampled on disk | 1200000000 / 1104023552 |
| peak of everything on the volume (sampled) | 2441551872 |
| RssAnon peak MB: build's own sampler / independent sampler (proc) | 184.102912 / 184.102912 (gate 320) |
| container SHA-256 | `18f5e260c66f91ba9eb285e9cd15a5949772af133706d7a4e1923aa026eeb4c1` |
| e8-verify --container | pass, 8.135073 s |
| Structure level | pass, 28.569589182 s |
| queries | pass: 1500 queries, search mismatches 0, engine skipped / mismatches 0 |

## Run genome-n100000000-core: genome, n = 100,000,000, resume off, 4 threads

| item | value |
|---|---|
| attempts (exit codes) | 0 |
| seconds inside the build (sum) / wall (sum) | 17.9 / 17.909 |
| phase seconds | scan 0.2, pack 0.4, ph1 1.1, ph23 7.5, ph45 8.2, crc 0.2, seal 0.4 |
| container bytes | 948641376 (9.49 per symbol) |
| peak scratch bytes (build counter) / sampled on disk | 1200000000 / 1167765504 |
| peak of everything on the volume (sampled) | 2105290752 |
| RssAnon peak MB: build's own sampler / independent sampler (proc) | 181.686272 / 181.686272 (gate 320) |
| container SHA-256 | `5b9bca8e7ee8221e03dd05e5bfb853cbeb2c7353a5f6724c5361eaa4263ce454` |
| e8-verify --container | pass, 7.022479 s |
| Structure level | pass, 26.03977928 s |
| queries | pass: 1500 queries, search mismatches 0, engine skipped / mismatches 0 |

## Run genome-n100000000-core-b: genome, n = 100,000,000, resume off, 4 threads

| item | value |
|---|---|
| attempts (exit codes) | 0 |
| seconds inside the build (sum) / wall (sum) | 19.742 / 19.752 |
| phase seconds | scan 0.2, pack 0.4, ph1 1.2, ph23 7.4, ph45 10.3, crc 0.2, seal 0.0 |
| container bytes | 948641376 (9.49 per symbol) |
| peak scratch bytes (build counter) / sampled on disk | 1200000000 / 1186045952 |
| peak of everything on the volume (sampled) | 2123571200 |
| RssAnon peak MB: build's own sampler / independent sampler (proc) | 181.829632 / 181.829632 (gate 320) |
| container SHA-256 | `5b9bca8e7ee8221e03dd05e5bfb853cbeb2c7353a5f6724c5361eaa4263ce454` |
| e8-verify --container | pass, 7.889801 s |
| Structure level | pass, 32.749666967 s |
| queries | pass: 1500 queries, search mismatches 0, engine skipped / mismatches 0 |

## Run genome-n500000000: genome, n = 500,000,000, resume off, 4 threads

| item | value |
|---|---|
| attempts (exit codes) | 0 |
| seconds inside the build (sum) / wall (sum) | 151.864 / 151.873 |
| phase seconds | scan 0.7, pack 1.9, ph1 7.3, ph23 50.1, ph45 61.0, bwt 24.8, psi 3.8, crc 1.7, seal 0.0 |
| container bytes | 6749370560 (13.50 per symbol) |
| peak scratch bytes (build counter) / sampled on disk | 6000000000 / 5942968320 |
| peak of everything on the volume (sampled) | 12630495232 |
| RssAnon peak MB: build's own sampler / independent sampler (proc) | 304.369664 / 304.369664 (gate 320) |
| container SHA-256 | `a825534a31c0cc93ade13f83ce053072c16cbdcdf74d245badc425cb66078dfd` |
| e8-verify --container | pass, 40.774797 s |
| Structure level | pass, 170.837127348 s |
| queries | pass: 1500 queries, search mismatches 0, engine skipped / mismatches 0 |

## Run genome-n500000000-b: genome, n = 500,000,000, resume off, 4 threads

| item | value |
|---|---|
| attempts (exit codes) | 0 |
| seconds inside the build (sum) / wall (sum) | 142.971 / 142.983 |
| phase seconds | scan 0.7, pack 1.7, ph1 5.9, ph23 45.3, ph45 58.7, bwt 24.6, psi 3.9, crc 1.8, seal 0.0 |
| container bytes | 6749370560 (13.50 per symbol) |
| peak scratch bytes (build counter) / sampled on disk | 6000000000 / 5962104832 |
| peak of everything on the volume (sampled) | 12649631744 |
| RssAnon peak MB: build's own sampler / independent sampler (proc) | 309.63712 / 309.63712 (gate 320) |
| container SHA-256 | `a825534a31c0cc93ade13f83ce053072c16cbdcdf74d245badc425cb66078dfd` |
| e8-verify --container | pass, 39.470373 s |
| Structure level | not_run, None s |
| queries | not_run: None queries, search mismatches None, engine None / mismatches None |

## Run genome-n500000000-core: genome, n = 500,000,000, resume off, 4 threads

| item | value |
|---|---|
| attempts (exit codes) | 0 |
| seconds inside the build (sum) / wall (sum) | 114.423 / 114.432 |
| phase seconds | scan 0.7, pack 1.7, ph1 6.4, ph23 47.6, ph45 56.9, crc 1.2, seal 0.0 |
| container bytes | 4749367488 (9.50 per symbol) |
| peak scratch bytes (build counter) / sampled on disk | 6000000000 / 5972328448 |
| peak of everything on the volume (sampled) | 10659852288 |
| RssAnon peak MB: build's own sampler / independent sampler (proc) | 310.140928 / 310.140928 (gate 320) |
| container SHA-256 | `3b7d7be134d13fe1124e3217a584eb76cd001223ac75ec3e84cc80c9130ad0a6` |
| e8-verify --container | pass, 39.153866 s |
| Structure level | pass, 172.956540491 s |
| queries | pass: 1500 queries, search mismatches 0, engine skipped / mismatches 0 |

## Run genome-n500000000-core-b: genome, n = 500,000,000, resume off, 4 threads

| item | value |
|---|---|
| attempts (exit codes) | 0 |
| seconds inside the build (sum) / wall (sum) | 113.953 / 113.961 |
| phase seconds | scan 0.7, pack 1.9, ph1 6.3, ph23 43.2, ph45 60.7, crc 1.1, seal 0.0 |
| container bytes | 4749367488 (9.50 per symbol) |
| peak scratch bytes (build counter) / sampled on disk | 6000000000 / 5934284800 |
| peak of everything on the volume (sampled) | 10621808640 |
| RssAnon peak MB: build's own sampler / independent sampler (proc) | 304.644096 / 304.644096 (gate 320) |
| container SHA-256 | `3b7d7be134d13fe1124e3217a584eb76cd001223ac75ec3e84cc80c9130ad0a6` |
| e8-verify --container | pass, 40.160626 s |
| Structure level | not_run, None s |
| queries | not_run: None queries, search mismatches None, engine None / mismatches None |

## Run genome-n500000000-core-f: genome, n = 500,000,000, resume off, 4 threads

| item | value |
|---|---|
| attempts (exit codes) | 0 |
| seconds inside the build (sum) / wall (sum) | 110.132 / 110.141 |
| phase seconds | scan 0.7, pack 1.8, ph1 6.5, ph23 43.5, ph45 56.4, crc 1.1, seal 0.0 |
| container bytes | 4749367488 (9.50 per symbol) |
| peak scratch bytes (build counter) / sampled on disk | 6000000000 / 5936316416 |
| peak of everything on the volume (sampled) | 10623840256 |
| RssAnon peak MB: build's own sampler / independent sampler (proc) | 304.504832 / 304.504832 (gate 320) |
| container SHA-256 | `3b7d7be134d13fe1124e3217a584eb76cd001223ac75ec3e84cc80c9130ad0a6` |
| e8-verify --container | pass, 37.49497 s |
| Structure level | pass, 152.707741728 s |
| queries | pass: 1500 queries, search mismatches 0, engine skipped / mismatches 0 |

## Tests

| set | status | passed | failed | skipped | seconds |
|---|---|---|---|---|---|
