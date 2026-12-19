# J7 tables: speed grid of C7 6739af03d (final candidate) (cp = native release binary of C7, ncbi = NCBI BLAST+ 2.17.0, v010 = LOSAT v0.1.0), all arms fresh in one run

## n16 wall (s, median of rounds 1-8; round 0 discarded) and ratios (median-of-wall ratio, min-max of per-round ratios)

| case | cp | ncbi | v010 | cp/ncbi (range) | cp/v010 (range) | rule cp/ncbi < 1 |
|---|---|---|---|---|---|---|
| bp | 2.86 | 9.0 | 15.8 | 0.318 (0.317-0.319) | 0.181 (0.180-0.183) | met |
| bpff | 4.07 | 14.6 | - | 0.278 (0.277-0.280) | - | met |
| mb | 3.88 | 10.3 | 57.7 | 0.377 (0.376-0.378) | 0.067 (0.067-0.067) | met |
| bn | 4.62 | 18.3 | 212.5 | 0.252 (0.249-0.279) | 0.022 (0.021-0.024) | met |
| dc | 0.95 | 3.1 | - | 0.307 (0.303-0.309) | - | met |
| bns | 1.60 | 29.2 | - | 0.055 (0.054-0.055) | - | met |
| tbn | 0.82 | 4.0 | - | 0.205 (0.204-0.209) | - | met |
| bx | 0.50 | 1.6 | - | 0.307 (0.305-0.313) | - | met |
| tbx | 4.64 | 3047 (1 run) | 187.8 | 0.0015 (1 run) | 0.025 (0.025-0.025) | met |

## n16 max RSS (MiB, median) and rc / output sha16 (all rounds incl. round 0)

| case | RSS cp | RSS ncbi | RSS v010 | RSS cp/ncbi | RSS cp/v010 | rc cp/ncbi/v010 | sha16 cp | ncbi | v010 |
|---|---|---|---|---|---|---|---|---|---|
| bp | 50 | 131 | 579 | 0.384 | 0.087 | 0/0/0 | 354b7a793402c0ac | 3a92bc0410a1ac8a | 354b7a793402c0ac |
| bpff | 102 | 583 | - | 0.175 | - | 0/0/- | 1dd47f97d8c77ca2 | f4ecd9f36f7f2ea1 | - |
| mb | 65 | 139 | 2033 | 0.465 | 0.032 | 0/0/0 | d43569878806e92e | d43569878806e92e | 5c0fdf432c4af9fc |
| bn | 71 | 1892 | 3859 | 0.038 | 0.018 | 0/0/0 | daa7e0ac3f5b5ff3 | daa7e0ac3f5b5ff3 | daa7e0ac3f5b5ff3 |
| dc | 109 | 685 | - | 0.159 | - | 0/0/- | 5c357f81bdcadee4 | 5c357f81bdcadee4 | - |
| bns | 93 | 412 | - | 0.226 | - | 0/0/- | 09cbdcfa3a4a428c | 09cbdcfa3a4a428c | - |
| tbn | 696 | 5543 | - | 0.126 | - | 0/0/- | ccf58c594ac285fb | ccf58c594ac285fb | - |
| bx | 18 | 95 | - | 0.189 | - | 0/0/- | aed21ad3e51aee38 | aed21ad3e51aee38 | - |
| tbx | 568 | 749 | 1616 | 0.759 | 0.352 | 0/0/0 | ea54151b99edecb9 | ea54151b99edecb9 (1 run) | d02ffd362e02c802 |

## n1 cycles:u (G; cp median of 5 runs, ncbi / v010 one run) and wall (s)

| case | cycles cp | ncbi | v010 | cp/ncbi | cp/v010 | wall cp | wall ncbi | wall v010 | wall cp/ncbi | wall cp/v010 | rule cp/ncbi < 1 (cycles) | (wall) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| bp | 135.7 | 421.2 | 598.5 | 0.322 | 0.227 | 43.7 | 135.4 | 193.6 | 0.323 | 0.226 | met | met |
| bpff | 157.6 | 680.6 | - | 0.232 | - | 52.5 | 228.8 | - | 0.230 | - | met | met |
| mb | 179.4 | 352.8 | 2902.4 | 0.509 | 0.062 | 57.0 | 111.0 | 920.9 | 0.513 | 0.062 | met | met |
| bn | 166.9 | 845.3 | 878.3 | 0.197 | 0.190 | 53.7 | 271.3 | 285.3 | 0.198 | 0.188 | met | met |
| dc | 28.1 | 135.9 | - | 0.207 | - | 9.2 | 44.9 | - | 0.205 | - | met | met |
| bns | 84.4 | 91.7 | - | 0.921 | - | 26.9 | 29.1 | - | 0.924 | - | met | met |
| tbn | 34.2 | 142.7 | - | 0.240 | - | 11.4 | 47.5 | - | 0.239 | - | met | met |
| bx | 24.0 | 56.0 | - | 0.429 | - | 7.6 | 17.9 | - | 0.428 | - | met | met |
| tbx | 194.6 | 19885.9 | 1602.9 | 0.010 | 0.121 | 63.0 | 6362.2 | 513.9 | 0.010 | 0.123 | met | met |

## n1 instructions:u (G; same medians)

| case | instr cp | ncbi | v010 | cp/ncbi | cp/v010 |
|---|---|---|---|---|---|
| bp | 330.4 | 873.5 | 1429.7 | 0.378 | 0.231 |
| bpff | 434.5 | 1200.3 | - | 0.362 | - |
| mb | 571.7 | 816.3 | 9143.4 | 0.700 | 0.063 |
| bn | 521.2 | 1637.7 | 2398.2 | 0.318 | 0.217 |
| dc | 83.0 | 170.7 | - | 0.486 | - |
| bns | 178.6 | 190.2 | - | 0.939 | - |
| tbn | 122.8 | 282.9 | - | 0.434 | - |
| bx | 62.4 | 124.2 | - | 0.502 | - |
| tbx | 436.5 | 3873.5 | 3015.0 | 0.113 | 0.145 |

## n1 per-arm rc / sha16 (all runs of an arm must agree) and wall (s, median) / max RSS (MiB)

| case | arm | runs | rc | sha16 | wall s (median) | RSS MiB (median) |
|---|---|---|---|---|---|---|
| bp | cp | 5 | 0 | 354b7a793402c0ac | 43.7 | 33 |
| bp | ncbi | 1 | 0 | 3a92bc0410a1ac8a | 135.4 | 77 |
| bp | v010 | 1 | 0 | 354b7a793402c0ac | 193.6 | 437 |
| bp | ncbis | 1 | 0 | 354b7a793402c0ac | 134.8 | 155 |
| bpff | cp | 5 | 0 | 1dd47f97d8c77ca2 | 52.5 | 84 |
| bpff | ncbi | 1 | 0 | f4ecd9f36f7f2ea1 | 228.8 | 95 |
| bpff | ncbis | 1 | 0 | 1dd47f97d8c77ca2 | 229.2 | 327 |
| mb | cp | 5 | 0 | d43569878806e92e | 57.0 | 42 |
| mb | ncbi | 1 | 0 | d43569878806e92e | 111.0 | 139 |
| mb | v010 | 1 | 0 | 5c0fdf432c4af9fc | 920.9 | 221 |
| bn | cp | 5 | 0 | daa7e0ac3f5b5ff3 | 53.7 | 43 |
| bn | ncbi | 1 | 0 | daa7e0ac3f5b5ff3 | 271.3 | 128 |
| bn | v010 | 1 | 0 | daa7e0ac3f5b5ff3 | 285.3 | 3834 |
| dc | cp | 5 | 0 | 5c357f81bdcadee4 | 9.2 | 90 |
| dc | ncbi | 1 | 0 | 5c357f81bdcadee4 | 44.9 | 150 |
| bns | cp | 5 | 0 | 09cbdcfa3a4a428c | 26.9 | 71 |
| bns | ncbi | 1 | 0 | 09cbdcfa3a4a428c | 29.1 | 390 |
| tbn | cp | 5 | 0 | ccf58c594ac285fb | 11.4 | 106 |
| tbn | ncbi | 1 | 0 | ccf58c594ac285fb | 47.5 | 1087 |
| bx | cp | 5 | 0 | aed21ad3e51aee38 | 7.6 | 19 |
| bx | ncbi | 1 | 0 | aed21ad3e51aee38 | 17.9 | 93 |
| tbx | cp | 5 | 0 | ea54151b99edecb9 | 63.0 | 162 |
| tbx | ncbi | 1 | 0 | ea54151b99edecb9 | 6362.2 | 305 |
| tbx | v010 | 1 | 0 | d02ffd362e02c802 | 513.9 | 841 |

n1 rows with rc != 0: none

## Checks

- rc values seen in n16 (all rounds) and n1 (all rows): ['0']

| case | arm | sha16 values n16 | sha16 values n1 | J2 sha16 | same as J2 | cp = ncbi (this run) | J2 cp = J2 ncbi |
|---|---|---|---|---|---|---|---|
| bp | cp | 354b7a793402c0ac | 354b7a793402c0ac | 354b7a793402c0ac | yes | no | no |
| bp | ncbi | 3a92bc0410a1ac8a | 3a92bc0410a1ac8a | 3a92bc0410a1ac8a | yes | - | - |
| bp | v010 | 354b7a793402c0ac | 354b7a793402c0ac | 354b7a793402c0ac | yes | - | - |
| bpff | cp | 1dd47f97d8c77ca2 | 1dd47f97d8c77ca2 | 1dd47f97d8c77ca2 | yes | no | no |
| bpff | ncbi | f4ecd9f36f7f2ea1 | f4ecd9f36f7f2ea1 | f4ecd9f36f7f2ea1 | yes | - | - |
| mb | cp | d43569878806e92e | d43569878806e92e | d43569878806e92e | yes | yes | yes |
| mb | ncbi | d43569878806e92e | d43569878806e92e | d43569878806e92e | yes | - | - |
| mb | v010 | 5c0fdf432c4af9fc | 5c0fdf432c4af9fc | 5c0fdf432c4af9fc | yes | - | - |
| bn | cp | daa7e0ac3f5b5ff3 | daa7e0ac3f5b5ff3 | daa7e0ac3f5b5ff3 | yes | yes | yes |
| bn | ncbi | daa7e0ac3f5b5ff3 | daa7e0ac3f5b5ff3 | daa7e0ac3f5b5ff3 | yes | - | - |
| bn | v010 | daa7e0ac3f5b5ff3 | daa7e0ac3f5b5ff3 | daa7e0ac3f5b5ff3 | yes | - | - |
| dc | cp | 5c357f81bdcadee4 | 5c357f81bdcadee4 | 5c357f81bdcadee4 | yes | yes | yes |
| dc | ncbi | 5c357f81bdcadee4 | 5c357f81bdcadee4 | 5c357f81bdcadee4 | yes | - | - |
| bns | cp | 09cbdcfa3a4a428c | 09cbdcfa3a4a428c | 09cbdcfa3a4a428c | yes | yes | yes |
| bns | ncbi | 09cbdcfa3a4a428c | 09cbdcfa3a4a428c | 09cbdcfa3a4a428c | yes | - | - |
| tbn | cp | ccf58c594ac285fb | ccf58c594ac285fb | ccf58c594ac285fb | yes | yes | yes |
| tbn | ncbi | ccf58c594ac285fb | ccf58c594ac285fb | ccf58c594ac285fb | yes | - | - |
| bx | cp | aed21ad3e51aee38 | aed21ad3e51aee38 | aed21ad3e51aee38 | yes | yes | yes |
| bx | ncbi | aed21ad3e51aee38 | aed21ad3e51aee38 | aed21ad3e51aee38 | yes | - | - |
| tbx | cp | ea54151b99edecb9 | ea54151b99edecb9 | ea54151b99edecb9 | yes | yes | yes |
| tbx | ncbi | ea54151b99edecb9 | ea54151b99edecb9 | ea54151b99edecb9 | yes | - | - |
| tbx | v010 | d02ffd362e02c802 | d02ffd362e02c802 | d02ffd362e02c802 | yes | - | - |

sha16 differences cp vs J2 cp: none

Rule cp/ncbi < 1: n16 wall met: bp bpff mb bn dc bns tbn bx tbx; not met: none
n1 cycles met: bp bpff mb bn dc bns tbn bx tbx; not met: none
n1 wall met: bp bpff mb bn dc bns tbn bx tbx; not met: none

## C7 vs C6 (cp/ncbi, same-run ratios; absolute times across runs are not comparable: node-0 timed leases share the node, ~20 % slower there, and the n1 lanes ran while other untimed jobs ran on node 0)

| case | n16 wall C6 | n16 wall C7 | diff (C7-C6) | n1 cycles C6 | n1 cycles C7 | diff (C7-C6) |
|---|---|---|---|---|---|---|
| bp | 0.317 | 0.318 | +0.001 | 0.319 | 0.322 | +0.003 |
| bpff | 0.278 | 0.278 | +0.001 | 0.239 | 0.232 | -0.007 |
| mb | 0.377 | 0.377 | +0.001 | 0.508 | 0.509 | +0.000 |
| bn | 0.251 | 0.252 | +0.001 | 0.202 | 0.197 | -0.004 |
| dc | 0.307 | 0.307 | -0.000 | 0.204 | 0.207 | +0.003 |
| bns | 0.055 | 0.055 | -0.000 | 0.878 | 0.921 | +0.043 |
| tbn | 0.207 | 0.205 | -0.002 | 0.250 | 0.240 | -0.010 |
| bx | 0.306 | 0.307 | +0.001 | 0.428 | 0.429 | +0.001 |
| tbx | 0.002 | 0.002 | -0.000 | 0.009 | 0.010 | +0.000 |

## sha16 C7 vs C6 (all arms, n16 + n1 rows)

Differences from C6: none (every arm of every case has the same sha16 set as C6)
