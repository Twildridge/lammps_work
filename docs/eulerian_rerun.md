# Eulerian strain: rerun of 2026-12-21

The compression analysis now divides by the Eulerian strain (`STRAIN_FRAME = 'eulerian'`, the default in `uni.Config` and `iso.Config`): −ε_zz = L₀/L − 1 = 1/J − 1 for uniaxial compression and 1/J − 1 = V₀/V − 1 for isotropic compression, with J = V/V₀. Before this date it divided by the Lagrangian strain 1 − J. `STRAIN_FRAME = 'lagrangian'` reproduces the old numbers. The definitions are in `docs/analysis.md` (conventions) and in sections 6.1b to 6.1g of the methods notes.

Old = the notebooks as executed on 2026-12-21 before the change. New = the same notebooks rerun in place after it (`scripts/tests/rerun_notebooks.py`, sync off, no download). Intervals are 95 %. Levels are named by their file tag (the deck's target 1 − L/L₀ or 1 − V/V₀), which did not change.

## Checks

- With `STRAIN_FRAME = 'lagrangian'` the library returns the pre-change values exactly: 3711 scalars over the four compression runs (every scalar of every level, leaving out the closure columns that depend on the hand-set `M_REF`), 0 differ.
- New secant = old secant × J at every level, J from the measured (displacement-profile) strain of that level. Largest relative miss over M_network, M_piston, G_xx, G_yy, K (uniaxial), δ in the two uniaxial records: 4 × 10⁻¹⁶. Isotropic K_network, K_plates, δ: below 10⁻¹² (same libraries, in-memory comparison; the isotropic notebooks write no record).
- Stress increments, D_c (unload) and D_m are identical in both frames.
- G from shear is unchanged: the `G_record.json` of random_10b_wide_shear_1 and `G_record_latest.json` are identical to the copies taken before the change, and all 140 G scalars of the lattice shear sweep are equal from the old and the new library. (The lattice sweep's record file had last been written on 2026-12-16, before the 2026-12-18 error-analysis change; its plate and series intervals moved for that reason, with G_network unchanged.)
- Interval bounds do not follow × J exactly where the strain's own error enters (piston and plate moduli by 0.2 to 0.3 %): the relative half-width of the strain is larger by 1/J in the Eulerian measure.
- Tests: `lib_headless_test.py` (both frames, on fixtures built in either frame), `run_plot_tests.sh`, `run_notebook_tests.sh`, `errors_test.py`, `dc_convention_test.py` pass.

## Uniaxial sweep (random_10b_wide_comp_sweep_1)

| level | J | strain 1 − J → 1/J − 1 | M_network | M_piston |
|---|---|---|---|---|
| 0.10 | 0.9233 | 0.0767 → 0.0830 | 0.2057 [0.1817, 0.2296] → 0.1899 [0.1677, 0.2121] | 0.2175 [0.2021, 0.2329] → 0.2008 [0.1864, 0.2152] |
| 0.15 | 0.8777 | 0.1223 → 0.1393 | 0.2116 [0.1871, 0.2265] → 0.1857 [0.1640, 0.1990] | 0.2183 [0.1995, 0.2276] → 0.1916 [0.1747, 0.2002] |
| 0.20 | 0.8290 | 0.1710 → 0.2063 | 0.2431 [0.2334, 0.2527] → 0.2015 [0.1934, 0.2096] | 0.2490 [0.2435, 0.2546] → 0.2064 [0.2017, 0.2112] |
| 0.30 | 0.7311 | 0.2689 → 0.3679 | 0.3025 [0.2866, 0.3173] → 0.2212 [0.2093, 0.2322] | 0.3068 [0.2986, 0.3138] → 0.2243 [0.2178, 0.2299] |
| 0.40 | 0.6303 | 0.3697 → 0.5866 | 0.4390 [0.4245, 0.4529] → 0.2767 [0.2674, 0.2856] | 0.4446 [0.4389, 0.4496] → 0.2802 [0.2763, 0.2838] |

| level | G_xx = (σ′_zz − σ′_xx)/2ε | G_yy | K = ΔΠ/strain (uniaxial hold) | δ (leftover relaxation) |
|---|---|---|---|---|
| 0.10 | 0.0480 [0.0395, 0.0565] → 0.0443 [0.0364, 0.0522] | 0.0496 [0.0395, 0.0597] → 0.0458 [0.0365, 0.0551] | 0.1406 [0.1115, 0.1696] → 0.1298 [0.1029, 0.1567] | 0.0000 → 0.0000 |
| 0.15 | 0.0483 [0.0411, 0.0537] → 0.0424 [0.0361, 0.0472] | 0.0485 [0.0413, 0.0551] → 0.0426 [0.0363, 0.0484] | 0.1470 [0.1215, 0.1630] → 0.1291 [0.1066, 0.1431] | 0.0096 → 0.0084 |
| 0.20 | 0.0502 [0.0432, 0.0550] → 0.0416 [0.0358, 0.0456] | 0.0490 [0.0440, 0.0540] → 0.0406 [0.0365, 0.0448] | 0.1769 [0.1646, 0.1893] → 0.1467 [0.1364, 0.1569] | 0.0000 → 0.0000 |
| 0.30 | 0.0513 [0.0481, 0.0545] → 0.0375 [0.0351, 0.0399] | 0.0515 [0.0478, 0.0552] → 0.0377 [0.0349, 0.0404] | 0.2340 [0.2181, 0.2487] → 0.1710 [0.1593, 0.1820] | 0.0011 → 0.0008 |
| 0.40 | 0.0557 [0.0510, 0.0584] → 0.0351 [0.0321, 0.0368] | 0.0556 [0.0509, 0.0588] → 0.0350 [0.0320, 0.0371] | 0.3648 [0.3519, 0.3771] → 0.2299 [0.2217, 0.2378] | 0.0007 → 0.0004 |

| level | D_c, unload (unchanged) | κ = D_c/M_network | κ = D_c/M_piston |
|---|---|---|---|
| 0.10 | 0.1228 [0.1142, 0.1452] | 0.597 [0.497, 0.799] → 0.647 [0.538, 0.866] | 0.565 [0.490, 0.719] → 0.612 [0.530, 0.779] |
| 0.15 | 0.1304 [0.1261, 0.1350] | 0.616 [0.557, 0.721] → 0.702 [0.633, 0.823] | 0.597 [0.554, 0.677] → 0.680 [0.630, 0.773] |
| 0.20 | 0.1084 [0.1027, 0.1131] | 0.446 [0.406, 0.485] → 0.538 [0.490, 0.585] | 0.435 [0.403, 0.465] → 0.525 [0.486, 0.561] |
| 0.30 | 0.0832 [0.0784, 0.0909] | 0.275 [0.247, 0.317] → 0.376 [0.338, 0.434] | 0.271 [0.250, 0.304] → 0.371 [0.341, 0.417] |
| 0.40 | 0.0630 [0.0600, 0.0736] | 0.144 [0.132, 0.173] → 0.228 [0.210, 0.275] | 0.142 [0.133, 0.168] → 0.225 [0.211, 0.266] |

Small-strain slope (through the zero-strain reading, first 3 levels):

| | old | new |
|---|---|---|
| M_network | 0.2293 [0.2059, 0.2526] | 0.1959 [0.1863, 0.2055] |
| M_piston | 0.2362 [0.2136, 0.2587] | 0.2017 [0.1931, 0.2103] |

The slope is a fit through several levels, so it does not scale by one J; it drops by 15 %. The three levels lie closer to a line in the Eulerian strain (interval scale factor 2.71 → 1.31), which is why the interval is narrower. This value is the `M_REF` of the isotropic sweep and manuscript notebooks: 0.229 (0.206, 0.253) → 0.196 (0.186, 0.206), updated in both Config cells.

## Uniaxial single run (random_16M_comp_1, level 0.10)

| quantity | old → new |
|---|---|
| strain (J = 0.9227) | 0.0773 → 0.0838 |
| M_network | 0.1968 [0.1770, 0.2166] → 0.1816 [0.1633, 0.1999] |
| M_piston | 0.2066 [0.1943, 0.2188] → 0.1906 [0.1793, 0.2019] |
| G_xx | 0.0467 [0.0376, 0.0552] → 0.0431 [0.0347, 0.0509] |
| G_yy | 0.0474 [0.0375, 0.0574] → 0.0438 [0.0346, 0.0529] |
| K (uniaxial hold) | 0.1340 [0.1107, 0.1573] → 0.1236 [0.1021, 0.1451] |
| δ | 0.0000 → 0.0000 |
| D_c, unload | 0.1234 [0.1145, 0.1417] (unchanged) |
| κ = D_c/M_network | 0.627 [0.528, 0.801] → 0.679 [0.573, 0.868] |
| κ = D_c/M_piston | 0.597 [0.523, 0.729] → 0.647 [0.567, 0.790] |

This run's record is the one the permeation notebook checks against and the one `lib/perm_plan.py` plans from (`compression_records/`): its M_small_net went 0.1968 → 0.1816, so a new plan's dP = 2 · EPS_FEED · M is 8 % lower for the same EPS_FEED.

## Isotropic sweep (random_10b_cube10_iso_sweep_2)

| level | J | volume strain 1 − J → 1/J − 1 | K_network | K_plates | δ |
|---|---|---|---|---|---|
| 0.1426 | 0.9131 | 0.0869 → 0.0952 | 0.1482 [0.1361, 0.1602] → 0.1353 [0.1241, 0.1465] | 0.1542 [0.1477, 0.1607] → 0.1408 [0.1345, 0.1471] | 0.0000 → 0.0000 |
| 0.1826 | 0.8872 | 0.1128 → 0.1271 | 0.1714 [0.1601, 0.1827] → 0.1521 [0.1419, 0.1622] | 0.1737 [0.1670, 0.1804] → 0.1541 [0.1480, 0.1603] | 0.0000 → 0.0000 |
| 0.2213 | 0.8519 | 0.1481 → 0.1738 | 0.1711 [0.1614, 0.1808] → 0.1458 [0.1372, 0.1543] | 0.1760 [0.1708, 0.1812] → 0.1500 [0.1451, 0.1548] | 0.0001 → 0.0001 |
| 0.271 | 0.8129 | 0.1871 → 0.2302 | 0.1966 [0.1901, 0.2031] → 0.1598 [0.1544, 0.1653] | 0.2025 [0.1995, 0.2054] → 0.1646 [0.1618, 0.1674] | 0.0000 → 0.0000 |
| 0.3859 | 0.7097 | 0.2903 → 0.4091 | 0.2756 [0.2699, 0.2808] → 0.1956 [0.1914, 0.1994] | 0.2887 [0.2861, 0.2908] → 0.2049 [0.2026, 0.2068] | 0.0005 → 0.0004 |

| level | D_m, unload (unchanged) | κ = D_m/K_network | G = ¾(M_REF − K) | D_c = (M_REF/K) D_m |
|---|---|---|---|---|
| 0.1426 | 0.0617 [0.0453, 0.0869] | 0.417 [0.283, 0.639] → 0.456 [0.309, 0.701] | 0.0606 [0.0405, 0.0808] → 0.0455 [0.0343, 0.0568] | 0.0954 → 0.0895 |
| 0.1826 | 0.1003 [0.0663, 0.1473] | 0.585 [0.363, 0.920] → 0.659 [0.409, 1.038] | 0.0432 [0.0233, 0.0631] → 0.0330 [0.0223, 0.0437] | 0.1340 → 0.1292 |
| 0.2213 | 0.0823 [0.0628, 0.1053] | 0.481 [0.348, 0.653] → 0.564 [0.407, 0.768] | 0.0434 [0.0240, 0.0628] → 0.0377 [0.0278, 0.0475] | 0.1101 → 0.1106 |
| 0.271 | 0.0996 [0.0812, 0.1181] | 0.507 [0.400, 0.621] → 0.623 [0.491, 0.765] | 0.0243 [0.0056, 0.0429] → 0.0271 [0.0186, 0.0357] | 0.1160 → 0.1222 |
| 0.3859 | 0.0810 [0.0712, 0.0912] | 0.294 [0.254, 0.338] → 0.414 [0.357, 0.476] | -0.0350 [-0.0534, -0.0165] → 0.0003 [-0.0077, 0.0084] | 0.0673 → 0.0812 |

The last two columns also carry the change of `M_REF` (0.229 → 0.196).

Small-strain slope (free fit of the first 4 points, the zero-strain reading included):

| | old | new |
|---|---|---|
| K_network | 0.1712 [0.1436, 0.1988] | 0.1474 [0.1308, 0.1640] |
| K_plates | 0.175 | 0.151 |

## Isotropic single run (random_10b_cube10_iso_1, level 0.10)

| quantity | old → new |
|---|---|
| volume strain (J = 0.9377) | 0.0623 → 0.0664 |
| K_network | 0.1196 [0.1030, 0.1362] → 0.1122 [0.0965, 0.1278] |
| K_plates | 0.1280 [0.1222, 0.1339] → 0.1201 [0.1143, 0.1258] |
| δ | 0.0000 → 0.0000 |
| κ = D_m/K_network | 0.570 [0.331, 0.960] → 0.607 [0.353, 1.025] |

## Combined figures (manuscript_figures.ipynb)

| quantity | old | new |
|---|---|---|
| (4/3) G/M, G from shear, M = `M_REF` | 0.27 ± 0.06 | 0.31 ± 0.07 |
| 1 − K/M, K = isotropic small-strain slope | 0.25 ± 0.14 | 0.25 ± 0.09 |
| closure M − K − 4G/3 | −0.0030 ± 0.0382 | −0.0126 ± 0.0229 (still consistent with 0) |
| fig. 3 strain labels at level 0.10: BB, R_g at the end of the hold | 0.100, 0.0863 | 0.112, 0.0944 |
| fig. 3: BB, R_g at the end of the unload | −0.174, −0.0557 | −0.148, −0.0527 |
| fig. 3: free gel before the plates seat (R_g) | −0.052 | −0.049 |

The fixed text of figures 1, 3, 4, 6 and 7 in the notebook was updated to these values and to the new axis names.

## Not changed

| quantity | value | why |
|---|---|---|
| G from shear (random_10b_wide_shear_1) | 0.0458 [0.0365, 0.0551] | J = 1 in simple shear; `lib/shear.py` untouched |
| D_c from re-swelling, D_c from permeation, D_m | as before (0.123, 0.133, table above) | the fits do not use the strain measure |
| M from permeation, ΔP L_ss/(2 abs(u_F)) | 0.2318 [0.2230, 0.2405] | formed from the face displacement and the steady thickness, not from a strain of this switch |
| κ from permeation (Darcy, velocity-controlled, frozen, D_c/M with the permeation M) | 0.637, 0.602, 0.374, 0.572 | no compression strain enters |
| permeation check against the compression record | deformation 0.859 × the prediction | the record is converted to 1 − J for the integral over the reference coordinate |
| reference preload, plateau stresses, pressures | as before | stresses are frame-free |

## Numbers quoted in the methods notes

The notes file was not edited. These are the places where it quotes a number that this rerun changes.

| where | quoted | new |
|---|---|---|
| 6.1g, δ in the uniaxial sweep at J = 0.85 | 0.010 (3 % of the piston pressure) | 0.008 (still 3 %: δ and the modulus scale together) |
| section 8, M from compression at J = 0.90 and 0.85 | 0.206 and 0.212 | 0.190 and 0.186 |
| section 8, M from permeation | 0.232 | 0.232 (unchanged), so the gap to compression widens from 9 to 13 % above → 22 to 25 % above |
| section 8, last item (strain convention in the code) | open | done by this rerun |

The comparison in the second and third rows is no longer like for like: the permeation M divides the face displacement by the steady (current) thickness and was already close to the Eulerian measure, while the old compression M was Lagrangian. The frame-free form of that comparison is the permeation notebook's deformation check (0.859, unchanged).

Unchanged quoted numbers: the preload 0.0096, D_c 0.123 (0.114 to 0.145) and 0.133, D_c 0.096 from the φ_s drop, every entry of the statistics tables of section 6 (they are pressures, thicknesses, fluxes and the shear strain, not compression strains), and the level names J = 0.90 … 0.60 and J = 0.857 … 0.614, which are the applied targets.

## Not rerun or partly rerun

- `chain_length_comparison.ipynb` ran, but only the N = 5 compression run is in `flow_data_local/`; N = 10, 15, 20 and 30 print "no compression level loaded". Nothing was downloaded.
- `calibration_analysis.ipynb`, `data_file_generator.ipynb` and `slab_two_pistons_periodic.ipynb` do not import the changed code.
- Record files of runs that were not rerun (the lattice and rot45 gels) have no `STRAIN_FRAME` key and are read as Lagrangian; an Eulerian Config refuses them until their notebook is rerun.

## Zero-strain limit (added 2026-12-22)

The through-origin small-strain slopes above depend on the frame because the secants rise with strain. The sweep notebooks now also extrapolate the secants of the first three levels to zero strain (`zero_strain_fit`, described in `docs/analysis.md`). The interval is the noise of the fit, widened to contain the same fit in the Lagrangian frame and with four levels.

| quantity | through-origin slope, Lagrangian | through-origin slope, Eulerian | zero-strain limit | same fit, Lagrangian frame | same fit, 4 levels |
|---|---|---|---|---|---|
| M_network | 0.2293 | 0.1959 | 0.173 [0.142, 0.205] | 0.165 | 0.174 |
| M_piston | 0.2362 | 0.2017 | 0.188 [0.155, 0.220] | 0.181 | 0.184 |
| K_network | 0.1712 | 0.1474 | 0.133 [0.085, 0.181] | 0.126 | 0.125 |
| K_plates | 0.175 | 0.151 | 0.137 [0.101, 0.172] | 0.130 | 0.127 |

The lowest level is at 8 % (uniaxial) and 10 % (isotropic) strain, so the limit is an extrapolation; its interval is two to three times wider than that of the through-origin slope. The values in this table are from the Eulerian frame; the Hencky section below has the current ones.

## Hencky strain (2026-12-22)

The default `STRAIN_FRAME` is now `'hencky'`: −ln λ_z = ln(L₀/L) for uniaxial compression and −ln J = ln(V₀/V) for isotropic compression. Its local slope is the modulus at the compressed state with no factor of J, and its secant is the average of that modulus over the path in ln J (`docs/analysis.md`). Eulerian = the values of the rerun above. Hencky = the same notebooks rerun in place on 2026-12-22 (sync off, no download).

Checks: at every level of the four compression runs the stress increments, D_c and D_m are identical to the Eulerian run, the strain equals −ln J with J from the Eulerian strain, and each secant (M_network, M_piston, G_xx, G_yy, K of the uniaxial hold, K_network, K_plates, δ) equals the Eulerian one times the strain ratio; worst relative miss 3 × 10⁻¹⁵ over 90 values. `lib_headless_test.py` passes on fixtures built in each of the three frames.

### Uniaxial sweep (random_10b_wide_comp_sweep_1)

| level | J | strain 1/J − 1 → −ln J | M_network | M_piston | G_xx | K (uniaxial hold) |
|---|---|---|---|---|---|---|
| 0.10 | 0.9233 | 0.0830 → 0.0798 | 0.1899 [0.1677, 0.2121] → 0.1977 [0.1746, 0.2207] | 0.2008 [0.1864, 0.2152] → 0.2091 [0.1942, 0.2239] | 0.0443 → 0.0461 | 0.1298 → 0.1351 |
| 0.15 | 0.8777 | 0.1393 → 0.1304 | 0.1857 [0.1640, 0.1990] → 0.1984 [0.1753, 0.2124] | 0.1916 [0.1747, 0.2002] → 0.2047 [0.1868, 0.2136] | 0.0424 → 0.0453 | 0.1291 → 0.1379 |
| 0.20 | 0.8290 | 0.2063 → 0.1875 | 0.2015 [0.1934, 0.2096] → 0.2216 [0.2128, 0.2304] | 0.2064 [0.2017, 0.2112] → 0.2271 [0.2219, 0.2322] | 0.0416 → 0.0457 | 0.1467 → 0.1613 |
| 0.30 | 0.7311 | 0.3679 → 0.3132 | 0.2212 [0.2093, 0.2322] → 0.2597 [0.2459, 0.2725] | 0.2243 [0.2178, 0.2299] → 0.2634 [0.2561, 0.2697] | 0.0375 → 0.0440 | 0.1710 → 0.2009 |
| 0.40 | 0.6303 | 0.5866 → 0.4616 | 0.2767 [0.2674, 0.2856] → 0.3517 [0.3399, 0.3629] | 0.2802 [0.2763, 0.2838] → 0.3561 [0.3514, 0.3604] | 0.0351 → 0.0446 | 0.2299 → 0.2922 |

G from the lateral stress of the compression hold is constant across the sweep in the Hencky frame (0.044 to 0.046) and equals G from simple shear, 0.0458 [0.0365, 0.0551]. In the Eulerian frame it fell with strain and in the Lagrangian frame it rose.

### Isotropic sweep (random_10b_cube10_iso_sweep_2)

| level | J | volume strain 1/J − 1 → −ln J | K_network | K_plates |
|---|---|---|---|---|
| 0.1426 | 0.9131 | 0.0952 → 0.0909 | 0.1353 [0.1241, 0.1465] → 0.1416 [0.1300, 0.1533] | 0.1408 [0.1345, 0.1471] → 0.1474 [0.1410, 0.1538] |
| 0.1826 | 0.8872 | 0.1271 → 0.1197 | 0.1521 [0.1419, 0.1622] → 0.1615 [0.1508, 0.1723] | 0.1541 [0.1480, 0.1603] → 0.1637 [0.1573, 0.1701] |
| 0.2213 | 0.8519 | 0.1738 → 0.1603 | 0.1458 [0.1372, 0.1543] → 0.1581 [0.1490, 0.1672] | 0.1500 [0.1451, 0.1548] → 0.1627 [0.1576, 0.1677] |
| 0.271 | 0.8129 | 0.2302 → 0.2072 | 0.1598 [0.1544, 0.1653] → 0.1776 [0.1716, 0.1835] | 0.1646 [0.1618, 0.1674] → 0.1829 [0.1800, 0.1857] |
| 0.3859 | 0.7097 | 0.4091 → 0.3430 | 0.1956 [0.1914, 0.1994] → 0.2333 [0.2284, 0.2378] | 0.2049 [0.2026, 0.2068] → 0.2444 [0.2420, 0.2464] |

### Single runs (level 0.10)

| quantity | Eulerian → Hencky |
|---|---|
| uniaxial strain | 0.0838 → 0.0805 |
| M_network | 0.1816 [0.1633, 0.1999] → 0.1891 [0.1700, 0.2081] |
| M_piston | 0.1906 [0.1793, 0.2019] → 0.1985 [0.1867, 0.2102] |
| G_xx, G_yy | 0.0431, 0.0438 → 0.0449, 0.0456 |
| isotropic volume strain | 0.0664 → 0.0643 |
| K_network | 0.1122 [0.0965, 0.1278] → 0.1159 [0.0997, 0.1320] |
| K_plates | 0.1201 [0.1143, 0.1258] → 0.1240 [0.1182, 0.1298] |

### Zero-strain moduli and small-strain slopes

| quantity | through-origin slope: Lagrangian, Eulerian, Hencky | zero-strain value, Hencky | same fit: Eulerian, Lagrangian, 4 levels |
|---|---|---|---|
| M_network | 0.229, 0.196, 0.212 | 0.170 [0.135, 0.205] | 0.173, 0.165, 0.166 |
| M_piston | 0.236, 0.202, 0.219 | 0.186 [0.149, 0.222] | 0.188, 0.181, 0.176 |
| K_network | 0.171, 0.147, 0.159 | 0.130 [0.077, 0.183] | 0.133, 0.126, 0.121 |
| K_plates | 0.175, 0.151, 0.163 | 0.134 [0.096, 0.173] | 0.137, 0.130, 0.123 |

The zero-strain value is the quoted small-strain modulus. Pane (b) of the sweep modulus figures draws it at zero strain with the per-level secants, the fitted secant (dotted) and the local slope of the fit (dashed).

### What uses which M

- `M_REF` in `isotropic_compression_sweep.ipynb` and `manuscript_figures.ipynb` is now M₀ = 0.170 [0.135, 0.205]. The isotropic sweep's printed per-level G = ¾(M_REF − K) and D_c = (M_REF/K) D_m combine this zero-strain M with a finite-strain K, so they are not meaningful beyond the lowest level (G comes out between 0.02 and −0.05). The drawn closure uses the uniaxial record at equal volume strain and is not affected.
- The guides of manuscript figure 1 still use the through-origin slopes of the two sweeps (`ms.moduli`): (4/3)G/M = 0.29 ± 0.06, 1 − K/M = 0.25 ± 0.12, closure M − K − 4G/3 = −0.008 ± 0.030. With the zero-strain values they would be 0.36, 0.24 and −0.02.
- `perm_plan` takes ΔP = 0.24 M with M the record's zero-strain `M_zero_net` (0.170, so ΔP = 0.041) and falls back to the through-origin slope `M_small_net` when a record has no zero-strain value. With the slope it was 0.047 in the Eulerian frame (0.196) and would be 0.051 in the Hencky frame (0.212).
- The permeation check against the compression record is unchanged: deformation 0.859 × the prediction.

### Methods notes

`citation_notes_methods.html` was edited on 2026-12-22: Hencky column in the 6.1f table, new subsection 6.1h (strain used, zero-strain moduli, strain dependence), δ in 6.1g 0.010 → 0.009, section 8 (compression M at J = 0.90 and 0.85 now 0.198 and 0.198; the strain-convention item closed; a new item for sweeps with small-strain levels). Copies from before each edit are next to it (`..._before_hencky_2026-12-22.html`, `..._before_hencky_default_2026-12-22.html`).
