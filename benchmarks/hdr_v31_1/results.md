# HDR V31.1 blowdown, beam-only core barrel (Stage 7)

Pre-test style comparison; see model.py for the assumptions A7.1-A7.9. Measured values are read by eye from the scanned figures (measured.py).

## Barrel in-air frequencies

| Mode | This model [Hz] | Takeuchi table 2, beam model [Hz] |
|---|---|---|
| 1 | 13.21 | 13.36 |
| 2 | 64.18 | 63.69 |
| 3 | 138.42 | 137.4 |

## Key values (0-100 ms)

| Case | first drop at top 90 deg [ms] | min p top 90 deg, 0-20 ms [psia] | min dp at nozzle, 0-20 ms [psi] | max dp [psi] | max barrel displacement 120 deg [in] | max support shear [lbf] | max support moment [in-lbf] |
|---|---|---|---|---|---|---|---|
| HDR test (read from fig. 8-10) | ~3 | 1349 | -131 | 94 | 0.035 | | |
| MULTIFLEX pre-test (Takeuchi) | | 1291 | -290 | | 0.039 | | |
| 16 x 17 | 2.0 | 1140 | -651 | 131 | 0.0287 | 5.22e+05 | 2.53e+07 |
| 24 x 25 | 1.9 | 1157 | -579 | 167 | 0.0317 | 4.85e+05 | 2.64e+07 |
| 16 x 17, rigid barrel | 2.0 | 1064 | -652 | 153 | 0.0000 | 2.06e+06 | 3.41e+08 |
