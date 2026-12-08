# Saved outputs and the commands behind them

Each file in `outputs/` is one run. Its first line, which starts with `$`, is the command, with the folder it
was run from (`code/`, `code/r9` or `code/r21`); the lines below it are what the program printed. Most files
end with a line that gives the exit code and the wall time. `python3 -B` only stops Python from writing
`__pycache__`; `python` works as well. Python 3 with NumPy and mpmath 1.3.0 is needed; `r14a.py`, `r15b.py`
(and through it `r15b_ends.py`), `r10c.py` and `r13h.py` also need SciPy.

The column "Time" gives the wall time on one core of a 2026 desktop computer (Windows 11, Python 3.11, NumPy
2.4, mpmath 1.3, SciPy 1.17), with up to four programs running at once. The column "Stored table" says whether
the program reads a file made by another program.

Notation in the outputs: `phis` and `phiu` are the two rational-expectations roots (0.7329 and 1.3782 at the
calibration `beta = 0.99`, `sigma = 1`, `kappa = 0.1`), `c*` is the constant 0.1565, `WMAX = (1 - phis)/2` is
the largest forward weight, `theta` is the attention rate, `w` the forward weight, `rho` the persistence of
the rise in the peg, and `N*` the number of horizons whose weight on current outcomes is below `phis`.
Some programs and outputs keep working names of statements: `Theorem S` is Theorem 26, `Corollary S1`
Corollary 27, `Lemma F1` Lemma 30, `Lemma M` Lemma 32, `Lemma B` (also `B2`, `B3`, `B4`) Lemma 35,
`Theorem H` Theorem 36 in `r9/` and Theorem 13 in `thmH.py`, `Lemma L`, `Lemma X` and `Lemma E` the three
parts of Lemma 37, `Prop U` Proposition 40, `Theorem S6` Theorem 41, `Theorem S7` Theorem 42, and
`Theorem B` in `r7.py` Theorem 24.

The corner tables are stored in `code/r9/ncover3_2_7.pkl` and `code/r9/ncover3_8_12.pkl`. They are Python
pickle files that hold NumPy objects (loading them needs NumPy 2 or later; `tiling_check.py` and
`ncover3_iv2.py` read them without loading them). `ncover3.py` makes them again with bisection depth 15
(first two rows of the second table below); the tables made again have the same rows and tests, and margins
that differ by at most 3e-13. `ncover3_8_12.pkl` also holds a table for `N* = 12`, which the paper does not
use.

The three shell scripts `code/logs_r15/go.sh`, `code/logs_r19/go.sh` and `code/logs_r20/abl.sh` run the
strips of the box checks as they were first run (four or eight programs at once); they can be started from
any folder.

## Outputs behind proofs with a computer step

### Theorem 41 (attention rates of 0.03 and below)

| Statement or number in the paper | Command | Folder | Output file | Time | Stored table |
|---|---|---|---|---|---|
| Step 5 of the proof: 2,933 intervals of `w` on `[10^-12, WMAX]`; the margins `m_U(0.03) >= 14.22`, `m_E(0.03) >= 13.04` and `chi - J >= 1.07` | `python3 -B r15b.py` | `code` | `r15b.txt` | 26 s | no |
| The same bounds on the two end intervals `[0.99e-12, 1.01e-12]` and `[WMAX - 0.0002, WMAX + 1e-20]`: at least 14.21, 13.00 and 1.07 | `python r15b_ends.py` | `code` | `r15b_ends.txt` | 7 s | no |
| The range `w <= 10^-12`: the bounds `42.686 ln(1/w) - 45.24` and `41.686`, and the subtracted terms `6.5e-12` and `1.01e-10` (printed as `6.49e-12` and `1e-10`) | `python3 -B r16b.py` | `code` | `r16b.txt` | 1 s | no |
| The term below `1.2e-470` in the same step (printed as `1.11e-470`) | `python3 -B closed_forms.py` (last line) | `code` | `closed_forms.txt` | 23 s | no |
| A scan of the threshold in `theta` (not used in the proof) | `python3 -B r14a.py` | `code` | `r14a.txt` | 78 s | no |

### Proposition 45 and Table 2 (corner tables, `N*` from 2 to 11)

| Statement or number in the paper | Command | Folder | Output file | Time | Stored table |
|---|---|---|---|---|---|
| The tables for `N* = 2..7` and the row counts of Table 2 | `python3 -B ncover3.py 2 7 15` | `code/r9` | `ncover3_2_7.txt` | 3 s | no; writes `ncover3_2_7.pkl` |
| The tables for `N* = 8..11` and the row counts of Table 2 | `python3 -B ncover3.py 8 12 15` | `code/r9` | `ncover3_8_12.txt` | 38 s | no; writes `ncover3_8_12.pkl` |
| Every row checked again at 30 digits; the smallest margins of Table 2 | `python3 -B ncover3_mp.py ncover3_2_7.pkl`; `python3 -B ncover3_mp.py ncover3_8_12.pkl 8 9 10 11` | `code/r9` | `ncover3_mp_2_7.txt`, `ncover3_mp_8_11.txt` | 48 s, 10 min | yes, the two `.pkl` files |
| Every row checked in interval arithmetic, with exact end points and a top edge above the true `WMAX` (the check the proof uses) | `python3 -B ncover3_iv2.py ncover3_2_7.pkl`; `python3 -B ncover3_iv2.py ncover3_8_12.pkl 8 9 10 11` | `code/r9` | `ncover3_iv2_2_7.txt`, `ncover3_iv2_8_11.txt` | 27 s, 6 min | yes, the two `.pkl` files |
| The earlier form of the interval check (end points copied at 15 digits, top edge just below the true `WMAX`; not used in the proof) | `python3 -B ncover3_iv.py ncover3_2_7.pkl`; `python3 -B ncover3_iv.py ncover3_8_12.pkl 8 9 10 11` | `code/r9` | `ncover3_iv_2_7.txt`, `ncover3_iv_8_11.txt` (the same lines as the logs of the first run) | 25 s, 6 min (four processes) | yes, the two `.pkl` files |
| The rows of each `N*` are the leaves of one bisection of the starting rectangle and cover it (exact rational arithmetic; at most 15 bisections) | `python tiling_check.py ncover3_2_7.pkl ncover3_8_12.pkl` | `code/r9` | `r9_tiling_check.txt` | 5 s | yes, the two `.pkl` files |

### Proposition 46 and Table 3 (box check, `N* >= 12`)

| Statement or number in the paper | Command | Folder | Output file | Time | Stored table |
|---|---|---|---|---|---|
| The 8 strips of Table 3: 6,850 starting boxes, 66,826 boxes in all, deepest split 12 | `NOM=1 NOT2=1 NOG=1 LEFTDIR=r20 python3 -B r17a.py 0.03 0.0775 24 50 16` and the 7 other strips listed in `code/logs_r20/abl.sh` (or `bash logs_r20/abl.sh`) | `code` | `abl_0.03.txt`, `abl_0.0775.txt`, `abl_0.125.txt`, `abl_0.2125.txt`, `abl_0.3.txt`, `abl_0.375.txt`, `abl_0.45.txt`, `abl_0.525.txt` | 4 to 48 s per strip | no |
| The further check on `rho`-boxes for `theta` in `[0.125, 0.6]` (described after Table 3; not used in the proof) | `python3 -B r15c.py 0.125 0.2125 18 50 9`, and the strips `0.2125 0.3 18`, `0.3 0.375 13`, `0.375 0.45 13`, `0.45 0.525 13`, `0.525 0.6 13` with the same last two arguments (or `bash logs_r15/go.sh`, which also runs `r15a.py` below) | `code` | `r15c_c1.txt`, `r15c_c2.txt`, `r15c_c3.txt`, `r15c_c4.txt`, `r15c_c5.txt`, `r15c_c6.txt` | 29 min for the first strip, 1.5 to 3 min for the others | no |

### Hand-proved statements with a numerical confirmation

| Statement or number in the paper | Command | Folder | Output file | Time | Stored table |
|---|---|---|---|---|---|
| Proposition 48: the impact `-0.0210` at `(k, c) = (2, 0.99)`, `-0.2566` at `(3, 0.9)`, `-0.0098` at `(4, 0.5)`; `+0.0334` and `-0.0004` for `k = 2`; the limits as `c -> 1` | `python allpass_power.py` | `code` | `allpass_power.txt` | 55 s | no |
| Theorem 38 against direct summation: largest difference `1.2e-30` (Section 11) | `python3 -B edgeclosed.py` | `code/r21` | `r21_edgeclosed.txt` | 9 s | no |
| The 11 edge margins listed after Corollary 39; `M_edge` decreasing in `w`, from between 0.995 and 0.999 at the smallest `w` of the grid (Section 11) | `python3 -B edgemono.py` | `code/r21` | `r21_edgemono.txt` | 7.5 min | no |
| `J(WMAX) = 0.674` (Section 11) | `python3 -B edgeratio.py` | `code/r21` | `r21_edgeratio.txt` | 11 s | no |
| `theta ln M_edge = -0.47, -0.52, -0.57, -0.59` at `N = 12, 24, 48, 64` (Section 11) | `python3 -B edgesmall.py` | `code/r21` | `r21_edgesmall.txt` | 12 s | no |
| The area shares 61.2, 25.3 and 13.5 percent; Table 5 and `theta_H(WMAX) = 0.5801`; the largest `theta` with `N* >= 12` (0.1443) and with `N* >= 2` (0.6074) | `python areas.py` | `code` | `areas.txt` | 4 s | no |
| `phis`, `phiu`, `c*`; Lemma 30 (0.055 < 0.645); the Nyquist-limit column of Table 4; `(1 + phiu)/(phiu - phis) = 3.686`; the predicted pair impacts 0.332, 0.385, 0.492; the limit `-0.074`; `N* <= 62` at `theta >= 0.03`; a second computation of the area shares and of Table 5 on a grid | `python3 -B closed_forms.py` | `code` | `closed_forms.txt` | 23 s | no |

## Outputs behind the numbers of Section 11

| Statement or number in the paper | Command | Folder | Output file | Time | Stored table |
|---|---|---|---|---|---|
| Table 4, MSV column and finite sections | `python3 -B nyq2.py` | `code` | `nyq2.txt` | 72 s | no |
| The basic Nyquist family (read by `nyq2.py` and `checks2.py`) | `python3 -B nyq.py` | `code` | `nyq.txt` | 3 s | no |
| All-pass family, one-period hike at date 1: `-0.076` against the limit `-0.074` | `python3 -B checks2.py` | `code` | `checks2.txt` | 3.7 min | no |
| The three Nyquist families with `D` between 3.68 and 3.72 at `lambda = 0.01` | `python3 -B famG.py`; `python3 -B famH.py` | `code` | `famG.txt`, `famH.txt` | 2.2 min, 7.5 min | no |
| Pair family: predicted 0.332, 0.385, 0.492; finite sections 0.335, 0.389, 0.496; single Nyquist 0.266, 0.299, 0.410 | `python3 -B pair2.py` | `code` | `pair2.txt` | 5 min | no |
| The random search over nonincreasing paths after Proposition 48: 8,000 paths, 40 symbols, smallest `pi_0/i_0 = 0.09` | `python3 -B mono.py` | `code` | `mono.txt` | 26 s | no |
| Theorem 7 against finite sections, four decimals, 12 symbols | `python3 -B randcheck.py` | `code` | `randcheck.txt` | 29 s | no |
| Theorem 13 (2,000 operators, `4e-12`) and Theorem 16 (400 operators, `4e-13`) | `python3 -B thmH.py` | `code` | `thmH.txt` | 3 min | no |
| Theorem 18: 2,999 matrices agree | `python3 -B thmP.py` | `code` | `thmP.txt` | 85 s | no |
| Persistence counts: 19,887 operators; 16,551 / 3,278 / 58 | `python3 -B first_order.py` | `code` | `first_order.txt` | 2.5 min | no |
| The computed two-crossing example: `[0, 0.567)`, `(0.568, 0.90)`, near 1 | `python3 -B r5.py` | `code` | `r5.txt` | 4 min | no |
| Theorem 22: sign changes at 0.209, 0.482, 0.808 | `python3 -B univ.py` | `code` | `univ.txt` | 2.5 min | no |
| Theorem 26 against the recursion (`8e-7`); Theorem 24: 6,000 draws per cell, at most one crossing, the bound from 7.6 to 84 | `python3 -B r7.py` | `code` | `r7.txt` | 31 min | no |
| The grid of 1,525 points: 1,079 / 332 / 114; 69 and 84 adjacent pairs | `python3 -B r10c.py` | `code` | `r10c.txt` | 12 s | no |

## Other outputs

None of these gives a number that the paper quotes. None needs a stored table.

| Output file | Command | Folder | Time | What it gives |
|---|---|---|---|---|
| `r19_c_0.03.txt`, `r19_c_0.0775.txt`, `r19_c_0.125.txt`, `r19_c_0.2125.txt`, `r19_c_0.3.txt`, `r19_c_0.375.txt`, `r19_c_0.45.txt`, `r19_c_0.525.txt` | `NOM=1 LEFTDIR=r19 python3 -B r17a.py 0.03 0.0775 24 50 14` and the 7 other strips of `code/logs_r19/go.sh` | `code` | 3 to 51 s per strip | The box check with two further tests switched on. |
| `r15_a1.txt`, `r15_a2.txt` | `python3 -B r15a.py 0.03 0.0775 24 50 12`; `python3 -B r15a.py 0.0775 0.125 24 50 12` | `code` | 12 s, 18 s | An earlier form of the box check on `theta` in `[0.03, 0.125]`. |
| `r16a_0.03.txt`, `r16a_0.0775.txt`, `r16a_0.125.txt`, `r16a_0.2125.txt`, `r16a_0.3.txt`, `r16a_0.375.txt`, `r16a_0.45.txt`, `r16a_0.525.txt` | `python3 -B r16a.py 0.03 0.0775 24 50 5` and the 7 other strips with the same last two arguments | `code` | 5 s to 2 min per strip | The test of Lemma 35 alone, on the 8 strips. |
| `adams_class.txt` | `python3 -B adams_class.py` | `code` | 18 s | Examples for Section 6. |
| `r5b.txt` | `python3 -B r5b.py` | `code` | 20 min | A scan behind Theorems 21, 22 and 26. |
| `pair.txt` | `python3 -B pair.py` | `code` | 3 s | The first version of the pair family (library of `pair2.py`). |
| `nf.txt` | `python3 -B nf.py` | `code` | 1 s | The library; it prints nothing. |
| `r8.txt`, `r8d.txt`, `r8j.txt`, `r8k.txt`, `r9b.txt`, `r9c.txt`, `r12a.txt`, `r13d.txt`, `r13e.txt`, `r13f.txt`, `r13g.txt`, `r13h.txt`, `r13i.txt` | the program of the same name, for example `python3 -B r8.py` | `code` | from 2 s to 21 min (`r9b.py`, `r9c.py`) | Scans of the factorization, the localization and small `theta` (Section 8); `r12a.py` samples where a threshold is possible next to the knife edges. |
| `r21_cellmargin.txt`, `r21_layer.txt` | `python3 -B cellmargin.py`; `python3 -B layer.py` | `code/r21` | 6 min each | Scans of the margin inside the cells. |
| `r9_lemB.txt`, `r9_scan3.txt` | `python3 -B lemB.py`; `python3 -B scan3.py` | `code/r9` | 37 s, 44 s | Sampling checks of Lemma 35 and of the margin over `rho`. |

`r10b.py`, `r11a.py` and `r11b.py` (scans of Section 8; `r10b.py` is also a library of `r11a.py`) have no
saved output: they print only at the end, and the runs were stopped after 31, 7 and 7 minutes.
