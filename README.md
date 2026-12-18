# When Does a Rate Hike Backfire? Behavioral Expectation Operators, Interest-Rate Pegs and the Sign of the Inflation Response

Tohid Atashbar. Version v1.1, 14 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.24980640 (all versions). Version 1.1: https://doi.org/10.5281/zenodo.25216250 . Version 1.0: https://doi.org/10.5281/zenodo.24980641 .

## What this is

A paper (`paper/neo_fisherian_behavioral.pdf`, with its LaTeX source), the programs behind its computer-assisted
proof and its numbers (`code/`) and their saved outputs (`outputs/`).

## The question

In the textbook New Keynesian model with a pegged nominal interest rate the equilibrium is indeterminate under
rational expectations, and whether a credible rise in the peg raises or lowers inflation on impact depends on
which equilibrium is selected. Suppose instead that households and firms forecast every series with one linear
behavioral operator, in the series-agnostic class of Adams (2026), and that this operator makes the
peg equilibrium unique and bounded. The sign of the inflation response is then a property of the operator.
Which operators give which sign, and for which paths of the interest rate?

## What is in the paper

`phi_s < 1 < phi_u` are the two rational-expectations roots of the model, `rho` is the persistence of an
autoregressive (AR(1)) rise in the peg, with `rho = 1` the permanent rise, and "on impact" means at the date
of the announcement. The neo-Fisherian sign is a rise of inflation on impact; the conventional sign is a fall.
The results of Sections 3 to 7 hold for general parameters of the model. The single-crossing theorem of
Sections 8 and 9 is proved at one calibration (`beta = 0.99`, `sigma = 1`, `kappa = 0.1`), which is also used
for every number.

- Determinacy for time-invariant operators (Section 4). For convolution (Toeplitz) operators that preserve
  constants, the peg is determinate if and only if two winding numbers are zero; this is a known criterion
  (Theorem 2). A parity argument shows that determinacy forces the forecast's gain at the Nyquist frequency to
  lie strictly between `phi_s` and `phi_u` (Theorem 3, Corollary 4). Every family of such operators that
  converges to rational expectations in operator norm is indeterminate for small friction (Theorem 5).
  Determinate families that converge strongly on `l^p`, `1 < p < infinity`, exist, and one is constructed
  (Proposition 6).
- The sign for time-invariant operators (Section 5). Every determinate constant-preserving convolution
  operator gives a strictly positive response of inflation on impact to every AR(1) rise in the peg, the
  permanent rise included (Theorem 7). The sign does not extend to every nonincreasing path of the rate:
  Proposition 48 gives a determinate operator of this class and the path `(1, 1, 0, 0, ...)` with a negative
  response on impact. Under regularity conditions, limits as the friction vanishes are given by an explicit
  formula (Theorem 9); they depend on the family, and for `rho < phi_s` no determinate operator of the class gives the
  minimum-state-variable equilibrium (Corollary 8).
- The announcement date decides (Sections 6 and 7). Outside the convolution class the sign can go either
  way. For causal operators the response on impact is given exactly by the single weight that the forecast
  made at the announcement date puts on current outcomes (Theorem 13). For operators with nonnegative weights
  the conventional sign holds for every nonnegative path of the rate if and only if higher-order attention at
  the announcement fades faster than `phi_s^k` (Theorem 18). For convolution operators this becomes a
  threshold in the sum `M` of the weights: with nonnegative weights summing to `M < phi_u` and a determinate
  peg, the conventional sign holds at every horizon for every nonnegative path if and only if `M < phi_s`
  (Corollary 19), cognitive discounting included, and a determinate causal convolution operator raises
  inflation on impact if and only if `phi_s < M < phi_u` (Proposition 14). For a persistent rise no coarser condition
  decides the sign: the response on impact, as a function of persistence, can approximate any continuous
  function up to a scale factor (Theorem 22), while a bound limits the number of sign changes away from the knife edge
  (Theorem 24).
- Sticky information over a hybrid forecast (Sections 8 and 9). The response on impact has a closed form,
  obtained through Heine's transformation of a basic hypergeometric series (Theorem 26). At the calibration
  it changes sign at most once in persistence, from contractionary to expansionary, for every admissible
  attention rate `theta` and forward weight `w` (Theorem 42). At the calibration a rise in the peg is then
  contractionary on impact at every persistence, the permanent rise included, if and only if one explicit
  series is positive (Corollary 43).
- How Theorem 42 is proved. The proof is computer-assisted. Lemmas proved by hand reduce the claim to
  inequalities; among them are an exact identity for the elasticity of the Fisherian resolvent
  (Proposition 34) and a closed form for the margin on every knife edge (Theorem 38). In the parameter window
  with `theta` between 0.03 and 0.61, a region given in closed form and proved by hand covers 61 percent of
  the area (Theorem 36), tables of 17,587 rectangles checked in interval arithmetic at 30 digits cover
  25 percent (Proposition 45), and a subdivision into 66,826 boxes checked in double precision with outward
  rounding covers the remaining 13.5 percent (Proposition 46). Attention rates of 0.03 and below rest on a
  computer evaluation (Theorem 41).
- Learning and numbers (Sections 10 and 11). Section 10 records how learnability and the sign line up under
  least-squares learning (Proposition 47). Section 11 is numerical. On a grid of 1,525 parameter points of the
  sticky-information model (`theta` from 0.2 to 0.95, `w` from 0.01 to 0.13), a rise in the peg lowers
  inflation on impact at every persistence at 1,079 points, raises it at every persistence at 332, and has a
  threshold in persistence at 114.

## What is known and is used as such

- The determinacy conditions for series-agnostic behavioral expectation operators are Adams's (2026). The
  paper uses his framework without his assumption that current values are known. Two rows of the
  paper's Table 1, the indeterminacy of the peg under sticky information and under diagnostic expectations,
  already follow from his analysis.
- The winding-number criterion for determinacy (Theorem 2) is known: Onatski (2006) for linear
  rational-expectations models, and Auclert, Majic, Rognlie and Straub (2026) for Toeplitz and quasi-Toeplitz
  sequence-space Jacobians. The paper applies it to behavioral operators under a peg.
- That enough cognitive discounting makes a peg determinate is in Gabaix (2020).
- The instability of a peg under backward-looking expectations is classical (Howitt 1992), and so is the
  learnability half of Proposition 47 (Evans and Honkapohja 2001).
- That attenuated higher-order beliefs restore the conventional effects of announced policy is the mechanism
  of García-Schmidt and Woodford (2019), Farhi and Werning (2019) and Angeletos and Lian (2018). What the paper
  adds are exact conditions over classes of operators.
- We did not find an earlier statement of the following results: the parity and Nyquist conditions; the
  theorem that no family converging in norm is determinate; the sign and limit results in the convolution
  class; the announcement-date results; the universality theorem; and the closed form and the single-crossing
  theorem for sticky information over a hybrid forecast.

## Limits

- The single-crossing theorem and the statements that depend on it are proved for one calibration. For other
  parameter values single crossing is proved only in special cases (see the last section of the paper).
- The proof of the single-crossing theorem is computer-assisted. The corner tables and the box check are
  finite computations, which a reader checks by running the programs, not by reading.
- The box check in double precision assumes that the library's logarithm, exponential and power functions are
  accurate to one unit in the last place, and two steps of that program are not rounded outward in the strict
  sense; the proof of Proposition 46 says which.
- The evaluation for attention rates of 0.03 and below uses point values of the dilogarithm that are padded
  and assumed accurate to `10^-25`.
- The results are about the response of inflation on impact. The later path is treated only in special cases.
- The operators are linear, series-agnostic and act on outcomes. Learning rules are not of this form and
  enter only through the comparison of Section 10; dispersed information is not treated.
- Every number in Section 11, the random searches and the grid of 1,525 points included, is computed, not
  proved. So are the area shares of 61, 25 and 13.5 percent and the edge margins listed after Corollary 39.
- The paper contains no empirical work.

## Changes from version 1.0

Version 1.1 adds part (iii) of Corollary 19, with its proof, and a paragraph on the threshold in the sum of the
weights in Section 7; the second part of Proposition 14, with the extension of its proof, and one sentence in
the paragraph after it; one sentence in the Introduction; a sixth open problem in the Conclusion; and an
acknowledgement. The additions are proved by hand, for general parameters. In the proofs of Theorem 18 and Corollary 19
the operator `R(phi_s) R(phi_u)` is now written `Q`, so that `M` stands for the sum of the weights. Apart from
this, no other statement, proof, number,
table or program has changed, and the numbering of the statements is the same as in version 1.0.

## How to check

Python 3 with `numpy` and `mpmath` (version 1.3.0 was used); `scipy` is needed by `r14a.py`, `r15b.py`
(and through it `r15b_ends.py`), `r10c.py` and `r13h.py`. Run the programs from inside `code/`, or from `code/r9` and `code/r21` for the
programs in those folders. `outputs/README.md` lists the command and the output file behind each statement
and number. The corner tables are stored in `code/r9/ncover3_2_7.pkl` and `code/r9/ncover3_8_12.pkl`; these
are Python pickle files that hold NumPy objects, and `ncover3.py` makes them again in under a minute. To
rebuild the paper: `pdflatex neo_fisherian_behavioral.tex`, three times, in `paper/`; the reference list is
written out in the source, so no bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Claude Fable 5.2
(Anthropic) and Astra 6.2 (OpenAI), inside his own AI modeling tool, Economic Modeling Studio ("The Studio"),
https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance;
see the section of that name in the paper. The author is responsible for the content and for any errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

> This repository is part of my **experiments** with [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio), using different AI models ([summary of all repositories](https://github.com/tatashbar/tatashbar/blob/main/REPOSITORIES.md)). I choose each problem, suggest how to attack it, and guide the work step by step. I follow the main reasoning, and accept it, reject it, or suggest another way. I usually do not read every line of the texts or the code, except in specific cases. So if you ask me later about a specific line, I will most probably need to go back and read it to refresh my memory. Any errors are mine. The results are not yet peer reviewed.
