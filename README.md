# Paper 14 — constant in Chen's theorem for twin primes; p + 2 = P_2 in short intervals

Status 2027-01-01: preprint (text of 2026-12-30), 24 pages, not refereed; see "Change of 2027-01-01" at the end.
Status 2026-12-30: draft, 25 pages, not refereed; fourth revision, after the internal review of commit 36d66c0
(review verdict: the local bound A_- <= 1 used in the proof of (3.7) is false on the boxes that are actually
used; the arithmetical margin of 1.133 is only 0.000072). The proof of (3.7) is corrected; the functional, the
theorems and the constant 1.133 did not change. The enclosure of Proposition 5.1 is now computed a second time
in exact integer arithmetic (lower end 1.134810, margin 0.00181 over 1.133); see "Revision of 2026-12-30".
One floating-point statement was wrong and is corrected: Numerical statement 1.7(d) (short-interval scan).
Later on the same day the draft was brought in line with Paper 13 at its commit 73900bb; see "Synchronisation
with Paper 13". No number of a theorem, lemma or equation changed in either step.

Repository: https://github.com/Ruqing1963/twin-chen-constant-band-weights

Zenodo: DOI [10.5281/zenodo.25870451](https://doi.org/10.5281/zenodo.25870451) (reserved on 2027-01-01; the link
resolves once the record is published). The DOI is printed in the author's footnote on the first page of the paper.

## Files
- `paper14_twin_chen.tex/.pdf` — the paper, 24 pp. (until commit 1cd4d43 the two files were named
  `paper14_twin_chen_draft.tex/.pdf`).
- `twin_chen_lp.py` — linear programme, single thread, about 80 s. Writes `twin_chen_lp.json/.log`.
- `verify_twin_enclosure.py` — floating-point enclosure with a-priori rounding bounds, single thread, about
  10 s (arguments: mesh multipliers, default `8 8`). Writes `verify_twin_enclosure.json/.log`; with other
  arguments the files get a suffix (`verify_twin_enclosure_12_12.json/.log`). Printed lower ends are rounded
  down and upper ends up. It also holds the exact data of the weights `W_tw` and `W*` (read by the other two
  scripts). Unchanged in this revision (SHA256 0b3584c3...6eda913); rerun, outputs identical in all digits.
- `verify_twin_enclosure_exact.py` — NEW: the same three functionals in exact integer arithmetic (integers
  and fractions only, every step rounded in the safe direction; standard library only; no code shared with
  the other scripts, the weight data are read from the text of `verify_twin_enclosure.py`). Single thread,
  about 12 minutes; `--quick` about 30 s. Arguments: eight integers = cells per band unit for the single
  marks, the pair marks, the pattern masses of rank 3 and of rank >= 4, first for W_tw and then for W*
  (default `200 96 96 12 1000 384 192 24`). Writes `verify_twin_enclosure_exact.json/.log`, with arguments
  `verify_twin_enclosure_exact_<arguments>.json/.log`.
- `make_paper14_figures.py` — `fig1_twin_constant_history.pdf`, `fig2_level_data.pdf`, `fig3_weights_and_scan.pdf`.

## Results in the draft
- Theorem 1.3: pi_{1,2}(x) >= 1.133 C_2 x/log^2 x. Enclosures of Lambda(W_tw):
  exact integer arithmetic [1.134810, 1.135146]; floating point with a-priori rounding bounds
  [1.133572, 1.136390] (finer run `12 12`: [1.133840, 1.136122]). The constant is left at 1.133, which both
  computations support.
  Input: linear sieve with well-factorable weights, BFI level 4/7, Fouvry–Grupp Theorem 2,
  level function theta(nu) of Wu 2004 Lemma 2.5 in the switching step, with nu the size of ANY sub-product
  of the prime factors (this sub-product rule is the source of the gain: with level 4/7 for every switched
  pattern the programme gives only 1.105).
- Theorem 1.4: (x, x + x^0.969] contains >> x^0.969/log^2 x primes p with p + 2 = P_2
  (Wu 1994: 0.973; Salerno–Vitolo: 0.9729). Same functional and weight as Paper 13, enclosure recomputed:
  exact [0.021807, 0.022172], floating point [0.019518, 0.024449]. Does not use Lemmas 2.7, 2.8 or
  well-factorable weights; can be refereed separately.
- Proposition 1.6 (conditional on Hypothesis L = Maynard–Lichtman levels for single marks): 1.142
  (exact [1.144031, 1.144367], floating point [1.142793, 1.145610]). This is another functional
  (Proposition 5.1(b')) and is not used for Theorem 1.3.

## Revision of 2026-12-26 (answers to the review; second pass the same day)
1. Old Lemma 2.6(ii) of cabbf44 was false (reviewer's counterexample: both sets {7,11,13}; now Remark 2.9).
   It is replaced as follows. Lemma 2.1 now states the linear sieve with the explicit form of Iwaniec's
   weights: each piece is (1/gamma) beta * 1_{J_1} * ... * 1_{J_r} (primes in prescribed intervals, a smooth
   part below D^eta, D_1...D_{m-1} D_m^2 < D). Source: Lichtman, arXiv:2109.02851, Section 5, (5.6)-(5.18)
   (read). Lemma 2.7 (greedy distribution of the prime sets over two factors, with the 1/gamma normalisation)
   proves that such a convolution is well-factorable; Lemma 2.8 applies it to the sieve weights with two more
   primes from disjoint intervals and removes the non-squarefree moduli. No assumption on the support of
   abstract well-factorable weights is left.
2. Proof of (3.7): one partition for both variables, sieve cell by cell with one level per cell; diagonal
   cells, cells near the upper sides and cells with Q < z^(2+4 eta) are discarded (non-negative sieve sums in
   a lower bound); the lost integral is O(eps_1 + eta_1).
3. Proof of (3.6): near t = 2/7 case (C.1) fails (Q_1 < Q_2) and (C.2) is used; (C.3) is quoted for
   xi = Lambda on all q_2 <= Q_2 (as in Wu 2004 Lemma 2.8 and Li-Liu Lemma 3.6) and the form for an interval
   is DERIVED by subtracting two such sums, then prime powers are removed and log p by partial summation;
   the primes in [x^{1/3 - 2 eps}, x^{1/3}) are bounded with the Bombieri-Vinogradov level 1/2.
4. Switching: pairs (m, b) with a common prime are counted separately, O(x/z); Lemma 2.6: large moduli with
   N/phi(k) and phi(k) >> sqrt k; Definition 1.1(b): theta(nu) >= 4/7 only for 1/14 <= nu <= 3/7.
5. Section 4 (short intervals) rewritten: theta < 1; realisable patterns sigma^- <= 1 < sigma^+ (boundary
   patterns sigma^- = 1; 28 of them for W*, checked exactly by the program); strict margin in the exponent of
   a; pair kernel extended by zero.
6. Enclosure program: sum-by-sum rounding factors G(n) = 1 + (n + 64) 2^-52 as in Paper 13 (Table 4 of the
   draft), cell measures from exact integers; all printed enclosures rounded outward; stability run `12 12`.
   The six-decimal enclosures did not change.
7. Bibliography: [LL] is J. Li, J. Liu, "Theorem (1+1.9) on the Goldbach conjecture", arXiv:2606.05224v2.

## Revision of 2026-12-28 (answer to the third review, of commit 7e5e7ef)
1. Counterexample of the reviewer (confirmed). In the old Lemma 2.1 the prime sets were D_j < p <= D_j^(1+tau)
   with D_j >= u = D^(eta^2), and the smooth part divided P(u) (primes < u). If u is itself an odd prime p, no
   weight sees a multiple of p. For the sequence of the integers p * prod_{l in T, r_l = 0} l (T = odd primes
   below w = D^(1/3) other than p, 0 <= r_l <= l - 2) all counted remainders vanish and S = 0, against
   f(3) > 0. The old form had been taken from a secondary source and not from Iwaniec.
2. Repair. Lemma 2.1 is now Iwaniec, Acta Arith. 37 (1980), Theorem 4 with R = 1 (the paper was obtained and
   read; `References/` is not tracked). Changes: (a) half-open intervals D_j <= p < D_j^(1+tau), D_j on the grid
   G_i = D^(eta^2 (1+tau)^i), G_0 = u; they partition [u, infinity), so every prime of [u, w) is in exactly one;
   (b) the remainder is sum_l gamma_l sum_{d | P(w)} Lambda_l(d) R_d with Lambda_l = (1/gamma_l) beta * 1_{J_1}
   * ... * 1_{J_r} and the INTEGER factor gamma_l (product of factorials of the multiplicities,
   1 <= gamma_l <= floor(eta^-2)!) kept in front: Iwaniec sums over all tuples of distinct primes (his set I of
   pairs chosen complete), so a squarefree modulus is counted gamma times; the old lemma had 1/gamma without
   the compensating factor; (c) D_1 < D^(1/2) added, L_eta = exp(9 eta^-3) (Iwaniec: fewer than exp(8 eta^-3)
   sequences, plus the term r = 0). Remark 2.2 gives the dictionary to Iwaniec's notation, the derivation of
   the convolution form, of condition (c) and of gamma <= Gamma_eta, and the counterexample for the other
   choice of end points.
3. Consequences. Lemmas 2.7, 2.8 are unchanged (Lambda_l is still bounded by 1 and well-factorable; the proof
   of 2.8(i) now names items (a), (b), (c)). In Section 3.2 the factors gamma_l <= Gamma_eta appear in the
   remainders (3.5)-(3.7) and in the switching step; they depend on eta only. Theorem 1.3 (1.133), Proposition
   1.6 (Hypothesis L) keep their statements; Theorem 1.4 (short intervals) does not use Lemma 2.1 in this form.
   The enclosure program does not contain the sieve grid; rerun `8 8`: [1.133572, 1.136390], [0.019518,
   0.024449], 1.142793, unchanged.
4. Closed items of the review left as they were: harmonic factor in (2.6), additive O(eta) for f, "at most
   c_S" in (3.13). Remark 2.9 and the date line no longer refer to earlier versions.
5. For Paper 20: its statement (Q1) follows from the new Lemma 2.1 and Lemma 2.8 word for word if every
   Lambda_l is listed gamma_l times, i.e. with L_eta replaced by floor(eta^-2)! exp(9 eta^-3).

## Revision of 2026-12-30 (answer to the fourth review, of commit 36d66c0)
1. Proof of (3.7), local bound — the reviewer's counterexample is confirmed. The proof bounded the integrand
   of P_ij by 2/(2 alpha0 alpha0^2) "since A_- <= 1". This is false on the boxes that are used:
   A_-(s) = log(s-1) on [2,4], and s = 4 at u = 9/100, v = 311/2100 inside the box of the pair (0,3); the
   supremum of s on the boxes is 34/7, with A_-(34/7) in [1.360049, 1.360052]. New argument: by the
   normalisation, 2 A_-(s)/(4/7 - u - v) = f(s)/(e^gamma alpha0) <= 1/(e^gamma alpha0), because 0 <= f <= 1.
   (So the printed constant was a valid bound; its reason was wrong.) Near s = 2 "continuity of A_-" gave
   o(1) only; now A_-(2+t) = log(1+t) <= t gives the first-order bound t_0/alpha0 with
   t_0 = 4 eta + (eps_1 + 2 eta_1)/alpha0. The cells with Q <= z^(2+4 eta) (was <) are discarded, so that
   s > 2 in every use of the lower-bound sieve. It is also said why one family Lambda_l serves a whole cell.
   (3.7) is a limit statement: the functional and all numbers are unchanged.
2. Lemma 2.1 now assumes D^(eta^2) > 2 (was D >= 2): the primes of the sets J_j are then odd and w > 2.
   (2.1) is stated for w > 2 (for w = 2 its two forms are 1 and 2). In Section 3, u >= x^(eta^2/10) > 2.
3. Remark 2.2, new part: the chain of the lower bound in Iwaniec 1980 — (11); (16) and Lemma 2; (18);
   Lemma 4 with (20)-(22); (24), (26), (28). (1) The coefficients are, up to sign, Rosser's weights of level
   D^eta or 0, chosen by the parity of r and by the conditions under the sums in (17), (18); they do not depend
   on the sifted sequence — this is what allows one family of functions for all A_p of an interval and all
   A_{p1 p2} of a cell. (2) Why the set I is arbitrary there (we take all pairs). (3) The term E: comparison
   with the main term of Rosser's sieve, classes (30)-(33). Also: the proof in Section 4 of that paper is
   written for D^(1/log(1/eta)) <= w < D^(1/2); the end point s = 2 is used once here (upper bound,
   Section 3.3), it lies in the range w <= D of the statement (10), and it can be avoided (any 2 < s <= 3
   gives (3.12)).
4. (3.12): log w = (1/2) log D_0 with D_0 = D^(1/(1+2 eta)); the factor 1 + 2 eta is written out and then
   put into O(eta). The stray word "Rep" is removed.
5. Proposition 5.1: the enclosure under Hypothesis L is the separate item (b') (the labels (c), (d) are
   unchanged), with the sentence that it is not used for Theorem 1.3. New paragraph "Margins".
6. Recomputation of 1.133.
   - `verify_twin_enclosure.py` (unchanged) rerun `8 8` and `12 12`: outputs identical in all digits. Lower
     end 1.1335725333741011, that is 5.7e-4 above 1.133; with eps = 5e-4 in Theorem 1.2 there remain 7.2e-5
     (the reviewer's figure).
   - `verify_twin_enclosure_exact.py` (new, exact integer arithmetic): Lambda(W_tw) in [1.134810, 1.135146],
     with Hypothesis L in [1.144031, 1.144367], Lambda_short(0.969; W*) in [0.021807, 0.022172]. The lower end
     is 1.81e-3 above 1.133. The gap to the floating-point lower end, 1.24e-3, comes from finer cells (pair
     marks 4.9e-4, switched term 6.6e-4), not from rounding.
   - Cross-check: with the mass cells of the floating-point program (`40 24 8 8 200 96 8 8`) the exact
     program gives [1.060335, 1.061942] and [3.535178, 3.537839] for the two switched terms, the same six
     decimals as the floating-point program. Patterns (8482 / 4336; 5347 and 28 boundary patterns), the range
     of theta_P and the admissibility of W* are recomputed in exact arithmetic and agree.
   - Theorem 1.3 is left at 1.133 (not raised to 1.134).
7. Numerical statement 1.7(d) was wrong and is corrected (floating-point scan, no theorem depends on it).
   Found when checking the reviewer's remark on the scan of Paper 13. The short-interval part of
   `twin_chen_lp.py` penalised (price 1e6) only those non-admissible patterns that its mass grid sees
   (mass > 1e-13). On its grid, 11, 12 and 13 primes of the first band [alpha0, alpha0 + 0.02) are realisable
   and not admissible; they were not constrained, and the old optimum has W = +10.7, +13.5, +16.5 there, so it
   is not an admissible weight. The script now enumerates these patterns in exact rational arithmetic and
   imposes W_P <= 0 as rows of the programme. Values at theta = 0.970, 0.969, 0.968, 0.965:
   old 0.062, 0.030, -0.002, -0.100; new, same bands (grid A) 0.001, -0.031, -0.063, -0.162; with one more
   band edge at c_sw + 1/2000 (grid B) 0.062, 0.025, -0.013, -0.142, and 0.006 at theta = 0.9685.
   Theorem 1.4 is not affected: W* has its own bands, its admissibility is checked exactly for all realisable
   patterns, and its functional is enclosed. Section 6: "0.969 is the limit of the method" is replaced by a
   statement about these two systems of bands; the ceiling 1.16 of the twin programme is now described as
   the value on one system of bands, not as a bound for all bands (abstract and Section 6).
   Parts A-C of the script (twin programme, explicit weight) are untouched: log and JSON identical.
8. Cross-references. Paper 12: "Lemma 3.5" was an old number, now Lemma 3.6 (Paper 12 at c761c72). The
   bibliography names the versions cited: Paper 12 c761c72, Paper 13 6dda5be. Paper 13 is under revision;
   the items quoted from it (Theorems 1.1, 1.2, Lemma 2.2, Sections 3.2, 3.3, 4, (3.17), Table 4, the
   enclosure [0.018911, 0.024410]) are those of 6dda5be and have to be compared again with its next version.
9. For Paper 20 (it cites Definition 1.1(c), Lemmas 2.1, 2.3-2.6, 2.8, Remarks 2.2, 2.9, (3.12), (3.13),
   Sections 3.1, 3.3, Hypothesis L): NO number of a theorem, lemma, remark or equation changed (all 61 labels
   compared). Changed statements: Lemma 2.1 — hypothesis D^(eta^2) > 2 in place of D >= 2 (true in every
   application); (2.1) — for w > 2; (3.12) — same final bound, the middle expression has the factor
   1 + 2 eta; Proposition 5.1 — new item (b'); Numerical statement 1.7(d) — new values; the constant 1.133
   of Theorem 1.3 is unchanged.

## Synchronisation with Paper 13 at 73900bb (2026-12-30, after the fourth revision of Paper 13)
Paper 13 was revised after its own review (19 pp.; new Lemma 2.3; its search for weights redone). Every citation
of Paper 13 in this draft was compared with its TeX at commit 73900bb.
1. Unchanged in Paper 13 and correct here: Theorem 1.1 (the two inequalities), Theorem 1.2 (0.969, constant
   0.006), Lemma 2.2 (Wu), Sections 3.2 and 3.3, (3.17), Table 4 (the weight W*; the data in
   `verify_twin_enclosure.py` agree with it entry by entry), Proposition 4.1(b) with [0.018911, 0.024410], the
   six boundary patterns sigma^+ = 1, the 5347 / 3235 patterns, and "realisable" as sigma^- < 1 <= sigma^+.
2. Changed in this draft.
   - Section 4.2, switching. Wu's theorem is applied to the indicator functions g_j of M ∩ [A_j, Delta A_j);
     they change with x, with j and with the pattern, so the estimate is needed with a constant that does not
     depend on the coefficients. The draft now cites the uniform form for coefficients bounded by 1, Paper 13,
     Lemma 2.3 (new there; derived from the quoted statement by the uniform boundedness principle), with
     t = theta and A = 6, and says how the << L^3 values of j are absorbed. Section 6 names the same lemma.
   - "Rounding: the treatment is that of Paper 13, Section 4" is now Section 4.2.
   - Bibliography: Paper 13 in the version of 30 December 2026, commit 73900bb (was 6dda5be).
3. Search values. This draft did not quote the search values of Paper 13 that are now withdrawn (its Table 3
   and Numerical statement 1.6 of 28 December); Numerical statement 1.7(d) has this paper's own two systems
   of bands. New: 1.7(d) and Section 6 now quote the redone search of Paper 13 for the same functional. On the
   system alpha0 = lambda/6.5, width 0.02, edge at c_sw + 1/2000 the scripts of the two papers agree to six
   decimals (0.061837, 0.024975, -0.013031 at theta = 0.970, 0.969, 0.968). With finer bands Paper 13 has
   -0.0130, -0.0077, -0.0065 at theta = 0.968 (widths 0.02, 0.0125, 0.01). Therefore the sentence of Section 6
   that the method "ends between 0.968 and 0.969" is withdrawn: the value rises with each refinement, its sign
   at 0.968 is not decided, and the draft now says that this exponent is left open.
4. Also recorded in Section 5: the floating-point value 0.02199 of Lambda_short(0.969; W*) reported in Paper 13
   lies in both enclosures of Proposition 5.1(d), in particular in the exact one [0.021807, 0.022172]. So
   Proposition 5.1(d) is an enclosure of the functional of Paper 13, Proposition 4.1(b) by a second program in
   exact integer arithmetic (Paper 13 itself has the floating-point enclosure only).
5. No number of a theorem, lemma, remark or equation changed (61 labels compared with the previous version). No
   program was changed or rerun in this step. The draft has 25 pages (24 before this step).

## Corrections to the brief
- 1.104 for twin primes is Wu 2004 (Acta Arith. 114), not Wu 2008 (Acta Arith. 131, Goldbach 0.899 only).
- The published record is 1.13 (Cai 2008, Chinese Ann. Math. Ser. B 29), after 1.123 (Cai, J. Number Theory 128).
  The draft is anchored on 1.13. Margin of Theorem 1.3 over it: 0.0036.
- Preprint: R. Li, arXiv:2405.05727v4, states 1.2759 (double sieve, Lichtman and Pascadi levels); only in the
  note to Table 1.
- Larger levels (Lichtman) change the constant by less than 0.01 in this framework; ceiling of the method 1.16.

## Open points
1. Iwaniec 1980 (Acta Arith. 37) has been read and Lemma 2.1 follows its Theorem 4. In that paper the main
   term is evaluated in detail for the upper bound only; the lower bound (28) is said to follow by the same
   arguments, and we have not written that argument out either. Its proof in Section 4 is written for
   D^(1/log(1/eta)) <= w < D^(1/2); see item 3 of the revision of 2026-12-30 for the end point s = 2.
   Fouvry-Grupp 1986 (Crelle 370): Lemma 6 was compared again for this revision (copy in `References/`). It
   has the level function of Lemma 2.5 for nu >= 3/14 and smaller values below (1/2 + nu/2 up to 1/10, so 0.55
   against 0.6 at nu = 1/10), uniformly for |a| <= log^A X, under the condition that beta vanishes at integers
   with a prime factor below exp(log^(1/4) X); this is what the draft says. Fouvry-Grupp 1989 (Duke), Fouvry
   1987 and Iwaniec-Pomykala 1993 have not been read; the mean value theorems
   are taken from Wu 2004 (Lemmas 2.5, 2.8; arXiv:0705.1652, read) and Li-Liu (Lemmas 3.4, 3.6), which agree.
2. Lemma 2.6 (Siegel-Walfisz condition for products of primes from bands), Lemmas 2.7, 2.8 and the proofs of
   (3.6), (3.7) are written here and unrefereed.
3. Hypothesis L: passage from Lichtman, Corollary 3.8 to the sieve remainder not re-derived.
4. Computations. The floating-point enclosure has a-priori rounding bounds per sum; it is not interval
   arithmetic. The second program is exact integer arithmetic, but it was written for this revision and has
   had no second reader. Neither program checks the sieve inequalities (Theorems 1.2 and 4.1) or the level
   data. Numerical statement 1.7 is floating point: its values are those of the programme on the stated
   systems of bands, not suprema over all bands, and "limits of the method" are not proved by them.
5. Bibliographic details of Table 1 are taken from the reference lists of the two preprints; the entries
   for Chen 1978, Halberstam 1975, Liu 1990 and Cai 2008 (Chinese Ann. Math.) should be checked against the journals.
6. Whether 0.972 / 0.971 / 0.97 (Cai-Lu, Wu, Cai) are stated in print for the twin form was not determined.
7. Paper 20 (twin branch) quotes Lemma 2.1 as its statement (Q1) and has to be brought in line (item 5 of the
   revision of 2026-12-28, item 9 of the revision of 2026-12-30: hypothesis D^(eta^2) > 2; its bibliography
   names commit 36d66c0 of this paper).
8. Paper 13: this draft cites its version 73900bb (see "Synchronisation with Paper 13"). Lemma 2.3 of Paper 13
   (Wu's theorem uniform in bounded coefficients, by the uniform boundedness principle) is used in Section 4.2
   and is unrefereed like the rest; Wu 1993 itself was consulted in neither paper, the statement is taken from
   R. Li (arXiv:2309.03218v7, Lemma 4.3) and Wu 2004 (Lemma 2.4).

## Change of 2027-01-01 (first page; file name, "draft" removed; references [6], [7])

As in Papers 12 and 13.
- The paper is renamed from `paper14_twin_chen_draft.tex/.pdf` to `paper14_twin_chen.tex/.pdf`.
- First page. There is no date line any more (it read "Draft of 30 December 2026 --- not refereed. Theorems 1.3 and
  1.4 rest on ... The other decimal values are floating-point output."). The status note is now a footnote to the
  title at the bottom of the first page; it begins "Not refereed." and its wording is otherwise unchanged. The
  footnote of the author follows it and reads "Scripts, logs and figures accompany this paper (...); repository:
  https://github.com/Ruqing1963/twin-chen-constant-band-weights." (was "... are at ..."). No DOI is printed yet.
- Bibliography. Papers 12 and 13 ([6], [7]) are cited in the usual form, "preprint (2027), Zenodo,
  https://doi.org/10.5281/zenodo.25868169" and "... zenodo.25868646" (both DOIs reserved on 2027-01-01; they
  resolve once the records are published). The entries no longer name the commits; they are recorded here: the
  statements of Paper 12 are quoted in the numbering of its commit c761c72 and those of Paper 13 in the numbering
  of its commit 73900bb, and since those commits the two papers have changed only on their first pages and, in
  Paper 13, in its reference to Paper 12.
- The first page has more room, so the page breaks have moved and the paper has 24 pages (25 before). No statement,
  proof, number, numbering or program is changed. Sections of this file written before this date say "draft" where
  the paper is meant, and "date line" where the footnote to the title is meant.

## Change of 2027-01-01 (Zenodo DOI)

The reserved DOI 10.5281/zenodo.25870451 is added to the author's footnote on the first page, after the address of
the repository ("Archived at Zenodo, DOI 10.5281/zenodo.25870451."). Nothing else is changed; pages 2–24 are as in
commit 2d9449e; 24 pp.
