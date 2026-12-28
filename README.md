# Paper 14 — constant in Chen's theorem for twin primes; p + 2 = P_2 in short intervals

Status 2026-12-28: draft, 21 pages, not refereed; third revision, after the internal review of commit 7e5e7ef
(review verdict: the explicit lower-bound sieve lemma, Lemma 2.1, had a counterexample at a prime equal to the
cut point u; 1.133 not to be confirmed until the lemma is repaired). Lemma 2.1 is now a transcription of
Iwaniec 1980, Theorem 4 (read); see "Revision of 2026-12-28". The numbers did not change.

Repository: https://github.com/Ruqing1963/twin-chen-constant-band-weights

## Files
- `paper14_twin_chen_draft.tex/.pdf` — draft.
- `twin_chen_lp.py` — linear programme, single thread, about 70 s. Writes `twin_chen_lp.json/.log`.
- `verify_twin_enclosure.py` — independent enclosure, single thread, about 10 s
  (arguments: mesh multipliers, default `8 8`). Writes `verify_twin_enclosure.json/.log`; with other
  arguments the files get a suffix (`verify_twin_enclosure_12_12.json/.log`). Printed lower ends are rounded
  down and upper ends up. It also holds the exact data of the weight `W_tw` (read by the first script).
- `make_paper14_figures.py` — `fig1_twin_constant_history.pdf`, `fig2_level_data.pdf`, `fig3_weights_and_scan.pdf`.

## Results in the draft
- Theorem 1.3: pi_{1,2}(x) >= 1.133 C_2 x/log^2 x. Enclosure Lambda(W_tw) in [1.133572, 1.136390]
  (finer run `12 12`: [1.133840, 1.136122]).
  Input: linear sieve with well-factorable weights, BFI level 4/7, Fouvry–Grupp Theorem 2,
  level function theta(nu) of Wu 2004 Lemma 2.5 in the switching step, with nu the size of ANY sub-product
  of the prime factors (this sub-product rule is the source of the gain: with level 4/7 for every switched
  pattern the programme gives only 1.105).
- Theorem 1.4: (x, x + x^0.969] contains >> x^0.969/log^2 x primes p with p + 2 = P_2
  (Wu 1994: 0.973; Salerno–Vitolo: 0.9729). Same functional and weight as Paper 13, enclosure recomputed:
  [0.019518, 0.024449]. Does not use Lemmas 2.7, 2.8 or well-factorable weights; can be refereed separately.
- Proposition 1.6 (conditional on Hypothesis L = Maynard–Lichtman levels for single marks): 1.142
  ([1.142793, 1.145610]).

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

## Corrections to the brief
- 1.104 for twin primes is Wu 2004 (Acta Arith. 114), not Wu 2008 (Acta Arith. 131, Goldbach 0.899 only).
- The published record is 1.13 (Cai 2008, Chinese Ann. Math. Ser. B 29), after 1.123 (Cai, J. Number Theory 128).
  The draft is anchored on 1.13. Margin of Theorem 1.3 over it: 0.0036.
- Preprint: R. Li, arXiv:2405.05727v4, states 1.2759 (double sieve, Lichtman and Pascadi levels); only in the
  note to Table 1.
- Larger levels (Lichtman) change the constant by less than 0.01 in this framework; ceiling of the method 1.16.

## Open points
1. Iwaniec 1980 (Acta Arith. 37) has now been read and Lemma 2.1 follows its Theorem 4. In that paper the main
   term is evaluated in detail for the upper bound only; the lower bound (28) is said to follow by the same
   arguments. Fouvry-Grupp 1986 (Crelle 370) has not been checked for this revision; the mean value theorems
   are taken from Wu 2004 (Lemmas 2.5, 2.8; arXiv:0705.1652, read) and Li-Liu (Lemmas 3.4, 3.6), which agree.
2. Lemma 2.6 (Siegel-Walfisz condition for products of primes from bands), Lemmas 2.7, 2.8 and the proofs of
   (3.6), (3.7) are written here and unrefereed.
3. Hypothesis L: passage from Lichtman, Corollary 3.8 to the sieve remainder not re-derived.
4. The enclosure has a-priori rounding bounds per sum; it is not interval arithmetic.
5. Bibliographic details of Table 1 are taken from the reference lists of the two preprints; the entries
   for Chen 1978, Halberstam 1975, Liu 1990 and Cai 2008 (Chinese Ann. Math.) should be checked against the journals.
6. Whether 0.972 / 0.971 / 0.97 (Cai-Lu, Wu, Cai) are stated in print for the twin form was not determined.
7. Paper 20 (twin branch) quotes Lemma 2.1 as its statement (Q1) and has to be brought in line (item 5 above).