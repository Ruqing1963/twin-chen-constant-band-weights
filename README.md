# Paper 14 — constant in Chen's theorem for twin primes; p + 2 = P_2 in short intervals

Status 2026-12-26: draft, 20 pages, not refereed; revised after the internal review of commit cabbf44
(review verdict: major revision, 1.133 not to be treated as proved until Lemma 2.6(ii) is replaced).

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

## Corrections to the brief
- 1.104 for twin primes is Wu 2004 (Acta Arith. 114), not Wu 2008 (Acta Arith. 131, Goldbach 0.899 only).
- The published record is 1.13 (Cai 2008, Chinese Ann. Math. Ser. B 29), after 1.123 (Cai, J. Number Theory 128).
  The draft is anchored on 1.13. Margin of Theorem 1.3 over it: 0.0036.
- Preprint: R. Li, arXiv:2405.05727v4, states 1.2759 (double sieve, Lichtman and Pascadi levels); only in the
  note to Table 1.
- Larger levels (Lichtman) change the constant by less than 0.01 in this framework; ceiling of the method 1.16.

## Open points
1. Iwaniec 1980 (Acta Arith. 37) and Fouvry-Grupp 1986 (Crelle 370) could NOT be obtained (the servers refuse
   automated download). The explicit sieve weights are taken from Lichtman's Section 5, where the lower-bound
   sieve is said to be analogous to the upper-bound one without being written out; the mean value theorems
   are taken from Wu 2004 (Lemmas 2.5, 2.8; arXiv:0705.1652, read) and Li-Liu (Lemmas 3.4, 3.6), which agree.
   A check against the two originals is still owed.
2. Lemma 2.6 (Siegel-Walfisz condition for products of primes from bands), Lemmas 2.7, 2.8 and the proofs of
   (3.6), (3.7) are written here and unrefereed.
3. Hypothesis L: passage from Lichtman, Corollary 3.8 to the sieve remainder not re-derived.
4. The enclosure has a-priori rounding bounds per sum; it is not interval arithmetic.
5. Bibliographic details of Table 1 are taken from the reference lists of the two preprints; the entries
   for Chen 1978, Halberstam 1975, Liu 1990 and Cai 2008 (Chinese Ann. Math.) should be checked against the journals.
6. Whether 0.972 / 0.971 / 0.97 (Cai-Lu, Wu, Cai) are stated in print for the twin form was not determined.
7. Paper 20 (twin branch) uses the old lemma and the old switching count and has to be revised in the same way.