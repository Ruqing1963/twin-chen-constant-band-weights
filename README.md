# Paper 14 — constant in Chen's theorem for twin primes; p + 2 = P_2 in short intervals

Status 2026-12-24: draft, 13 pages, not refereed.

Repository: https://github.com/Ruqing1963/twin-chen-constant-band-weights

## Files
- `paper14_twin_chen_draft.tex/.pdf` — draft.
- `twin_chen_lp.py` — linear programme, single thread, about 70 s. Writes `twin_chen_lp.json/.log`.
- `verify_twin_enclosure.py` — independent enclosure, single thread, about 11 s
  (arguments: mesh multipliers, default `8 8`). Writes `verify_twin_enclosure.json/.log`.
  It also holds the exact data of the weight `W_tw` (read by the first script).
- `make_paper14_figures.py` — `fig1_twin_constant_history.pdf`, `fig2_level_data.pdf`, `fig3_weights_and_scan.pdf`.

## Results in the draft
- Theorem 1.3: pi_{1,2}(x) >= 1.133 C_2 x/log^2 x. Enclosure Lambda(W_tw) in [1.133573, 1.136389].
  Input: linear sieve with well-factorable weights, BFI level 4/7, Fouvry–Grupp Theorem 2,
  level function theta(nu) of Wu 2004 Lemma 2.5 in the switching step, with nu the size of ANY sub-product
  of the prime factors (this sub-product rule is the source of the gain: with level 4/7 for every switched
  pattern the programme gives only 1.105).
- Theorem 1.4: (x, x + x^0.969] contains >> x^0.969/log^2 x primes p with p + 2 = P_2
  (Wu 1994: 0.973; Salerno–Vitolo: 0.9729). Same functional and weight as Paper 13, enclosure recomputed:
  [0.019518, 0.024448].
- Proposition 1.6 (conditional on Hypothesis L = Maynard–Lichtman levels for single marks): 1.142.

## Corrections to the brief
- 1.104 for twin primes is Wu 2004 (Acta Arith. 114), not Wu 2008 (Acta Arith. 131, Goldbach 0.899 only).
- The published record is 1.13 (Cai 2008, Chinese Ann. Math. Ser. B 29), after 1.123 (Cai, J. Number Theory 128).
  The draft is anchored on 1.13. Margin of Theorem 1.3 over it: 0.0036.
- Preprint: R. Li, arXiv:2405.05727v4, states 1.2759 (double sieve, Lichtman and Pascadi levels); only in the
  note to Table 1.
- Larger levels (Lichtman) change the constant by less than 0.01 in this framework; ceiling of the method 1.16.

## Open points
1. Lemmas 2.3 and 2.4 are used in the form quoted in Li–Liu (arXiv:2606.05224, Lemmas 3.4, 3.6); originals
   (Fouvry–Grupp 1986, Fouvry 1984, Wu 2004 Lemma 2.5) not read. Case (C.3) is used for primes in an interval.
2. Lemma 2.5 (Siegel–Walfisz condition for products of primes from bands) and Lemma 2.6 (well-factorable
   weights with one or two prescribed large primes) are written here and unrefereed.
3. Hypothesis L: passage from Lichtman, Corollary 3.8 (factorisation of moduli) to the sieve remainder not re-derived.
4. Bibliographic details of Table 1 are taken from the reference lists of the two preprints; the entries
   for Chen 1978, Halberstam 1975, Liu 1990 and Cai 2008 (Chinese Ann. Math.) should be checked against the journals.
5. Whether 0.972 / 0.971 / 0.97 (Cai–Lu, Wu, Cai) are stated in print for the twin form was not determined.
