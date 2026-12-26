# -*- coding: utf-8 -*-
"""
verify_twin_enclosure.py -- independent enclosure for Paper 14 (single thread, about 9 s).

Shares no code with twin_chen_lp.py (that script only reads the weight data TW_* from this file).
For explicit weights with rational band edges and rational coefficients it computes guaranteed
bounds for the functional

   Lambda = kappa A_-(lam0/a0)/lam0 - sum_i phi_i U_i + sum psi_ij P_ij - sum_{|P|>=3} K_P mu_P [W_P]_+ ,
   U_i  = int_band kappa A_+(max(L(t)/a0,1))/L(t) dt/t ,
   P_ij = int int kappa A_-(L2(u,v)/a0)/L2(u,v) du dv/(uv) ,

for three sets of level data:

 TWIN-PUB   kappa = 2 (units C_2 x/log^2 x), weight W_tw;  lam0 = 4/7;  L2 = 4/7 - u - v;
            L(t) = 4/7 - t (t <= 2/7), 2 - 6t (2/7 <= t <= 29/100), 11/20 - t (29/100 <= t <= 1/3);
            K_P = 2/theta_P, theta_P = max(1/2, max_S min_{nu in I_S} theta(nu)), S a sub-multiset of
            the bands of P with S and its complement non-empty, I_S the set of possible values of
            the sum of the variables of S, theta = the level function of Wu 2004, Lemma 2.5.
 TWIN-ML    the same, with L(t) replaced by max(L(t), thetaL(t) - t),
            thetaL(t) = max((3-a0)/5, (1+t)/2 [t >= 1/7]) for t <= 1/5, (2-t)/3 for 1/5 <= t <= 2/7.
            CONDITIONAL on Hypothesis L of the paper.
 SHORT      kappa = 4 (units (C_2/2) x^theta/log^2 x, theta = 0.969), weight W* of Paper 13;
            lam0 = theta - 1/2, L(t) = lam0 - t, L2 = lam0 - u - v, K_P = 4/lam0; admissibility
            (every pattern whose largest band starts at or below (5 - 5 theta)/2 has W_P <= 0)
            is checked in exact rational arithmetic.

Safe side of every term:
  * A_+, A_- : monotone step enclosures of the delay equations (mesh 1e-5);
  * U_i (upper), P_ij (lower): cellwise; the measure dt/t of a cell is log(b/a); L, L2 at their
    worst end points (all break points of the level functions are cell end points);
  * mu_P: all variables but the largest on cells of width 1/NN with their exact measure log((j+1)/j),
    the largest variable eliminated, 1/t at its largest (smallest) possible value; for the upper
    bound every cell combination that may meet the band of the largest variable is counted;
  * theta_P: sub-multiset ranges in exact integer arithmetic, theta at end points and break points.
Rounding (IEEE-754 binary64, round to nearest, u = 2^-53), as in the enclosure program of Paper 13.
Every sum in this file has non-negative terms.  If each of n such terms carries a relative error of
at most 64 u and the terms are added in ANY order (numpy pairwise sums, cumulative sums, the direct
sums of products of np.convolve), the computed sum S' satisfies S'/G(n) <= S <= S' G(n) with
G(n) = 1 + (n + 64) 2^-52.  Each sum is moved by its own factor G(n) in the safe direction where it
is formed (function note(); the largest factor per site is printed and stored).  Cell end points and
cell measures are computed from exact integers with one division (and one log1p), never as
differences of neighbouring grid points.  At the end each of the four terms is moved once more by
1 +- 1e-9 and the final combination by 1e-12.  This is an enclosure with a-priori rounding bounds,
not an operation-by-operation interval computation.  Printed decimals are rounded outwards.

It does NOT check the sieve inequality itself (Theorem 1.1 of the paper).
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, time, json, math, itertools
from fractions import Fraction as Fr
from math import factorial, comb
import numpy as np

# ------------------------------------------------------------------ weight data (exact)
# twin weight W_tw : band edges in units 1/8400 ; the first TW_M bands are marked
TW_UNIT = 8400
TW_EDGE = [700, 868, 1036, 1200, 1368, 1536, 1680, 1848, 2016, 2184, 2400, 2600, 2800,
           3024, 3192, 3360, 3528, 3696, 3864, 4032, 4200, 4620, 5040, 5880, 8400]
TW_M = 12
_NB = len(TW_EDGE) - 1
TW_PHI = [Fr(2, 3), Fr(2, 3), Fr(2, 3), Fr(11, 18), Fr(7, 12), Fr(5, 9), Fr(1, 2), Fr(1, 2), Fr(4, 9),
          Fr(7, 18), Fr(1, 3), Fr(1, 3)] + [Fr(0)] * (_NB - TW_M)
_ROWS = {0: ["1/3", "1/3", "1/3", "5/18", "1/4", "2/9", "1/6", "1/6", "1/9", "1/18"],
         1: ["1/3", "1/3", "5/18", "1/4", "2/9", "1/6", "1/6", "1/9", "1/18"],
         2: ["1/3", "5/18", "1/4", "2/9", "1/6", "1/6", "1/9"],
         3: ["2/9", "7/36", "1/6", "1/9", "1/9"],
         4: ["1/6", "5/36"]}
TW_PSI = {(i, i + k): Fr(v) for i, row in _ROWS.items() for k, v in enumerate(row)}

# weight W* of Paper 13 : band edges in units 1/2000 ; 8 marked bands
SH_UNIT = 2000
SH_EDGE = [144, 156, 200, 268, 310, 367, 402, 626, 648, 2000]
SH_M = 8
SH_PHI = [Fr(5, 8)] * 5 + [Fr(1, 2), Fr(3, 8), Fr(3, 8), Fr(0)]
_Q4, _Q8 = Fr(1, 4), Fr(1, 8)
SH_PSI = {(0, 0): Fr(1, 16), (0, 1): _Q4, (0, 2): _Q4, (0, 3): _Q4, (0, 4): _Q4, (0, 5): _Q8,
          (1, 1): _Q4, (1, 2): _Q4, (1, 3): _Q4, (1, 4): _Q4, (1, 5): _Q8,
          (2, 2): _Q4, (2, 3): _Q4, (2, 4): _Q4, (2, 5): _Q8, (3, 3): _Q4, (3, 4): _Q4}
SH_THETA = Fr(969, 1000)

PAD = 1e-9
BUDGET = {}


def G(n):
    """a-priori rounding factor for a sum of n non-negative terms, each with relative error <= 64 u,
    added in any order in binary64 (u = 2^-53): computed/G(n) <= exact <= computed*G(n)."""
    return 1.0 + (n + 64) * 2.0 ** -52


def note(site, n):
    """G(n) for a sum formed at `site`; the largest factor per site is recorded and printed."""
    g = G(n)
    if g - 1.0 > BUDGET.get(site, (0.0, 0))[0]:
        BUDGET[site] = (g - 1.0, int(n))
    return g


def dn6(v):
    """v rounded down to 6 decimals (printed lower ends)."""
    return math.floor(v * 1e6 - 1e-7) / 1e6


def up6(v):
    """v rounded up to 6 decimals (printed upper ends)."""
    return math.ceil(v * 1e6 + 1e-7) / 1e6

if __name__ == "__main__":
    T0 = time.time()
    HERE = os.path.dirname(os.path.abspath(__file__))
    LOG = []

    def say(*a):
        s = " ".join(str(x) for x in a)
        LOG.append(s)
        print(s, flush=True)

    # -------------------------------------------------------------- A_+ , A_- enclosures
    N1 = 100000
    SMAX = 8
    npts = SMAX * N1 + 1
    sg = np.arange(npts) / N1
    ApL = np.ones(npts); ApU = np.ones(npts)
    AmL = np.zeros(npts); AmU = np.zeros(npts)

    def step(lo_src, up_src, m, base_lo, base_up):
        # one layer [m, m+1] of A' = (other A)(s-1)/(s-1): cumulative sums of N1 cells added to the value at s = m
        i = np.arange(m * N1, (m + 1) * N1)
        lo = lo_src[i - N1] / (sg[i + 1] - 1.0) / N1
        up = up_src[i + 1 - N1] / (sg[i] - 1.0) / N1
        g = note("A+- layer: cumulative sum over one unit of s", N1 + 1)
        return (base_lo + np.cumsum(lo)) / g, (base_up + np.cumsum(up)) * g

    for m in range(2, SMAX):
        lo, up = step(ApL, ApU, m, AmL[m * N1], AmU[m * N1])
        AmL[m * N1 + 1:(m + 1) * N1 + 1] = lo
        AmU[m * N1 + 1:(m + 1) * N1 + 1] = up
        if m >= 3:
            lo, up = step(AmL, AmU, m, ApL[m * N1], ApU[m * N1])
            ApL[m * N1 + 1:(m + 1) * N1 + 1] = lo
            ApU[m * N1 + 1:(m + 1) * N1 + 1] = up
    say("check: A_-(4) in [%.6f, %.6f], exact log 3 = %.9f" % (dn6(AmL[4 * N1]), up6(AmU[4 * N1]), math.log(3)))

    def Ap_up(x):
        x = np.maximum(x, 1.0)
        return ApU[np.minimum(np.ceil(x * N1 * (1 + 1e-13)).astype(np.int64) + 1, npts - 1)]

    def Ap_lo(x):
        x = np.maximum(x, 1.0)
        return ApL[np.maximum(np.floor(x * N1 * (1 - 1e-13)).astype(np.int64) - 1, 0)]

    def Am_lo(x):
        return AmL[np.clip(np.floor(x * N1 * (1 - 1e-13)).astype(np.int64) - 1, 0, npts - 1)]

    def Am_up(x):
        return AmU[np.clip(np.ceil(x * N1 * (1 + 1e-13)).astype(np.int64) + 1, 0, npts - 1)]

    # -------------------------------------------------------------- patterns and masses
    def patterns(EDGE, UNIT, PHI, PSI, boundary=False):
        """all count vectors of rank >= 3 that can meet sum t = 1 (exact), with the weight W_P;
        boundary=True: instead the patterns with sigma^- = 1 exactly (mass 0; integers just above x)."""
        NB = len(EDGE) - 1
        out = []
        cnt = [0] * NB

        def rec(i, smin, smax, k):
            if i == NB:
                if k >= 3 and ((smin == UNIT) if boundary else (smin < UNIT < smax)):
                    w = Fr(1) - sum(PHI[a] * cnt[a] for a in range(NB) if cnt[a])
                    for (a, b), v in PSI.items():
                        if cnt[a] and cnt[b]:
                            w += v * (comb(cnt[a], 2) if a == b else cnt[a] * cnt[b])
                    out.append((tuple(cnt), w))
                return
            c = 0
            while smin + c * EDGE[i] < UNIT + (1 if boundary else 0):
                cnt[i] = c
                rec(i + 1, smin + c * EDGE[i], smax + c * EDGE[i + 1], k + c)
                c += 1
            cnt[i] = 0
        rec(0, 0, 0, 0)
        return out

    def mass_table(EDGE, UNIT, MULT, pos):
        """bounds (lo, up) for mu_P, P in pos."""
        NB = len(EDGE) - 1
        NN = UNIT * MULT
        LO = [e * MULT for e in EDGE[:-1]]
        HI = [e * MULT for e in EDGE[1:]]
        KER = {}
        memo = {}

        def ker(i):
            if i not in KER:
                j = np.arange(LO[i], HI[i], dtype=np.float64)
                KER[i] = np.log1p(1.0 / j)
            return KER[i]

        def prefix(cnt):
            if cnt in memo:
                return memo[cnt]
            top = max(i for i in range(NB) if cnt[i])
            rest = list(cnt); rest[top] -= 1; rest = tuple(rest)
            g = ker(top)
            if sum(rest) == 0:
                res = (LO[top], g.copy(), g.copy())
            else:
                off, au, al = prefix(rest)
                room = NN - (off + LO[top])
                if room < 0:
                    res = (off + LO[top], np.zeros(1), np.zeros(1))
                else:
                    gg = note("pattern masses: one convolution (each entry a sum of products)", room + 1)
                    res = (off + LO[top], np.convolve(au[:room + 1], g[:room + 1])[:room + 1] * gg,
                           np.convolve(al[:room + 1], g[:room + 1])[:room + 1] / gg)
            memo[cnt] = res
            return res

        out = {}
        for cnt in pos:
            k = sum(cnt)
            top = max(i for i in range(NB) if cnt[i])
            rest = list(cnt); rest[top] -= 1
            off, au, al = prefix(tuple(rest))
            J = off + np.arange(len(au))
            tmin = NN - J - (k - 1); tmax = NN - J      # range of the eliminated variable, in cells
            hit = (tmax > LO[top]) & (tmin < HI[top])
            up = float(np.sum(au[hit] * NN / np.maximum(tmin[hit], LO[top])))
            ins = (tmin >= LO[top]) & (tmax <= HI[top])
            lo = float(np.sum(al[ins] * NN / tmax[ins]))
            mult = 1
            for c in cnt:
                mult *= factorial(c)
            gg = note("pattern masses: sum over the cells of the last variable", len(au))
            out[cnt] = (lo / mult / gg * (1 - PAD), up / mult * gg * (1 + PAD))
        say("largest rank of a prefix that was convolved: %d (at most %d convolutions in a chain)"
            % (max(sum(c) for c in memo), max(sum(c) for c in memo) - 1))
        return out

    # -------------------------------------------------------------- level function of the switched sums
    U = TW_UNIT
    BRK = [U // 15, U // 10, 3 * U // 14, U // 4, 2 * U // 7, 2 * U // 5, U // 2]
    assert [15 * BRK[0], 10 * BRK[1], 14 * BRK[2], 4 * BRK[3], 7 * BRK[4], 5 * BRK[5], 2 * BRK[6]] == \
           [U, U, 3 * U, U, 2 * U, 2 * U, U]

    def theta_pt(n):                       # theta(n/U), n integer, exact piece selection
        if n <= 0 or n >= BRK[6]:
            return Fr(1, 2)
        nu = Fr(n, U)
        if n <= BRK[0]:
            v = (6 - 5 * nu) / 10
        elif n <= BRK[1]:
            v = Fr(1, 2) + nu
        elif n <= BRK[2]:
            v = (5 - 2 * nu) / 8
        elif n <= BRK[3]:
            v = (3 + 2 * nu) / 6
        elif n <= BRK[4]:
            v = (2 - nu) / 3
        elif n <= BRK[5]:
            v = (2 + nu) / 4
        else:
            v = 1 - nu
        return max(v, Fr(1, 2))

    TH_MEMO = {}

    def theta_min(a, b):                   # min of theta on [a/U, b/U]
        key = (a, b)
        if key not in TH_MEMO:
            TH_MEMO[key] = min(theta_pt(n) for n in [a, b] + [c for c in BRK if a < c < b])
        return TH_MEMO[key]

    def theta_P(cnt, EDGE):
        nz = [i for i in range(len(cnt)) if cnt[i]]
        tlo = sum(cnt[i] * EDGE[i] for i in nz)
        thi = sum(cnt[i] * EDGE[i + 1] for i in nz)
        tot = sum(cnt)
        best = Fr(1, 2)
        for sel in itertools.product(*[range(cnt[i] + 1) for i in nz]):
            s = sum(sel)
            if s == 0 or s == tot:
                continue
            slo = sum(c * EDGE[i] for c, i in zip(sel, nz))
            shi = sum(c * EDGE[i + 1] for c, i in zip(sel, nz))
            a = max(slo, U - (thi - shi))
            b = min(shi, U - (tlo - slo))
            if b < a or a >= BRK[6]:
                continue
            v = theta_min(a, b)
            if v > best:
                best = v
        return best

    # -------------------------------------------------------------- generic enclosure
    def enclose(name, UNIT, EDGE, M, PHI, PSI, kappa, lam0, single_L, lam2, Kfun, mu, pos, NT, NPAIR):
        a0 = EDGE[0] / UNIT
        lam0f = float(lam0)
        s0 = lam0f / a0
        assert s0 < SMAX
        root_lo = kappa * float(Am_lo(np.array([s0 * (1 - 1e-12)]))[0]) / lam0f * (1 - PAD)
        root_up = kappa * float(Am_up(np.array([s0 * (1 + 1e-12)]))[0]) / lam0f * (1 + PAD)
        marks_up = marks_lo = 0.0
        for i in range(M):
            k = np.arange(EDGE[i] * NT, EDGE[i + 1] * NT)
            La, Lb = single_L(k, UNIT * NT)                 # L at the left and right end of each cell
            assert np.all(La >= Lb) and np.all(Lb > 0)
            meas = np.log1p(1.0 / k)
            up = kappa * Ap_up(La / a0 * (1 + 1e-12)) / Lb * meas
            lo = kappa * Ap_lo(Lb / a0 * (1 - 1e-12)) / La * meas
            g = note("single marks: sum over the cells of one band", len(k))
            marks_up += float(PHI[i]) * float(np.sum(up)) * g * (1 + PAD)
            marks_lo += float(PHI[i]) * float(np.sum(lo)) / g * (1 - PAD)
        pairs_lo = pairs_up = 0.0
        lam2f = float(lam2)
        idx = np.arange(NPAIR + 1, dtype=np.float64)
        for (i, j), psi in PSI.items():
            # cell end points and measures from exact integers and one division each (no differences
            # of neighbouring grid points): end point (EDGE*NPAIR + idx*w)/(UNIT*NPAIR), measure of the
            # cell [a, a + h] = log(1 + h/a) = log1p(w/(EDGE*NPAIR + idx*w))
            wu = EDGE[i + 1] - EDGE[i]; wv = EDGE[j + 1] - EDGE[j]
            nu_ = EDGE[i] * NPAIR + idx * wu; nv_ = EDGE[j] * NPAIR + idx * wv
            eu = nu_ / (UNIT * NPAIR); ev = nv_ / (UNIT * NPAIR)
            mu_u = np.log1p(wu / nu_[:-1])[:, None]
            mu_v = np.log1p(wv / nv_[:-1])[None, :]
            Lmin = lam2f - eu[1:][:, None] - ev[1:][None, :]
            Lmax = lam2f - eu[:-1][:, None] - ev[:-1][None, :]
            lo = kappa * Am_lo(np.maximum(Lmin, 0) / a0 * (1 - 1e-12)) / Lmax * mu_u * mu_v
            up = kappa * Am_up(Lmax / a0 * (1 + 1e-12)) / np.maximum(Lmin, 1e-9) * mu_u * mu_v
            if i == j:                                       # region u < v: half of the diagonal cells
                tri = np.triu(np.ones(lo.shape), 1) + 0.5 * np.eye(NPAIR)
                lo = lo * tri
                up = up * tri
            g = note("pair marks: sum over the cells of one box", lo.size)
            pairs_lo += float(psi) * float(np.sum(lo)) / g * (1 - PAD)
            pairs_up += float(psi) * float(np.sum(up)) * g * (1 + PAD)
        marks_up *= (1 + PAD); marks_lo *= (1 - PAD)        # sums over the bands / boxes (at most 33 terms)
        pairs_up *= (1 + PAD); pairs_lo *= (1 - PAD)
        sw_up = sw_lo = 0.0
        for cnt, w in pos:
            K = float(Kfun(cnt))
            lo, up = mu[cnt]
            sw_up += K * float(w) * up
            sw_lo += K * (1 - 3e-12) * float(w) * lo
        g = note("switched term: sum over the patterns with W > 0", len(pos))
        sw_up *= g * (1 + PAD); sw_lo *= (1 - PAD) / g
        L_lo = root_lo - marks_up + pairs_lo - sw_up - 1e-12
        L_up = root_up - marks_lo + pairs_up - sw_lo + 1e-12
        say("")
        say("[%s]" % name)
        say("  (lower ends rounded down, upper ends rounded up, 6 decimals)")
        say("  root          in [%.6f, %.6f]" % (dn6(root_lo), up6(root_up)))
        say("  single marks  in [%.6f, %.6f]" % (dn6(marks_lo), up6(marks_up)))
        say("  pair marks    in [%.6f, %.6f]" % (dn6(pairs_lo), up6(pairs_up)))
        say("  switched term in [%.6f, %.6f]" % (dn6(sw_lo), up6(sw_up)))
        say("  Lambda        in [%.6f, %.6f]" % (dn6(L_lo), up6(L_up)))
        return {"root": [root_lo, root_up], "marks": [marks_lo, marks_up], "pairs": [pairs_lo, pairs_up],
                "switched": [sw_lo, sw_up], "Lambda": [L_lo, L_up]}

    RES = {}
    MULT_TW = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    MULT_SH = int(sys.argv[2]) if len(sys.argv) > 2 else 8

    # ============================================================== twin primes
    say("W_tw: alpha0 = %s; band edges /%d = %s; %d marked bands" % (Fr(TW_EDGE[0], TW_UNIT), TW_UNIT, TW_EDGE, TW_M))
    say("      phi = %s" % [str(x) for x in TW_PHI[:TW_M]])
    say("      psi = %s" % {k: str(v) for k, v in sorted(TW_PSI.items())})
    # support conditions (exact): single marks below x^(1/3); pair marks: 2 e_{j+1} <= 4/7, e_{j+1} + 2 e_{i+1} <= 4/7
    assert Fr(TW_EDGE[TW_M], TW_UNIT) == Fr(1, 3) and Fr(TW_EDGE[0], TW_UNIT) == Fr(1, 12)
    for (i, j) in TW_PSI:
        assert i <= j < TW_M
        assert 7 * 2 * TW_EDGE[j + 1] <= 4 * TW_UNIT and 7 * (TW_EDGE[j + 1] + 2 * TW_EDGE[i + 1]) <= 4 * TW_UNIT, (i, j)
    assert 7 * (TW_UNIT // 7) == TW_UNIT and 100 * (29 * TW_UNIT // 100) == 29 * TW_UNIT
    assert TW_UNIT // 7 in TW_EDGE and TW_UNIT // 5 in TW_EDGE and 2 * TW_UNIT // 7 in TW_EDGE
    say("      support conditions of the single and pair marks: checked (exact)")
    pats = patterns(TW_EDGE, TW_UNIT, TW_PHI, TW_PSI)
    pos = [(c, w) for c, w in pats if w > 0]
    say("patterns of rank >= 3 meeting sum t = 1: %d ; with W_tw > 0: %d ; max W_tw = %s ; max rank with W_tw > 0: %d"
        % (len(pats), len(pos), max(w for _, w in pos), max(sum(c) for c, _ in pos)))
    t1 = time.time()
    mu = mass_table(TW_EDGE, TW_UNIT, MULT_TW, [c for c, _ in pos])
    say("masses: cells 1/%d, %.1fs;  sum mu_P [W_P]_+ in [%.6f, %.6f]"
        % (TW_UNIT * MULT_TW, time.time() - t1, dn6(sum(float(w) * mu[c][0] for c, w in pos) * (1 - PAD)),
           up6(sum(float(w) * mu[c][1] for c, w in pos) * (1 + PAD))))
    THP = {c: theta_P(c, TW_EDGE) for c, _ in pos}
    hist = {}
    for c, w in pos:
        hist[THP[c]] = hist.get(THP[c], 0.0) + float(w) * mu[c][1]
    say("levels theta_P of the switched patterns (value: share of sum mu_P [W_P]_+):")
    tot = sum(hist.values())
    for lo_, hi_ in ((0.5, 0.57), (0.57, 0.58), (0.58, 0.59), (0.59, 0.5999), (0.5999, 0.61)):
        say("   theta_P in [%.2f, %.2f): %.4f" % (lo_, hi_, sum(v for t, v in hist.items() if lo_ <= float(t) < hi_) / tot))
    say("   min theta_P = %s, max theta_P = %s" % (min(THP.values()), max(THP.values())))

    def Ktw(cnt):
        return 2.0 / float(THP[cnt]) * (1 + 1e-12)

    B27, B29, B15, B17 = 2 * TW_UNIT // 7, 29 * TW_UNIT // 100, TW_UNIT // 5, TW_UNIT // 7

    def L_pub(k, den):
        """4/7 - t, 2 - 6t, 11/20 - t at both ends of the cell [k/den, (k+1)/den] (piece chosen exactly)."""
        r = den // TW_UNIT
        a = k / den; b = (k + 1) / den
        p1 = k < B27 * r
        p2 = (k >= B27 * r) & (k < B29 * r)
        La = np.where(p1, 4 / 7 - a, np.where(p2, 2 - 6 * a, 11 / 20 - a))
        Lb = np.where(p1, 4 / 7 - b, np.where(p2, 2 - 6 * b, 11 / 20 - b))
        return La, Lb

    a0tw = TW_EDGE[0] / TW_UNIT

    def L_ml(k, den):
        r = den // TW_UNIT
        La, Lb = L_pub(k, den)
        a = k / den; b = (k + 1) / den
        q1 = k < B15 * r
        q2 = (k >= B15 * r) & (k < B27 * r)
        q0 = (k >= B17 * r) & q1

        def th(t):
            v = np.where(q1, (3 - a0tw) / 5, np.where(q2, (2 - t) / 3, 0.0))
            return np.maximum(v, np.where(q0, (1 + t) / 2, 0.0))
        return np.maximum(La, th(a) - a), np.maximum(Lb, th(b) - b)

    RES["TWIN-PUB"] = enclose("TWIN-PUB: published levels, units C_2 x/log^2 x", TW_UNIT, TW_EDGE, TW_M, TW_PHI,
                              TW_PSI, 2.0, Fr(4, 7), L_pub, Fr(4, 7), Ktw, mu, pos, 40, 300)
    RES["TWIN-ML"] = enclose("TWIN-ML: CONDITIONAL on Hypothesis L (Maynard--Lichtman single-mark levels)", TW_UNIT,
                             TW_EDGE, TW_M, TW_PHI, TW_PSI, 2.0, Fr(4, 7), L_ml, Fr(4, 7), Ktw, mu, pos, 40, 300)
    RES["TWIN-PUB"]["n_patterns"] = len(pats); RES["TWIN-PUB"]["n_positive"] = len(pos)

    # ============================================================== short intervals
    lam = SH_THETA - Fr(1, 2)
    csw = (5 - 5 * SH_THETA) / 2
    say("")
    say("W* (Paper 13): alpha0 = %s; band edges /%d = %s; theta = %s, lambda = %s, c_sw = %s"
        % (Fr(SH_EDGE[0], SH_UNIT), SH_UNIT, SH_EDGE, SH_THETA, lam, csw))
    assert Fr(SH_EDGE[SH_M], SH_UNIT) < lam
    for (i, j) in SH_PSI:
        assert Fr(SH_EDGE[i + 1] + SH_EDGE[j + 1], SH_UNIT) <= Fr(1, 2)
    pats_s = patterns(SH_EDGE, SH_UNIT, SH_PHI, SH_PSI)
    NBs = len(SH_EDGE) - 1
    inad = [(c, w) for c, w in pats_s if not Fr(SH_EDGE[max(i for i in range(NBs) if c[i])], SH_UNIT) > csw]
    bad = [(c, w) for c, w in inad if w > 0]
    say("patterns: %d ; largest band starting at or below c_sw: %d, of which with W* > 0: %d  -> %s"
        % (len(pats_s), len(inad), len(bad), "admissible" if not bad else "NOT ADMISSIBLE"))
    if bad:
        raise SystemExit("weight not admissible")
    # boundary patterns sigma^- = 1 (mass 0): integers n in (x, x + h + 2] may have them, so the
    # admissibility condition W_P <= 0 is checked for them as well (exact)
    bnd = patterns(SH_EDGE, SH_UNIT, SH_PHI, SH_PSI, boundary=True)
    bnd_inad = [(c, w) for c, w in bnd if not Fr(SH_EDGE[max(i for i in range(NBs) if c[i])], SH_UNIT) > csw]
    bnd_bad = [(c, w) for c, w in bnd_inad if w > 0]
    say("boundary patterns (sum of lower band ends = 1, rank >= 3): %d ; largest band starting at or below c_sw: %d, "
        "of which with W* > 0: %d" % (len(bnd), len(bnd_inad), len(bnd_bad)))
    for c, w in bnd:
        say("   %s  W* = %s" % (c, w))
    if bnd_bad:
        raise SystemExit("weight not admissible (boundary pattern)")
    e_first_adm = min(Fr(SH_EDGE[max(i for i in range(NBs) if c[i])], SH_UNIT)
                      for c, w in pats_s + bnd if Fr(SH_EDGE[max(i for i in range(NBs) if c[i])], SH_UNIT) > csw)
    say("least lower end e of the largest band over the admissible patterns: %s ; 1 - e = %s < (5 theta - 3)/2 = %s"
        % (e_first_adm, 1 - e_first_adm, (5 * SH_THETA - 3) / 2))
    assert 1 - e_first_adm < (5 * SH_THETA - 3) / 2
    pos_s = [(c, w) for c, w in pats_s if w > 0]
    mu_s = mass_table(SH_EDGE, SH_UNIT, MULT_SH, [c for c, _ in pos_s])
    lamf = float(lam)

    def L_sh(k, den):
        return lamf - k / den, lamf - (k + 1) / den

    RES["SHORT"] = enclose("SHORT: theta = 0.969, units (C_2/2) x^theta/log^2 x", SH_UNIT, SH_EDGE, SH_M, SH_PHI,
                           SH_PSI, 4.0, lam, L_sh, lam, lambda cnt: 4.0 / lamf * (1 + 1e-12), mu_s, pos_s, 200, 600)
    RES["SHORT"]["n_patterns"] = len(pats_s); RES["SHORT"]["n_positive"] = len(pos_s)

    say("")
    say("SUMMARY")
    say("  twin constant, published levels :  Lambda(W_tw) >= %.6f   (published: 1.104 Wu, 1.13 Cai)" % dn6(RES["TWIN-PUB"]["Lambda"][0]))
    say("  twin constant, Hypothesis L     :  Lambda(W_tw) >= %.6f   (conditional)" % dn6(RES["TWIN-ML"]["Lambda"][0]))
    say("  short intervals, theta = 0.969  :  Lambda(W*)   >= %.6f   -> %s"
        % (dn6(RES["SHORT"]["Lambda"][0]), "POSITIVE" if RES["SHORT"]["Lambda"][0] > 0 else "not decided"))
    say("")
    say("a-priori rounding factors G(n) - 1 = (n + 64) 2^-52, largest per site (binary64, u = 2^-53):")
    for site, (v, n) in BUDGET.items():
        say("   %-66s n <= %8d   G - 1 = %.3e" % (site, n, v))
    say("   final safety factor on each term: 1 +- %.0e ; final combination: -+ 1e-12" % PAD)
    say("time %.1fs" % (time.time() - T0))
    SUF = "" if (MULT_TW, MULT_SH) == (8, 8) else "_%d_%d" % (MULT_TW, MULT_SH)
    json.dump({"twin_weight": {"unit": TW_UNIT, "edges": TW_EDGE, "marked": TW_M, "phi": [str(x) for x in TW_PHI],
                               "psi": {"%d,%d" % k: str(v) for k, v in TW_PSI.items()}},
               "cells_twin": TW_UNIT * MULT_TW, "cells_short": SH_UNIT * MULT_SH,
               "theta_P_hist": {str(k): v for k, v in sorted(hist.items())},
               "rounding_factors_minus_1": {k: {"value": v, "n": n} for k, (v, n) in BUDGET.items()},
               "results": RES, "seconds": time.time() - T0},
              open(os.path.join(HERE, "verify_twin_enclosure%s.json" % SUF), "w"), indent=1)
    open(os.path.join(HERE, "verify_twin_enclosure%s.log" % SUF), "w", encoding="utf-8").write("\n".join(LOG) + "\n")
