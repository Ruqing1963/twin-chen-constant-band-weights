# -*- coding: utf-8 -*-
"""
twin_chen_lp.py  --  Paper 14, single-thread numerical part (floating point, NOT a certificate).

Chen's theorem for twin primes:   pi_{1,2}(x) = #{p <= x : p + 2 = P_2}  >=  C * C_2 x / log^2 x,
C_2 = 2 prod_{p>2} (1 - 1/(p-1)^2), and the same problem for p in (x, x + x^theta].

Band weight on the x^alpha0-rough integers n = p + 2:
        W(n) = 1 - sum_i phi_i n_i + sum_{i<=j} psi_ij (pairs),
        1[Omega(n) <= 2]  >=  W(n) - [W(n)]_+ 1[Omega(n) >= 3].
Lower bound functional (units C_2 x / log^2 x):
        Lambda = root - sum phi_i U_i + sum psi_ij P_ij - sum_{|P|>=3} K_P mu_P [W_P]_+ ,
concave and piecewise linear in (phi, psi): a linear programme.

Level data ("profiles"):
  BV    level 1/2 everywhere (Bombieri--Vinogradov, Pan--Ding).           calibration only
  PUB   published levels for the fixed residue -2:
          root and pair marks : well-factorable level 4/7 (Bombieri--Friedlander--Iwaniec);
          single mark at x^t  : 4/7 (t <= 2/7), 2-5t (2/7 < t <= 0.29), 11/20 (t <= 1/3)
                                (Fouvry--Grupp, Theorem 2);
          switched products   : level theta(nu) of Wu 2004, Lemma 2.5, where x^nu is the size of
                                ANY sub-product of the prime factors (the factor "beta").
  ML    PUB, and for single marks the level max(4/7, theta_ML(t)), theta_ML(t) = (1+t)/2 for
        1/7 <= t <= 1/5 and (2-t)/3 for 1/5 <= t <= 2/7  (Maynard's theorem with the factorisation
        criterion of Lichtman, arXiv:2109.02851, Corollary 3.8).  Reported as CONDITIONAL on the
        statement of that level; its hypotheses are not re-derived here.
  SHORT p in (x, x + x^theta]: level theta - 1/2 everywhere, switching by Wu's mean value theorem
        (range 1 - e < (5 theta - 3)/2 for the largest band [e, e')).  Normalisation of Paper 13:
        units (C_2/2) x^theta / log^2 x.  A weight is admissible (Section 4.1 of the paper) if
        W_P <= 0 for EVERY realisable pattern (sigma^- <= 1 < sigma^+, rank >= 3) whose largest band
        begins at or below c_sw = (5 - 5 theta)/2.  These patterns are enumerated in exact rational
        arithmetic and W_P <= 0 is imposed on each of them as a constraint of the programme; this
        does not depend on the grid on which the pattern masses are computed.  (Patterns of very
        small mass are invisible on that grid, so a penalty on the visible patterns is not enough:
        on the first grid below 11, 12 and 13 primes of the first band are such patterns.)

Single thread; run time about three minutes.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, time, itertools
from math import comb, factorial, log
from fractions import Fraction as Fr
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, vstack

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
LOG = []


def say(*a):
    s = " ".join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


EG = 0.5772156649015329

# ---------------------------------------------------------------------------------------
# linear sieve functions  A+(s) = s F(s)/(2 e^gamma),  A-(s) = s f(s)/(2 e^gamma)
# ---------------------------------------------------------------------------------------
DS = 1.0e-3
SMAX = 16.0
_n = int(round(SMAX / DS)) + 1
_k = int(round(1.0 / DS))
SG = np.arange(_n) * DS
AP = np.ones(_n)
AM = np.zeros(_n)
for i in range(2 * _k + 1, _n):
    g0 = AP[i - 1 - _k] / SG[i - 1 - _k]
    g1 = AP[i - _k] / SG[i - _k]
    AM[i] = AM[i - 1] + 0.5 * DS * (g0 + g1)
    if i > 3 * _k:
        h0 = AM[i - 1 - _k] / SG[i - 1 - _k]
        h1 = AM[i - _k] / SG[i - _k]
        AP[i] = AP[i - 1] + 0.5 * DS * (h0 + h1)
UW = np.zeros(_n)
UW[: 2 * _k + 1] = 1.0
WB = np.zeros(_n)
WB[_k: 2 * _k + 1] = 1.0 / SG[_k: 2 * _k + 1]
for i in range(2 * _k + 1, _n):
    UW[i] = UW[i - 1] + 0.5 * DS * (WB[i - 1 - _k] + WB[i - _k])
    WB[i] = UW[i] / SG[i]


def Aplus(s):
    return np.interp(np.clip(s, 1.0, SMAX), SG, AP)


def Aminus(s):
    return np.interp(np.clip(s, 0.0, SMAX), SG, AM)


def wbuch(u):
    return np.interp(np.clip(u, 1.0, SMAX), SG, WB)


# ---------------------------------------------------------------------------------------
# level data
# ---------------------------------------------------------------------------------------
TH_BREAKS = [1 / 15, 1 / 10, 3 / 14, 1 / 4, 2 / 7, 2 / 5, 1 / 2]


def theta_sw(nu):
    """Wu 2004 Lemma 2.5 (= Li--Liu Lemma 3.4): level for alpha*beta, beta of size X^nu."""
    if nu <= 0 or nu >= 1:
        return 0.5
    if nu <= 1 / 15:
        v = (6 - 5 * nu) / 10
    elif nu <= 1 / 10:
        v = 0.5 + nu
    elif nu <= 3 / 14:
        v = (5 - 2 * nu) / 8
    elif nu <= 1 / 4:
        v = (3 + 2 * nu) / 6
    elif nu <= 2 / 7:
        v = (2 - nu) / 3
    elif nu <= 2 / 5:
        v = (2 + nu) / 4
    elif nu <= 1 / 2:
        v = 1 - nu
    else:
        v = 0.5
    return max(v, 0.5)


def theta_sw_min(a, b):
    """minimum of theta_sw on [a, b] (piecewise linear: end points and break points)."""
    pts = [a, b] + [c for c in TH_BREAKS if a < c < b]
    return min(theta_sw(p) for p in pts)


def single_pub(t):
    t = np.asarray(t, dtype=float)
    return np.where(t <= 2 / 7, 4 / 7 - t,
                    np.where(t <= 0.29, 2 - 6 * t, np.where(t <= 1 / 3, 11 / 20 - t, 0.5 - t)))


def single_ml(a0):
    sm = (3 - a0) / 5 if a0 <= 1 / 12 + 1e-12 else 0.0

    def f(t):
        t = np.asarray(t, dtype=float)
        th = np.where(t <= 1 / 5, np.maximum(sm, np.where(t >= 1 / 7, (1 + t) / 2, 0.0)),
                      np.where(t <= 2 / 7, (2 - t) / 3, 0.0))
        return np.maximum(single_pub(t), th - t)
    return f


def pair_box_ok(eu, ev):
    """pair mark on the box of two bands with upper edges eu <= ev: the vector (x^v, x^u) must be
       well-factorable of level 4/7 on the whole box:  2 ev <= 4/7  and  ev + 2 eu <= 4/7."""
    return 2 * ev <= 4 / 7 + 1e-12 and ev + 2 * eu <= 4 / 7 + 1e-12


# ---------------------------------------------------------------------------------------
# bands and pattern masses
# ---------------------------------------------------------------------------------------
NG = 2000
H = 1.0 / NG


def cell_masses(lo, hi):
    j0 = int(math.floor(lo / H + 1e-12))
    j1 = int(math.ceil(hi / H - 1e-12))
    a = np.maximum(np.arange(j0, j1) * H, lo)
    b = np.minimum(np.arange(j0 + 1, j1 + 1) * H, hi)
    return j0, np.log(b / a)


def enumerate_patterns(edges):
    """band multisets of rank >= 2 meeting sum t = 1, with masses
       int delta(1 - sum t) prod dt/t / prod n_i!"""
    B = len(edges) - 1
    ker = [cell_masses(edges[i], edges[i + 1]) for i in range(B)]
    lo = edges[:-1]
    hi = edges[1:]
    pats = []
    rank2 = {}

    def value_at_one(off, arr, i, k):
        j0, g = ker[i]
        tot = 0.0
        for J, wgt in ((NG - k // 2, 1.0),) if k % 2 == 0 else ((NG - (k + 1) // 2, 0.5), (NG - (k - 1) // 2, 0.5)):
            ja = max(j0, J - off - (len(arr) - 1))
            jb = min(j0 + len(g) - 1, J - off)
            if jb >= ja:
                seg_g = g[ja - j0: jb - j0 + 1]
                seg_a = arr[J - off - jb: J - off - ja + 1][::-1]
                tot += wgt * float(np.dot(seg_a, seg_g))
        return tot / H

    def dfs(start, counts, off, arr, smin, smax, k):
        for i in range(start, B):
            if smin + lo[i] > 1.0 + 1e-12:
                break
            counts[i] += 1
            if smax + hi[i] >= 1.0 - 1e-12 and k + 1 >= 2:
                m = value_at_one(off, arr, i, k + 1)
                if m > 1e-13:
                    mult = 1
                    for c in counts:
                        mult *= factorial(c)
                    if k + 1 == 2:
                        rank2[tuple(counts)] = m / mult
                    else:
                        pats.append((tuple(counts), m / mult))
            if smin + 2 * lo[i] <= 1.0 + 1e-12:
                j0, g = ker[i]
                na = np.convolve(arr, g)
                noff = off + j0
                if noff + len(na) - 1 > NG:
                    na = na[: max(NG - noff + 1, 0)]
                if len(na):
                    dfs(i, counts, noff, na, smin + lo[i], smax + hi[i], k + 1)
            counts[i] -= 1

    for i in range(B):
        if 2 * lo[i] > 1.0 + 1e-12:
            break
        counts = [0] * B
        counts[i] = 1
        j0, g = ker[i]
        dfs(i, counts, j0, g.copy(), lo[i], hi[i], 1)
    return pats, rank2


def gl_nodes(a, b, n=24):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (b - a) * x + 0.5 * (a + b), 0.5 * (b - a) * w


def make_edges(alpha0, width, marked_top=1 / 3, special=(1 / 7, 1 / 5, 2 / 7),
               upper=(0.36, 0.38, 0.40, 0.42, 0.44, 0.46, 0.48, 0.5, 0.55, 0.6, 0.7, 1.0)):
    """marked band edges alpha0 = e_0 < ... < e_M = marked_top, then unmarked bands."""
    pts = [alpha0]
    x = alpha0
    while x + width < marked_top - 1e-9:
        x += width
        pts.append(x)
    pts += [s for s in special if alpha0 < s < marked_top]
    pts = sorted(pts)
    out = [pts[0]]
    for p in pts[1:]:
        if p - out[-1] < 0.4 * width:
            if any(abs(p - s) < 1e-12 for s in special):
                if len(out) > 1:
                    out[-1] = p
                else:
                    out.append(p)
            continue
        out.append(p)
    out.append(marked_top)
    M = len(out) - 1
    return out + [u for u in upper if u > marked_top + 1e-9], M


class Model:
    """kappa: 2 for C_2-units; level data through callables.
       root_level : level of the lower bound sieve for S(A, z)
       single(t)  : level left for the sieve of A_p, p = x^t  (i.e. D/p)
       pair(u,v)  : level left for the sieve of A_{p1 p2}
       price(cn)  : switched price K_P of a pattern (count vector over all bands)"""

    def __init__(self, edges, M, kappa, root_level, single, pair, price, pair_cap=None, pair_ok=None):
        self.edges, self.M, self.k = list(edges), M, kappa
        self.B = len(edges) - 1
        self.a0 = edges[0]
        self.single, self.pair = single, pair
        k = kappa
        self.root = k * float(Aminus(root_level / self.a0)) / root_level
        self.U = np.zeros(M)
        for i in range(M):
            brk = [c for c in (1 / 7, 1 / 5, 2 / 7, 0.29, 1 / 3) if edges[i] < c < edges[i + 1]]
            pts = [edges[i]] + brk + [edges[i + 1]]
            for a, b in zip(pts[:-1], pts[1:]):
                t, w = gl_nodes(a, b, 32)
                L = np.asarray(single(t), dtype=float)
                self.U[i] += float(np.sum(w * k * Aplus(L / self.a0) / L / t))
        self.pairs, self.P = [], []
        for i in range(M):
            for j in range(i, M):
                if pair_cap is not None and edges[i + 1] + edges[j + 1] > pair_cap + 1e-12:
                    continue
                if pair_ok is not None and not pair_ok(edges[i + 1], edges[j + 1]):
                    continue
                v = self.pair_lower(i, j)
                if v > 1e-7:
                    self.pairs.append((i, j))
                    self.P.append(v)
        self.P = np.array(self.P)
        pats, self.rank2 = enumerate_patterns(self.edges)
        self.pats = pats
        self.K = np.array([price(cn) for cn, _ in pats])
        self.mu = np.array([m for _, m in pats])
        self.pricev = self.K * self.mu
        self.mass3 = float(self.mu.sum())
        self.mass2 = float(sum(self.rank2.values()))
        self.hard = []            # count vectors P on which W_P <= 0 is a constraint (short intervals only)
        self.hard_residual = 0.0  # largest value of W_P over these patterns at the last optimum
        self._build_rows()

    def pair_lower(self, i, j):
        e = self.edges
        u, wu = gl_nodes(e[i], e[i + 1], 20)
        v, wv = gl_nodes(e[j], e[j + 1], 20)
        Ug, Vg = np.meshgrid(u, v, indexing="ij")
        W = np.outer(wu, wv)
        L = self.pair(np.minimum(Ug, Vg), np.maximum(Ug, Vg))
        Ls = np.where(L > 1e-9, L, 1.0)
        val = np.where(L > 1e-9, self.k * Aminus(Ls / self.a0) / Ls, 0.0) / (Ug * Vg)
        tot = float(np.sum(W * val))
        return 0.5 * tot if i == j else tot

    def _build_rows(self):
        M = self.M
        pidx = {pr: q for q, pr in enumerate(self.pairs)}
        rows, cols, vals = [], [], []
        for r, (cn, _) in enumerate(self.pats):
            nz = [i for i in range(M) if cn[i]]
            for i in nz:
                rows.append(r); cols.append(i); vals.append(-float(cn[i]))
            for a, i in enumerate(nz):
                if (i, i) in pidx and cn[i] >= 2:
                    rows.append(r); cols.append(M + pidx[(i, i)]); vals.append(float(comb(cn[i], 2)))
                for j in nz[a + 1:]:
                    if (i, j) in pidx:
                        rows.append(r); cols.append(M + pidx[(i, j)]); vals.append(float(cn[i] * cn[j]))
        self._rcv = (np.array(rows), np.array(cols), np.array(vals))
        self.nvar0 = M + len(self.pairs)

    def weights_of_patterns(self, phi, psi):
        r, c, v = self._rcv
        A = csr_matrix((v, (r, c)), shape=(len(self.pats), self.nvar0))
        return 1.0 + A @ np.concatenate([phi, psi])

    def psi_vector(self, psi_dict):
        return np.array([psi_dict.get(pr, 0.0) for pr in self.pairs])

    def value_fixed(self, phi, psi):
        Wp = self.weights_of_patterns(phi, psi)
        return (self.root - float(phi @ self.U) + float(psi @ self.P)
                - float(self.pricev @ np.maximum(Wp, 0)))

    def terms(self, phi, psi):
        Wp = self.weights_of_patterns(phi, psi)
        return (self.root, float(phi @ self.U), float(psi @ self.P),
                float(self.pricev @ np.maximum(Wp, 0)), Wp)

    def solve(self, pairs_on=True):
        M, npair, R = self.M, len(self.pairs), len(self.pats)
        c = np.concatenate([self.U, -self.P, self.pricev])
        r, cc, v = self._rcv
        A = csr_matrix((np.concatenate([v, -np.ones(R)]),
                        (np.concatenate([r, np.arange(R)]), np.concatenate([cc, M + npair + np.arange(R)]))),
                       shape=(R, M + npair + R))
        bounds = [(0, 4)] * M + [(0, 4 if pairs_on else 0)] * npair + [(0, None)] * R
        b = -np.ones(R)
        H = None
        if self.hard:
            # rows  W_P = 1 - sum phi_i n_i + sum psi_ij (pairs) <= 0  without a slack variable
            pidx = {pr: q for q, pr in enumerate(self.pairs)}
            rows, cols, vals = [], [], []
            for r_, cn in enumerate(self.hard):
                nz = [i for i in range(M) if cn[i]]
                assert all(cn[i] == 0 for i in range(M, self.B)), "a constrained pattern has an unmarked band"
                for i in nz:
                    rows.append(r_); cols.append(i); vals.append(-float(cn[i]))
                for a, i in enumerate(nz):
                    if (i, i) in pidx and cn[i] >= 2:
                        rows.append(r_); cols.append(M + pidx[(i, i)]); vals.append(float(comb(cn[i], 2)))
                    for j in nz[a + 1:]:
                        if (i, j) in pidx:
                            rows.append(r_); cols.append(M + pidx[(i, j)]); vals.append(float(cn[i] * cn[j]))
            H = csr_matrix((vals, (rows, cols)), shape=(len(self.hard), M + npair + R))
            A = vstack([A, H]).tocsr()
            b = np.concatenate([b, -np.ones(len(self.hard))])
        res = linprog(c, A_ub=A, b_ub=b, bounds=bounds, method="highs-ds",
                      options={"presolve": True})
        if res.status != 0:
            raise RuntimeError(res.message)
        self.hard_residual = float(np.max(1.0 + H @ res.x)) if H is not None else 0.0
        return self.root - res.fun, res.x[:M], res.x[M:M + npair]


def subset_price(edges, kappa):
    """K_P = kappa / max over proper sub-multisets S of min theta_sw over the range of nu_S."""
    lo, hi = edges[:-1], edges[1:]
    B = len(lo)

    def price(cn):
        nz = [i for i in range(B) if cn[i]]
        tlo = sum(cn[i] * lo[i] for i in nz)
        thi = sum(cn[i] * hi[i] for i in nz)
        best = 0.5
        for sel in itertools.product(*[range(cn[i] + 1) for i in nz]):
            s = sum(sel)
            if s == 0 or s == sum(cn):
                continue
            slo = sum(c * lo[i] for c, i in zip(sel, nz))
            shi = sum(c * hi[i] for c, i in zip(sel, nz))
            a = max(slo, 1.0 - (thi - shi))
            b = min(shi, 1.0 - (tlo - slo))
            if a > 0.5 or b < a:
                continue
            v = theta_sw_min(a, b)
            if v > best:
                best = v
        return kappa / best
    return price


def twin_model(alpha0, width, profile, edges=None, M=None):
    if edges is None:
        edges, M = make_edges(alpha0, width)
    if profile == "BV":
        return Model(edges, M, 2.0, 0.5, lambda t: 0.5 - np.asarray(t, dtype=float),
                     lambda u, v: 0.5 - u - v, lambda cn: 4.0)
    single = single_pub if profile == "PUB" else single_ml(edges[0])
    return Model(edges, M, 2.0, 4 / 7, single, lambda u, v: 4 / 7 - u - v, subset_price(edges, 2.0),
                 pair_ok=pair_box_ok)


def short_edges(theta, cut, width=Fr(1, 50), ratio=Fr(13, 2)):
    """exact band edges for theta (a Fraction): alpha0 = lambda/ratio, marked bands of the given width
       up to lambda - 1/50, one unmarked band up to 1; cut=True: one more edge at c_sw + 1/2000 if
       this point lies strictly between two of the marked edges."""
    lam = theta - Fr(1, 2)
    csw = (5 - 5 * theta) / 2
    pts = [lam / ratio]
    top = lam - Fr(1, 50)
    while pts[-1] + width < top:
        pts.append(pts[-1] + width)
    pts.append(top)
    c = csw + Fr(1, 2000)
    if cut and pts[0] < c < pts[-1] and c not in pts:
        pts = sorted(pts + [c])
    return pts + [Fr(1)], len(pts) - 1, lam, csw


def not_admissible(edges, csw):
    """all count vectors of rank >= 3 with sigma^- <= 1 < sigma^+ whose largest band begins at or
       below c_sw (exact rational arithmetic; the boundary patterns sigma^- = 1 are included)."""
    NB = len(edges) - 1
    low = [i for i in range(NB) if edges[i] <= csw]
    out = []
    cnt = [0] * NB

    def rec(pos, smin, smax, k):
        if pos == len(low):
            if k >= 3 and smin <= 1 < smax:
                out.append(tuple(cnt))
            return
        i = low[pos]
        c = 0
        while smin + c * edges[i] <= 1:
            cnt[i] = c
            rec(pos + 1, smin + c * edges[i], smax + c * edges[i + 1], k + c)
            c += 1
        cnt[i] = 0
    rec(0, Fr(0), Fr(0), 0)
    return out


def short_model(theta, cut=False):
    """theta a Fraction.  The constraints W_P <= 0 for the realisable patterns that are not
       admissible are rows of the programme (Model.hard); every other pattern is switched at 4/lambda."""
    ex, M, lam, csw = short_edges(theta, cut)
    edges = [float(e) for e in ex]
    lamf = float(lam)
    K = 4.0 / lamf
    m = Model(edges, M, 4.0, lamf, lambda t: lamf - np.asarray(t, dtype=float),
              lambda u, v: lamf - u - v, lambda cn: K, pair_cap=0.5)
    m.hard = not_admissible(ex, csw)
    m.exact_edges = ex
    return m


# explicit weights (the same data as in verify_twin_enclosure.py; here only evaluated in floating point)
def explicit_twin():
    from verify_twin_enclosure import TW_EDGE, TW_UNIT, TW_M, TW_PHI, TW_PSI
    edges = [e / TW_UNIT for e in TW_EDGE]
    return edges, TW_M, np.array([float(x) for x in TW_PHI[:TW_M]]), {k: float(v) for k, v in TW_PSI.items()}


if __name__ == "__main__":
    OUT = {"note": "floating point; not a certificate"}
    say("=" * 86)
    say("A. Calibration")
    say("=" * 86)

    def seg_int(fun, a, b, brk, n=64):
        pts = [a] + [x for x in brk if a < x < b] + [b]
        s = 0.0
        for l, h in zip(pts[:-1], pts[1:]):
            x, w = gl_nodes(l, h, n)
            s += float(np.sum(w * fun(x)))
        return s

    def dbl(fun, a, b, glo, ghi, n=160):
        x, w = gl_nodes(a, b, n)
        tot = 0.0
        for xi, wi in zip(x, w):
            l, h = glo(xi), ghi(xi)
            if h > l:
                y, wy = gl_nodes(l, h, 64)
                tot += wi * float(np.sum(wy * fun(xi, y)))
        return tot

    def tw_dir(t):
        L = single_pub(t)
        return 2 * Aplus(L * 12) / L

    def pair_pub(u, v):
        return 4 / 7 - u - v

    def tw_pairf(u, v):
        L = 4 / 7 - u - v
        return 2 * Aminus(L * 12) / L / (u * v)

    cal = [("Li--Liu (6.9)  12 e^-g f(48/7)", 2 * float(Aminus((4 / 7) * 12)) / (4 / 7), 6.73680),
           ("Li--Liu (6.19) single marks to x^(1/3)", seg_int(lambda t: tw_dir(t) / t, 1 / 12, 1 / 3, [2 / 7, 0.29]), 9.65921),
           ("Li--Liu (6.21) single marks to x^(2/7)", seg_int(lambda t: tw_dir(t) / t, 1 / 12, 2 / 7, []), 8.37847),
           ("Li--Liu (6.23) pairs in [1/12,1/7]^2", dbl(tw_pairf, 1 / 12, 1 / 7, lambda u: u, lambda u: 1 / 7), 0.96223),
           ("Li--Liu (6.33) switched, level (2+v)/4",
            2 * dbl(lambda u, v: 1 / (u * v * (1 - u - v) * ((2 + v) / 4)), 2 / 7, 1 / 3, lambda u: u,
                    lambda u: (1 - u) / 2), 0.16037)]
    for nm, mine, theirs in cal:
        say("  %-46s %9.5f   printed %9.5f   diff %+.1e" % (nm, mine, theirs, mine - theirs))
    OUT["calibration"] = [{"name": a, "computed": b, "printed": c} for a, b, c in cal]

    # classical three-term weight at level 1/2 (Halberstam: 0.3445 = 0.689/2)
    e3, M3 = make_edges(0.1, 0.03, upper=(0.5, 1.0))
    m = twin_model(0.1, 0.03, "BV", e3, M3)
    c3 = m.value_fixed(np.full(m.M, 0.5), np.zeros(len(m.pairs)))
    say("  level 1/2, alpha0 = 1/10, phi = 1/2 below x^(1/3): %.4f   (Halberstam 0.3445; Goldbach form 0.689)" % c3)
    cbv = m.solve()[0]
    say("  level 1/2, alpha0 = 1/10, programme:               %.4f" % cbv)
    OUT["three_term_bv"] = c3
    OUT["lp_bv_010"] = cbv

    say("")
    say("=" * 86)
    say("B. Twin primes: programme with the published levels (PUB) and with the Maynard--Lichtman")
    say("   single-mark levels (ML, conditional)")
    say("=" * 86)
    OUT["scan"] = {"PUB": [], "ML": []}
    best = {}
    keep = {}
    for prof in ("PUB", "ML"):
        for a0 in (1 / 10, 1 / 11, 1 / 12, 1 / 13):
            t0 = time.time()
            m = twin_model(a0, 0.02, prof)
            c1, phi, psi = m.solve()
            c0 = m.solve(pairs_on=False)[0]
            tot = 1.0 + m.mass2 + m.mass3
            ref = float(wbuch(1 / a0)) / a0
            say("  %-3s alpha0 = 1/%-4.1f bands %2d  patterns %6d  mass check %.4f / %.4f   C = %.5f   (no pairs %.5f)  %.1fs"
                % (prof, 1 / a0, m.M, len(m.pats), tot, ref, c1, c0, time.time() - t0))
            OUT["scan"][prof].append({"alpha0": a0, "C": c1, "C_nopairs": c0, "n_patterns": len(m.pats)})
            if prof not in best or c1 > best[prof][0]:
                best[prof] = (c1, a0)
                keep[prof] = (m, phi, psi)
    OUT["optimum"] = {}
    for prof in ("PUB", "ML"):
        m, phi, psi = keep[prof]
        root, mk, pr, sw, Wp = m.terms(phi, psi)
        say("")
        say("  [%s] optimum at alpha0 = 1/%.1f:  C = %.5f = root %.4f - marks %.4f + pairs %.4f - switched %.4f"
            % (prof, 1 / m.a0, best[prof][0], root, mk, pr, sw))
        say("       switched prices K_P: min %.4f, mass-weighted mean over W>0: %.4f (level 1/2 would be 4, level 4/7: 3.5)"
            % (m.K.min(), float(np.sum(m.pricev * np.maximum(Wp, 0)) / max(np.sum(m.mu * np.maximum(Wp, 0)), 1e-300))))
        for i in range(m.M):
            say("       [%.4f, %.4f)  phi = %.4f   U = %.4f" % (m.edges[i], m.edges[i + 1], phi[i], m.U[i]))
        say("       pair marks: " + ", ".join("psi[%d,%d]=%.3f" % (a, b, x) for (a, b), x in zip(m.pairs, psi) if x > 1e-9))
        OUT["optimum"][prof] = {"alpha0": m.a0, "C": best[prof][0], "edges": m.edges, "M": m.M,
                                "phi": phi.tolist(), "U": m.U.tolist(),
                                "psi": {"%d,%d" % pr_: float(x) for pr_, x in zip(m.pairs, psi) if x > 1e-9},
                                "terms": [root, mk, pr, sw]}
    # ceilings of the method: every switched pattern at the largest level 3/5 of theta(nu)
    OUT["ceiling"] = {}
    e12, M12 = make_edges(1 / 12, 0.02)
    say("")
    for prof, single in (("PUB", single_pub), ("ML", single_ml(1 / 12))):
        for nm, Kc in (("3/5", 10 / 3), ("4/7", 3.5), ("1/2", 4.0)):
            mc = Model(e12, M12, 2.0, 4 / 7, single, lambda u, v: 4 / 7 - u - v, lambda cn, Kc=Kc: Kc,
                       pair_ok=pair_box_ok)
            cc = mc.solve()[0]
            say("  [%s] alpha0 = 1/12, every switched pattern at level %s (K = %.4f):  C = %.5f" % (prof, nm, Kc, cc))
            OUT["ceiling"]["%s_%s" % (prof, nm)] = cc

    say("")
    say("=" * 86)
    say("C. The explicit weight W_tw of verify_twin_enclosure.py (floating point)")
    say("=" * 86)
    edges, M, phi, psid = explicit_twin()
    OUT["explicit"] = {}
    for prof in ("PUB", "ML"):
        m = twin_model(edges[0], None, prof, edges, M)
        psi = m.psi_vector(psid)
        root, mk, pr, sw, Wp = m.terms(phi, psi)
        copt = m.solve()[0]
        say("  [%s] Lambda(W_tw) = %.5f = root %.4f - marks %.4f + pairs %.4f - switched %.4f ;  programme on these bands: %.5f"
            % (prof, root - mk + pr - sw, root, mk, pr, sw, copt))
        OUT["explicit"][prof] = {"Lambda": root - mk + pr - sw, "terms": [root, mk, pr, sw], "lp_same_bands": copt,
                                 "edges": edges, "phi": phi.tolist()}

    say("")
    say("=" * 86)
    say("D. p in (x, x + x^theta], p + 2 = P_2: programme at level theta - 1/2 (units (C_2/2) x^theta/log^2 x)")
    say("=" * 86)
    say("  Admissible weights only: W_P <= 0 is a constraint for every realisable pattern (sigma^- <= 1 < sigma^+,")
    say("  rank >= 3) whose largest band begins at or below c_sw = (5 - 5 theta)/2; these patterns are enumerated")
    say("  in exact rational arithmetic.  Grid A: alpha0 = lambda/6.5, marked bands of width 1/50 up to lambda - 1/50.")
    say("  Grid B: grid A with one more band edge at c_sw + 1/2000.  'rows' = number of these constraints,")
    say("  'res' = largest value of W_P over them at the computed optimum.  Floating point; two grids, not a")
    say("  supremum over all grids.")
    OUT["short"] = []
    for th in (Fr(972, 1000), Fr(970, 1000), Fr(969, 1000), Fr(9685, 10000), Fr(968, 1000), Fr(965, 1000)):
        t0 = time.time()
        line = "  theta = %.4f  lambda = %.4f  K = %.4f  c_sw = %.5f" % (float(th), float(th) - 0.5, 4 / (float(th) - 0.5),
                                                                  float((5 - 5 * th) / 2))
        for grid, cut in (("A", False), ("B", True)):
            m = short_model(th, cut)
            c1 = m.solve()[0]
            line += " | %s: %2d bands, patterns %6d, rows %d, res %+.1e, C_short = %+.4f" \
                    % (grid, m.M, len(m.pats), len(m.hard), m.hard_residual, c1)
            OUT["short"].append({"theta": float(th), "grid": grid, "C": c1, "n_patterns": len(m.pats),
                                 "n_marked_bands": m.M, "constraints": [list(c[:m.M]) for c in m.hard],
                                 "max_constraint_value": m.hard_residual,
                                 "edges": [str(e) for e in m.exact_edges]})
        say(line + "   %.1fs" % (time.time() - t0))

    say("")
    say("literature (twin constant): 1.05 Wu 2004... see the paper; published 1.104 (Wu), 1.123, 1.13 (Cai); preprint 1.2759 (R. Li)")
    say("total time %.1fs" % (time.time() - T0))
    OUT["seconds"] = time.time() - T0
    with open(os.path.join(HERE, "twin_chen_lp.json"), "w", encoding="utf-8") as fh:
        json.dump(OUT, fh, indent=1)
    with open(os.path.join(HERE, "twin_chen_lp.log"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(LOG) + "\n")
