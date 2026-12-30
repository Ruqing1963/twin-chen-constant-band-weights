# -*- coding: utf-8 -*-
"""
verify_twin_enclosure_exact.py -- Paper 14: the three functionals of Proposition 5.1 once more,
in exact integer arithmetic.

Standard library only.  No floating point enters any bound: every number is an integer (fixed
point) or a Fraction, and every elementary step is rounded in the safe direction.  The program
imports nothing from twin_chen_lp.py or verify_twin_enclosure.py.  It reads the weight data (band
edges and coefficients of W_tw and of W*) from the text of verify_twin_enclosure.py, so that the
two enclosure programs work on the same weights; nothing else is taken from that file.

For the functionals

   Lambda = kappa A_-(lam0/a0)/lam0 - sum_i phi_i U_i + sum psi_ij P_ij - sum_{|P|>=3} K_P mu_P [W_P]_+ ,
   U_i  = int_band kappa A_+(max(L(t)/a0,1))/L(t) dt/t ,
   P_ij = int int kappa A_-((lam0 - u - v)/a0)/(lam0 - u - v) du dv/(uv)   (u < v if i = j),

 TWIN-PUB   kappa = 2, weight W_tw, lam0 = 4/7, L(t) = 4/7 - t | 2 - 6t | 11/20 - t,
            K_P = 2/theta_P (sub-product rule, level function of Wu 2004, Lemma 2.5);
 TWIN-ML    the same with L(t) replaced by max(L(t), thetaL(t) - t)   (CONDITIONAL on Hypothesis L);
 SHORT      kappa = 4, weight W* of Paper 13, theta = 0.969, lam0 = theta - 1/2, L(t) = lam0 - t,
            K_P = 4/lam0, the integrand of P_ij extended by 0 where lam0 - u - v <= 2 a0,

it prints an enclosure [lower, upper] of every term and of Lambda.

How each term is bounded.
  * A_+, A_- : monotone step enclosures of A_-'(s) = A_+(s-1)/(s-1) (s > 2), A_+'(s) = A_-(s-1)/(s-1)
    (s > 3), A_+ = 1 on [1,3], A_- = 0 on [0,2], on the mesh 1/N1.  Both functions are
    non-decreasing; the weight du/u of the cell [j, j+1]/N1 is enclosed by
            2/(2j+1) <= log((j+1)/j) <= 1/sqrt(j(j+1)).
    Only this monotonicity is used when a table is read: A(s) lies between the lower table at
    floor(s N1) and the upper table at ceil(s N1).
  * single marks: cells [c, c+1]/NT; L is decreasing on every cell (the break points of the level
    functions are cell end points); kappa A_+(L/a0)/L <= kappa A_+^up(L_left/a0)/L_right and
    >= kappa A_+^lo(L_right/a0)/L_left; the measure dt/t of the cell is enclosed as above.
  * pair marks: the integrand depends on u + v only.  With cells [a, a+1]/NN and [b, b+1]/NN and
    J = a + b the sum u + v lies in [J, J+2]/NN; the measures of the cell pairs with a given J are
    an exact integer convolution of the two bands (Kronecker substitution: one multiplication of
    long integers), rescaled with directed rounding.  On such a pair, with l = lam0 NN,
            kappa A_-^lo((l - J - 2)/(a0 NN)) NN/(l - J) <= integrand <= kappa A_-^up((l - J)/(a0 NN)) NN/(l - J - 2).
    For i = j the region u < v is half of the box (the integrand is symmetric).
  * pattern masses mu_P = (1/prod n_i!) int_{t_j in the bands, sum t_j = 1} dt_1...dt_{k-1}/(t_1...t_k):
    all variables but one of the largest band on cells of width 1/NN (convolutions as above); with
    J the sum of their cell indices, the eliminated variable t_k lies in [NN - J - (k-1), NN - J]/NN.
    Upper bound: every J for which this interval meets the interior of the band of t_k is counted,
    with 1/t_k <= NN/max(NN - J - (k-1), lower end of the band).  Lower bound: only the J for which
    the interval lies in the band, with 1/t_k >= NN/(NN - J).  A variable that is not eliminated is
    at most 1 - 2 a0 (the rank is at least 3).
  * theta_P, the conditions (1.2) on the pair marks and the admissibility of W*: exact rationals.
What is NOT checked here: the sieve inequalities (Theorems 1.2 and 4.1 of the paper) and the
level data themselves.

Usage:  python verify_twin_enclosure_exact.py [--quick | m1 mf mm3 mm  m1 mf mm3 mm]
The eight integers are the numbers of cells per band unit (1/8400 for W_tw, then 1/2000 for W*):
m1 single marks, mf pair marks, mm3 pattern masses of rank 3, mm pattern masses of rank >= 4;
default 200 96 96 12  1000 384 192 24, with --quick 8 4 4 2  40 8 4 2.
Single thread.  Output: verify_twin_enclosure_exact[_quick | _<the eight integers>].log / .json
"""
import sys, os, json, time, ast
from array import array
from math import isqrt, comb, factorial, gcd
from fractions import Fraction as Fr
from itertools import product as iproduct

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
LOG = []


def say(*a):
    s = " ".join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


PA = 60                       # fixed point of the sieve functions and of the factor 1/t_k
ONE = 1 << PA
N1 = 200000                   # mesh of the delay equations
SMAX = 7
PM = 64                       # fixed point of the measures
CS = 64                       # fixed point of the coefficients K_P W_P / prod n_i!
QUICK = "--quick" in sys.argv
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]


def dec_dn(fr, d=6):          # exact rational -> decimal string, rounded down
    n = (fr.numerator * 10 ** d) // fr.denominator
    return ("-" if n < 0 else "") + "%d.%0*d" % (abs(n) // 10 ** d, d, abs(n) % 10 ** d)


def dec_up(fr, d=6):          # exact rational -> decimal string, rounded up
    n = -((-fr.numerator * 10 ** d) // fr.denominator)
    return ("-" if n < 0 else "") + "%d.%0*d" % (abs(n) // 10 ** d, d, abs(n) % 10 ** d)


def logcell_up(j, P):
    """an integer >= 2^P log((j+1)/j):  log(1+x) <= x/sqrt(1+x) with x = 1/j."""
    r = isqrt((j * (j + 1)) << 80)             # r <= 2^40 sqrt(j(j+1))
    return -((-(1 << (P + 40))) // r)


def logcell_dn(j, P):
    """an integer <= 2^P log((j+1)/j):  log((j+1)/j) = 2 artanh(1/(2j+1)) >= 2/(2j+1)."""
    return (1 << (P + 1)) // (2 * j + 1)


# ------------------------------------------------------------------ weight data (read, not imported)
def weight_data():
    path = os.path.join(HERE, "verify_twin_enclosure.py")
    with open(path, encoding="utf-8") as fh:
        src = fh.read()
    want = {"TW_UNIT", "TW_EDGE", "TW_M", "_NB", "TW_PHI", "_ROWS", "TW_PSI",
            "SH_UNIT", "SH_EDGE", "SH_M", "SH_PHI", "_Q4", "_Q8", "SH_PSI", "SH_THETA"}
    ns = {"Fr": Fr, "len": len, "enumerate": enumerate, "__builtins__": {}}
    for node in ast.parse(src).body:
        if isinstance(node, ast.Assign):
            names = {s.id for t in node.targets for s in ast.walk(t) if isinstance(s, ast.Name)}
            if names and names <= want:
                exec(compile(ast.Module(body=[node], type_ignores=[]), path, "exec"), ns)
    assert want <= set(ns), sorted(want - set(ns))
    return ns


# ------------------------------------------------------------------ sieve functions
class Sieve:
    """tables of A_+ and A_- at the points i/N1, scale 2^PA, lower (L) and upper (U)."""

    def __init__(self):
        n = SMAX * N1 + 1
        self.top = SMAX * N1
        ApL = array("q", [ONE]) * n
        ApU = array("q", [ONE]) * n
        AmL = array("q", [0]) * n
        AmU = array("q", [0]) * n
        for i in range(2 * N1, SMAX * N1):
            j = i - N1                               # u = s - 1 runs over the cell [j, j+1]/N1
            lu = logcell_up(j, PA)
            ld = logcell_dn(j, PA)
            AmL[i + 1] = AmL[i] + ((ApL[j] * ld) >> PA)
            AmU[i + 1] = AmU[i] - ((-ApU[j + 1] * lu) >> PA)
            if i >= 3 * N1:
                ApL[i + 1] = ApL[i] + ((AmL[j] * ld) >> PA)
                ApU[i + 1] = ApU[i] - ((-AmU[j + 1] * lu) >> PA)
        self.ApL, self.ApU, self.AmL, self.AmU = ApL, ApU, AmL, AmU

    # s = num/den with den > 0 ; the results are integers of scale 2^PA
    def Am_dn(self, num, den):
        if num <= 0:
            return 0
        return self.AmL[min((num * N1) // den, self.top)]

    def Am_up(self, num, den):
        if num <= 0:
            return 0
        n = -((-num * N1) // den)
        assert n <= self.top
        return self.AmU[n]

    def Ap_dn(self, num, den):                       # A_+(max(s, 1))
        return self.ApL[min(max((num * N1) // den, N1), self.top)]

    def Ap_up(self, num, den):
        n = max(-((-num * N1) // den), N1)
        assert n <= self.top
        return self.ApU[n]


# ------------------------------------------------------------------ measures of sums of cell indices
class Grid:
    """cells [c, c+1]/NN, NN = unit * mult.  prod(prefix, up) is the array, indexed by the sum J of
       the cell indices, of the measure prod dt_j/t_j of the cell tuples of the bands of `prefix`,
       scale 2^PM, rounded up (up) or down, packed in slots of SB bits of one long integer.
       masses=True: the variables are those of a pattern of rank >= 3 other than the eliminated one
       (each is at most 1 - 2 alpha0, and J is at most NN minus the lower end of the last band)."""

    def __init__(self, unit, edges, mult, masses):
        self.NN = unit * mult
        self.mult = mult
        self.masses = masses
        self.SBb = (2 * PM + 40 + 7) // 8
        self.SB = 8 * self.SBb
        self.lo = [e * mult for e in edges[:-1]]
        self.hi = [e * mult for e in edges[1:]]
        self.cap = self.NN - 2 * self.lo[0] if masses else self.NN
        self.ker = {}
        self.memo = {}
        self._c = {}
        self.nprod = 0

    def consts(self, L):
        if L not in self._c:
            one = int.from_bytes(((1).to_bytes(self.SBb, "little")) * L, "little")
            low = one * ((1 << PM) - 1)
            full = (1 << (L * self.SB)) - 1
            self._c = {L: (low, full ^ low)}         # keep one length only (memory)
        return self._c[L]

    def kernel(self, b, up):
        key = (b, up)
        if key not in self.ker:
            a, e = self.lo[b], min(self.hi[b], self.cap)
            f = logcell_up if up else logcell_dn
            arr = [f(j, PM) for j in range(a, e)]
            packed = int.from_bytes(b"".join(v.to_bytes(self.SBb, "little") for v in arr), "little")
            self.ker[key] = (packed, a, len(arr), max(arr) if arr else 0)
        return self.ker[key]

    def prod(self, prefix, up):
        """(packed, offset, length, bound for the entries); prefix is a non-decreasing tuple of bands."""
        key = (prefix, up)
        if key in self.memo:
            return self.memo[key]
        if len(prefix) == 1:
            res = self.kernel(prefix[0], up)
        else:
            A, offA, lenA, mxA = self.prod(prefix[:-1], up)
            K, offK, lenK, mxK = self.kernel(prefix[-1], up)
            off = offA + offK
            L = lenA + lenK - 1
            if self.masses:
                # the eliminated variable is at least the lower end of the last band of the prefix
                # (bands in non-decreasing order), so only J <= NN - lo[prefix[-1]] can contribute
                L = min(L, self.NN - self.lo[prefix[-1]] - off + 1)
            if lenA <= 0 or lenK <= 0 or L <= 0:
                res = (0, off, 0, 0)
            else:
                bound = min(lenA, lenK) * mxA * mxK
                assert bound < (1 << self.SB) - (1 << PM)      # no carry between the slots
                raw = A * K
                self.nprod += 1
                low, high = self.consts(L)
                raw &= (1 << (L * self.SB)) - 1
                if up:
                    raw = ((raw + low) & high) >> PM
                else:
                    raw = (raw & high) >> PM
                res = (raw, off, L, (bound >> PM) + 1)
        self.memo[key] = res
        return res

    def functional(self, items, up, weight, jlo=None, jhi=None):
        """sum over items (c, prefix), c a positive integer, of c * sum_J prod(prefix)[J] * weight(J),
           J restricted to [jlo, jhi] if given.  Integer of scale 2^PM times the scale of weight."""
        parts = []
        cap = 0
        for c, prefix in items:
            A, off, L, mx = self.prod(prefix, up)
            if L > 0 and c > 0:
                parts.append((c, A, off, L))
                cap += c * mx
        if not parts:
            return 0
        assert cap < (1 << self.SB)                          # no carry between the slots
        base = min(p[2] for p in parts)
        top = max(p[2] + p[3] for p in parts)
        acc = 0
        for c, A, off, L in parts:
            acc += (c * A) << ((off - base) * self.SB)
        raw = acc.to_bytes((top - base) * self.SBb, "little")
        q0 = 0 if jlo is None else max(0, jlo - base)
        q1 = top - base if jhi is None else min(top - base, jhi - base + 1)
        tot = 0
        sb = self.SBb
        for q in range(q0, q1):
            v = int.from_bytes(raw[q * sb:(q + 1) * sb], "little")
            if v:
                w = weight(base + q)
                if w:
                    tot += v * w
        return tot


# ------------------------------------------------------------------ level data
TH_BREAKS = [Fr(1, 15), Fr(1, 10), Fr(3, 14), Fr(1, 4), Fr(2, 7), Fr(2, 5), Fr(1, 2)]


def theta(nu):
    """the level function of Definition 1.1(b)."""
    if nu <= 0 or nu >= Fr(1, 2):
        return Fr(1, 2)
    if nu <= Fr(1, 15):
        return (6 - 5 * nu) / 10
    if nu <= Fr(1, 10):
        return Fr(1, 2) + nu
    if nu <= Fr(3, 14):
        return (5 - 2 * nu) / 8
    if nu <= Fr(1, 4):
        return (3 + 2 * nu) / 6
    if nu <= Fr(2, 7):
        return (2 - nu) / 3
    if nu <= Fr(2, 5):
        return (2 + nu) / 4
    return 1 - nu


def theta_P(cnt, edges, unit):
    """max(1/2, max over proper sub-multisets S of the minimum of theta on I_S)   (Definition 1.1(c))."""
    nz = [i for i in range(len(cnt)) if cnt[i]]
    tlo = sum(cnt[i] * edges[i] for i in nz)
    thi = sum(cnt[i] * edges[i + 1] for i in nz)
    tot = sum(cnt)
    best = Fr(1, 2)
    for sel in iproduct(*[range(cnt[i] + 1) for i in nz]):
        s = sum(sel)
        if s == 0 or s == tot:
            continue
        slo = sum(c * edges[i] for c, i in zip(sel, nz))
        shi = sum(c * edges[i + 1] for c, i in zip(sel, nz))
        a = Fr(max(slo, unit - (thi - shi)), unit)
        b = Fr(min(shi, unit - (tlo - slo)), unit)
        if b < a:
            continue
        v = min(theta(p) for p in [a, b] + [c for c in TH_BREAKS if a < c < b])
        if v > best:
            best = v
    return best


def L_pub(t_left, t):
    """theta_1(t) - t at t, on the piece that contains the cell beginning at t_left."""
    if t_left < Fr(2, 7):
        return Fr(4, 7) - t
    if t_left < Fr(29, 100):
        return 2 - 6 * t
    return Fr(11, 20) - t


def make_L_ml(a0):
    """max(theta_1, theta^*)(t) - t with theta^* of (1.5), on the piece of the cell beginning at t_left."""
    assert a0 <= Fr(1, 12)

    def L(t_left, t):
        base = L_pub(t_left, t)
        if t_left < Fr(1, 5):
            th = (3 - a0) / 5
            if t_left >= Fr(1, 7):
                th = max(th, (1 + t) / 2)
        elif t_left < Fr(2, 7):
            th = (2 - t) / 3
        else:
            return base
        return max(base, th - t)
    return L


def patterns(edges, unit, phi, psi, boundary=False):
    """count vectors of rank >= 3 with sigma^- < 1 < sigma^+ (boundary: sigma^- = 1), with W_P."""
    B = len(edges) - 1
    out = []
    cnt = [0] * B

    def rec(i, smin, smax, k):
        if i == B:
            if k >= 3 and ((smin == unit) if boundary else (smin < unit < smax)):
                w = Fr(1) - sum(phi[a] * cnt[a] for a in range(B) if cnt[a])
                for (a, b), v in psi.items():
                    if cnt[a] and cnt[b]:
                        w += v * (comb(cnt[a], 2) if a == b else cnt[a] * cnt[b])
                out.append((tuple(cnt), w))
            return
        c = 0
        while smin + c * edges[i] < unit + (1 if boundary else 0):
            cnt[i] = c
            rec(i + 1, smin + c * edges[i], smax + c * edges[i + 1], k + c)
            c += 1
        cnt[i] = 0
    rec(0, 0, 0, 0)
    return out


# ------------------------------------------------------------------ the four terms
def term_root(S, unit, edges, kappa, LV):
    """kappa A_-(lam0/a0)/lam0 with lam0 = LV/unit, a0 = edges[0]/unit."""
    return (Fr(kappa * S.Am_dn(LV, edges[0]) * unit, LV * ONE), Fr(kappa * S.Am_up(LV, edges[0]) * unit, LV * ONE))


def term_single(S, unit, edges, M, phi, kappa, L_single, m1):
    NT = unit * m1
    E0 = edges[0]
    up_tot = Fr(0)
    dn_tot = Fr(0)
    for i in range(M):
        if phi[i] == 0:
            continue
        su = sd = 0
        for c in range(edges[i] * m1, edges[i + 1] * m1):
            tl = Fr(c, NT)
            La = L_single(tl, tl)
            Lb = L_single(tl, Fr(c + 1, NT))
            assert La >= Lb > 0
            au = S.Ap_up(La.numerator * unit, La.denominator * E0)          # s = L/a0 = L unit/E0
            ad = S.Ap_dn(Lb.numerator * unit, Lb.denominator * E0)
            su -= (-kappa * au * logcell_up(c, PA) * Lb.denominator) // (Lb.numerator << PA)
            sd += (kappa * ad * logcell_dn(c, PA) * La.denominator) // (La.numerator << PA)
        up_tot += phi[i] * Fr(su, ONE)
        dn_tot += phi[i] * Fr(sd, ONE)
    return (dn_tot, up_tot)


def term_pairs(S, unit, edges, psi, kappa, LV, mf):
    """(lower, upper, upper bound for the integrand kappa A_-(s)/(lam0 - u - v) on the boxes)."""
    G = Grid(unit, edges, mf, masses=False)
    NN = G.NN
    LVg = LV * mf
    a0g = edges[0] * mf
    den = 1
    for v in psi.values():
        den = den * v.denominator // gcd(den, v.denominator)
    items = [((1 if i == j else 2) * (v.numerator * (den // v.denominator)), (i, j)) for (i, j), v in psi.items()]
    seen = [0]

    def w_dn(J):
        lmin, lmax = LVg - J - 2, LVg - J
        if lmin <= 0:
            return 0
        return (kappa * S.Am_dn(lmin, a0g) * NN) // lmax

    def w_up(J):
        lmin, lmax = LVg - J - 2, LVg - J
        a = S.Am_up(lmax, a0g)
        if a == 0:
            return 0
        assert lmin > 0
        w = -((-kappa * a * NN) // lmin)
        if w > seen[0]:
            seen[0] = w
        return w
    dn = G.functional(items, False, w_dn)
    up = G.functional(items, True, w_up)
    sc = (2 * den) << (PM + PA)
    return (Fr(dn, sc), Fr(up, sc)), Fr(seen[0], ONE)


def term_switched(unit, edges, pos, K_of, mm3, mm, t0):
    """(lower, upper) of sum_P K_P W_P mu_P over the patterns of `pos` (W_P > 0), and the same by rank.
       Patterns of rank 3 on cells 1/(unit mm3), the others on cells 1/(unit mm)."""
    B = len(edges) - 1
    groups = {}
    for cnt, w in pos:
        seq = []
        for b in range(B):
            seq += [b] * cnt[b]
        mult = 1
        for c in cnt:
            mult *= factorial(c)
        cf = K_of(cnt) * w / mult
        cu = -((-cf.numerator << CS) // cf.denominator)
        cd = (cf.numerator << CS) // cf.denominator
        g = groups.setdefault((seq[-1], len(seq)), ([], []))
        g[0].append((cu, tuple(seq[:-1])))
        g[1].append((cd, tuple(seq[:-1])))
    by_rank = {}
    sc = 1 << (PM + PA + CS)
    for rank3 in (True, False):
        G = Grid(unit, edges, mm3 if rank3 else mm, masses=True)
        NN = G.NN
        for upper in (True, False):
            for (last, k), (iu, idn) in sorted(groups.items()):
                if (k == 3) != rank3:
                    continue
                lo, hi = G.lo[last], G.hi[last]
                d = k - 1

                def w_up(J, lo=lo, hi=hi, d=d):
                    if NN - J > lo and NN - J - d < hi:
                        return -((-NN << PA) // max(NN - J - d, lo))
                    return 0

                def w_dn(J, lo=lo, hi=hi, d=d):
                    if NN - J - d >= lo and NN - J <= hi:
                        return (NN << PA) // (NN - J)
                    return 0
                e = by_rank.setdefault(k, [Fr(0), Fr(0)])
                if upper:
                    e[1] += Fr(G.functional(iu, True, w_up, NN - hi - d, NN - lo), sc)
                else:
                    e[0] += Fr(G.functional(idn, False, w_dn, NN - hi, NN - lo - d), sc)
            say("   switched term, rank %s, %s bounds: %d multiplications of long integers on this grid   (%.1fs)"
                % ("3" if rank3 else ">= 4", "upper" if upper else "lower", G.nprod, time.time() - t0))
            G.memo.clear()
        del G
    return (sum(v[0] for v in by_rank.values()), sum(v[1] for v in by_rank.values())), by_rank


def report(name, title, R, meshes, by_rank=None):
    say("")
    say("=" * 100)
    say("[%s] %s" % (name, title))
    say("=" * 100)
    say("  root          in [%s, %s]" % (dec_dn(R["root"][0]), dec_up(R["root"][1])))
    say("  single marks  in [%s, %s]   (cells 1/%d)" % (dec_dn(R["single"][0]), dec_up(R["single"][1]), meshes[0]))
    say("  pair marks    in [%s, %s]   (cells 1/%d)" % (dec_dn(R["pairs"][0]), dec_up(R["pairs"][1]), meshes[1]))
    say("  switched term in [%s, %s]   (cells 1/%d for three prime factors, 1/%d for more)"
        % (dec_dn(R["switched"][0]), dec_up(R["switched"][1]), meshes[2], meshes[3]))
    if by_rank:
        say("     by number of prime factors [lower, upper]: "
            + ", ".join("%d: [%s, %s]" % (k, dec_dn(by_rank[k][0]), dec_up(by_rank[k][1])) for k in sorted(by_rank)))
    lo = R["root"][0] - R["single"][1] + R["pairs"][0] - R["switched"][1]
    hi = R["root"][1] - R["single"][0] + R["pairs"][1] - R["switched"][0]
    R["Lambda"] = (lo, hi)
    say("  Lambda        in [%s, %s]   (lower ends rounded down, upper ends rounded up, 6 decimals)" % (dec_dn(lo), dec_up(hi)))


if __name__ == "__main__":
    D = weight_data()
    TW_UNIT, TW_EDGE, TW_M, TW_PHI, TW_PSI = D["TW_UNIT"], D["TW_EDGE"], D["TW_M"], D["TW_PHI"], D["TW_PSI"]
    SH_UNIT, SH_EDGE, SH_M, SH_PHI, SH_PSI, SH_THETA = (D["SH_UNIT"], D["SH_EDGE"], D["SH_M"], D["SH_PHI"],
                                                        D["SH_PSI"], D["SH_THETA"])
    # cells per band unit: m1 single marks, mf pair marks, mm3 masses of rank 3, mm masses of rank >= 4
    MESH_TW = dict(m1=200, mf=96, mm3=96, mm=12)
    MESH_SH = dict(m1=1000, mf=384, mm3=192, mm=24)
    SUF = ""
    if QUICK:
        MESH_TW = dict(m1=8, mf=4, mm3=4, mm=2)
        MESH_SH = dict(m1=40, mf=8, mm3=4, mm=2)
        SUF = "_quick"
    elif ARGS:
        v = [int(x) for x in ARGS]
        assert len(v) == 8, "eight integers: m1 mf mm3 mm for W_tw, then for W*"
        MESH_TW = dict(m1=v[0], mf=v[1], mm3=v[2], mm=v[3])
        MESH_SH = dict(m1=v[4], mf=v[5], mm3=v[6], mm=v[7])
        SUF = "_" + "_".join(ARGS)
    say("exact integer arithmetic; sieve functions on the mesh 1/%d, fixed point 2^-%d; measures 2^-%d" % (N1, PA, PM))
    S = Sieve()
    say("A_-(4) in [%s, %s] (log 3 = 1.0986122886...), A_-(48/7) in [%s, %s], A_+(6) in [%s, %s]   (%.1fs)"
        % (dec_dn(Fr(S.Am_dn(4, 1), ONE), 9), dec_up(Fr(S.Am_up(4, 1), ONE), 9),
           dec_dn(Fr(S.Am_dn(48, 7), ONE), 9), dec_up(Fr(S.Am_up(48, 7), ONE), 9),
           dec_dn(Fr(S.Ap_dn(6, 1), ONE), 9), dec_up(Fr(S.Ap_up(6, 1), ONE), 9), time.time() - T0))
    OUT = {"arithmetic": "exact integers and fractions; no floating point in any bound",
           "mesh_sieve": N1, "cells_per_unit_twin": MESH_TW, "cells_per_unit_short": MESH_SH, "results": {}}
    RES = {}

    # ============================================================== twin primes
    say("")
    say("W_tw: alpha0 = %s; band edges /%d = %s; %d marked bands" % (Fr(TW_EDGE[0], TW_UNIT), TW_UNIT, TW_EDGE, TW_M))
    say("      phi = %s" % [str(x) for x in TW_PHI[:TW_M]])
    say("      psi = %s" % {k: str(v) for k, v in sorted(TW_PSI.items())})
    # conditions on the weight (exact): bands, single marks below x^(1/3), pair marks (1.2)
    assert all(a < b for a, b in zip(TW_EDGE, TW_EDGE[1:])) and TW_EDGE[-1] == TW_UNIT
    assert Fr(TW_EDGE[TW_M], TW_UNIT) == Fr(1, 3) and Fr(TW_EDGE[0], TW_UNIT) == Fr(1, 12)
    assert all(x >= 0 for x in TW_PHI) and all(x == 0 for x in TW_PHI[TW_M:]) and all(v > 0 for v in TW_PSI.values())
    for (i, j) in TW_PSI:
        assert i <= j < TW_M
        assert 2 * Fr(TW_EDGE[j + 1], TW_UNIT) <= Fr(4, 7) and Fr(TW_EDGE[j + 1] + 2 * TW_EDGE[i + 1], TW_UNIT) <= Fr(4, 7)
    for brk in (Fr(1, 7), Fr(1, 6), Fr(1, 5), Fr(2, 7), Fr(29, 100)):
        assert (brk * TW_UNIT).denominator == 1          # break points of the level functions are cell end points
    for brk in (Fr(1, 7), Fr(1, 5), Fr(2, 7)):
        assert brk * TW_UNIT in TW_EDGE
    say("      conditions on the bands and on the single and pair marks (1.2): checked (exact)")
    pats = patterns(TW_EDGE, TW_UNIT, TW_PHI, TW_PSI)
    pos = [(c, w) for c, w in pats if w > 0]
    say("patterns of rank >= 3 with sigma^- < 1 < sigma^+: %d ; with W_tw > 0: %d ; max W_tw = %s ; max rank with W_tw > 0: %d"
        % (len(pats), len(pos), max(w for _, w in pos), max(sum(c) for c, _ in pos)))
    THP = {c: theta_P(c, TW_EDGE, TW_UNIT) for c, _ in pos}
    say("levels theta_P of the patterns with W_tw > 0: min %s, max %s   (%.1fs)"
        % (min(THP.values()), max(THP.values()), time.time() - T0))
    a0tw = Fr(TW_EDGE[0], TW_UNIT)
    LVtw = 4 * TW_UNIT // 7
    assert 7 * LVtw == 4 * TW_UNIT
    t0 = time.time()
    R = {"root": term_root(S, TW_UNIT, TW_EDGE, 2, LVtw)}
    R["single"] = term_single(S, TW_UNIT, TW_EDGE, TW_M, TW_PHI, 2, L_pub, MESH_TW["m1"])
    say("twin: root and single marks done   (%.1fs)" % (time.time() - t0))
    R["pairs"], dmax = term_pairs(S, TW_UNIT, TW_EDGE, TW_PSI, 2, LVtw, MESH_TW["mf"])
    say("twin: pair marks done   (%.1fs)" % (time.time() - t0))
    R["switched"], by_rank = term_switched(TW_UNIT, TW_EDGE, pos, lambda cnt: 2 / THP[cnt], MESH_TW["mm3"], MESH_TW["mm"], t0)
    meshes_tw = (TW_UNIT * MESH_TW["m1"], TW_UNIT * MESH_TW["mf"], TW_UNIT * MESH_TW["mm3"], TW_UNIT * MESH_TW["mm"])
    report("TWIN-PUB", "published levels, units C_2 x/log^2 x", R, meshes_tw, by_rank)
    RES["TWIN-PUB"] = R
    # the integrand of P_ij on the boxes of the pair marks (proof of (3.7))
    smax = max(Fr(LVtw - TW_EDGE[i] - TW_EDGE[j], TW_EDGE[0]) for (i, j) in TW_PSI)
    ilo, ihi = S.Am_dn(smax.numerator, smax.denominator), S.Am_up(smax.numerator, smax.denominator)
    EGM = Fr(5614594835, 10 ** 10)                       # e^-gamma = 0.56145948356... (quoted; used in the next lines only)
    say("  the integrand of P_ij on the boxes of the pair marks:")
    say("     the largest argument of A_- is s = %s, where A_-(s) lies in [%s, %s]: A_- <= 1 is false on the boxes"
        % (smax, dec_dn(Fr(ilo, ONE)), dec_up(Fr(ihi, ONE))))
    say("     2 A_-(s)/(4/7 - u - v) <= %s on the boxes ; the bound used in the proof is e^-gamma/alpha0 = %s..."
        % (dec_up(dmax), dec_dn(EGM / a0tw)))
    assert ilo > ONE and dmax < EGM / a0tw
    # TWIN-ML differs from TWIN-PUB in the single marks only
    R2 = {"root": R["root"], "pairs": R["pairs"], "switched": R["switched"]}
    R2["single"] = term_single(S, TW_UNIT, TW_EDGE, TW_M, TW_PHI, 2, make_L_ml(a0tw), MESH_TW["m1"])
    report("TWIN-ML", "CONDITIONAL on Hypothesis L (Maynard--Lichtman single-mark levels); the other three terms as in TWIN-PUB",
           R2, meshes_tw)
    RES["TWIN-ML"] = R2

    # ============================================================== short intervals
    lam = SH_THETA - Fr(1, 2)
    csw = (5 - 5 * SH_THETA) / 2
    say("")
    say("W* (Paper 13): alpha0 = %s; band edges /%d = %s; theta = %s, lambda = %s, c_sw = %s"
        % (Fr(SH_EDGE[0], SH_UNIT), SH_UNIT, SH_EDGE, SH_THETA, lam, csw))
    NBs = len(SH_EDGE) - 1
    assert all(a < b for a, b in zip(SH_EDGE, SH_EDGE[1:])) and SH_EDGE[-1] == SH_UNIT and SH_M == NBs - 1
    assert Fr(SH_EDGE[0], SH_UNIT) < Fr(1, 4) and Fr(SH_EDGE[SH_M], SH_UNIT) < lam
    assert all(x >= 0 for x in SH_PHI) and all(x == 0 for x in SH_PHI[SH_M:]) and all(v > 0 for v in SH_PSI.values())
    for (i, j) in SH_PSI:
        assert i <= j < SH_M and Fr(SH_EDGE[i + 1] + SH_EDGE[j + 1], SH_UNIT) <= Fr(1, 2)
    top_edge = lambda c: Fr(SH_EDGE[max(i for i in range(NBs) if c[i])], SH_UNIT)
    pats_s = patterns(SH_EDGE, SH_UNIT, SH_PHI, SH_PSI)
    bnd = patterns(SH_EDGE, SH_UNIT, SH_PHI, SH_PSI, boundary=True)
    inad = [(c, w) for c, w in pats_s + bnd if not top_edge(c) > csw]
    say("realisable patterns of rank >= 3: %d with sigma^- < 1 < sigma^+ and %d boundary patterns (sigma^- = 1)"
        % (len(pats_s), len(bnd)))
    say("   not admissible (largest band beginning at or below c_sw): %s" % ["%s  W* = %s" % (c, w) for c, w in inad])
    assert all(w <= 0 for _, w in inad), "W* is not admissible"
    e_adm = min(top_edge(c) for c, _ in pats_s + bnd if top_edge(c) > csw)
    assert 1 - e_adm < (5 * SH_THETA - 3) / 2
    say("   W* is admissible; for every admissible pattern 1 - e <= %s < (5 theta - 3)/2 = %s ; boundary patterns with W* > 0: %d"
        % (1 - e_adm, (5 * SH_THETA - 3) / 2, sum(1 for _, w in bnd if w > 0)))
    pos_s = [(c, w) for c, w in pats_s if w > 0]
    say("   patterns with W* > 0: %d ; max rank %d" % (len(pos_s), max(sum(c) for c, _ in pos_s)))
    LVsh = lam * SH_UNIT
    assert LVsh.denominator == 1
    LVsh = LVsh.numerator
    t0 = time.time()
    R3 = {"root": term_root(S, SH_UNIT, SH_EDGE, 4, LVsh)}
    R3["single"] = term_single(S, SH_UNIT, SH_EDGE, SH_M, SH_PHI, 4, lambda tl, t: lam - t, MESH_SH["m1"])
    say("short: root and single marks done   (%.1fs)" % (time.time() - t0))
    R3["pairs"], _ = term_pairs(S, SH_UNIT, SH_EDGE, SH_PSI, 4, LVsh, MESH_SH["mf"])
    say("short: pair marks done   (%.1fs)" % (time.time() - t0))
    R3["switched"], by_rank_s = term_switched(SH_UNIT, SH_EDGE, pos_s, lambda cnt: 4 / lam, MESH_SH["mm3"], MESH_SH["mm"], t0)
    report("SHORT", "theta = 0.969, units (C_2/2) x^theta/log^2 x", R3,
           (SH_UNIT * MESH_SH["m1"], SH_UNIT * MESH_SH["mf"], SH_UNIT * MESH_SH["mm3"], SH_UNIT * MESH_SH["mm"]), by_rank_s)
    RES["SHORT"] = R3

    say("")
    say("SUMMARY (exact integer arithmetic)")
    say("  twin constant, published levels :  Lambda(W_tw) >= %s" % dec_dn(RES["TWIN-PUB"]["Lambda"][0]))
    say("  twin constant, Hypothesis L     :  Lambda(W_tw) >= %s   (conditional)" % dec_dn(RES["TWIN-ML"]["Lambda"][0]))
    say("  short intervals, theta = 0.969  :  Lambda(W*)   >= %s" % dec_dn(RES["SHORT"]["Lambda"][0]))
    m = RES["TWIN-PUB"]["Lambda"][0] - Fr(1133, 1000)
    say("  Theorem 1.3:  Lambda(W_tw) - 1.133 >= %s" % dec_dn(m))
    ms = RES["SHORT"]["Lambda"][0] - Fr(18, 1000)
    say("  Theorem 1.4:  Lambda(W*) - 0.018 >= %s   (the constant 0.009 needs Lambda(W*) - epsilon >= 0.018)" % dec_dn(ms))
    say("time %.1fs" % (time.time() - T0))
    for k, Rk in RES.items():
        OUT["results"][k] = {t: [dec_dn(v[0], 12), dec_up(v[1], 12)] for t, v in Rk.items()}
    OUT["results"]["TWIN-PUB"]["n_patterns"] = len(pats)
    OUT["results"]["TWIN-PUB"]["n_positive"] = len(pos)
    OUT["results"]["TWIN-PUB"]["pair_integrand_max"] = dec_up(dmax, 12)
    OUT["results"]["TWIN-PUB"]["switched_by_rank"] = {str(k): [dec_dn(v[0], 12), dec_up(v[1], 12)] for k, v in sorted(by_rank.items())}
    OUT["results"]["SHORT"]["n_patterns"] = len(pats_s)
    OUT["results"]["SHORT"]["n_positive"] = len(pos_s)
    OUT["results"]["SHORT"]["n_boundary"] = len(bnd)
    OUT["results"]["SHORT"]["switched_by_rank"] = {str(k): [dec_dn(v[0], 12), dec_up(v[1], 12)] for k, v in sorted(by_rank_s.items())}
    OUT["seconds"] = time.time() - T0
    with open(os.path.join(HERE, "verify_twin_enclosure_exact%s.json" % SUF), "w", encoding="utf-8") as fh:
        json.dump(OUT, fh, indent=1)
    with open(os.path.join(HERE, "verify_twin_enclosure_exact%s.log" % SUF), "w", encoding="utf-8") as fh:
        fh.write("\n".join(LOG) + "\n")
