#!/usr/bin/env python3
"""Second check: carries out the construction in the proof of the theorem with exact polynomials.

It shares no code with verify.py. A polynomial in the multiplicities a_1, ..., a_d is a dictionary that maps
exponent tuples to fractions. For d letters and all r, s up to a bound the program

  - builds the polynomials u_i, h and f_i of the paper: it divides by N = a_1 + ... + a_d, where the remainder
    has to be 0, and inverts the operator (Th)(a) = N h(a) - sum_j a_j h(a - e_j),
  - tests the identities (i), (ii), (iii) of Proposition 3.2, the bound 3(r+s)/2 for the degrees, and the recursion for
    the terms of highest degree,
  - tests that the coefficients of h do not change when letters are left out (Proposition 1.2),
  - compares the values with moments that are computed from the joint distribution of the inversion number and
    the major index, for much longer words than verify.py can list.

With the argument show it also prints the polynomials, among them those of Table 2.
Python 3, no packages. The last line is CONFIRMED, or the program stops with an error.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial
import sys


# ---------------------------------------------------------------- polynomials

def clean(p):
    return {e: c for e, c in p.items() if c}


def add(p, q, c=1):
    r = dict(p)
    for e, x in q.items():
        r[e] = r.get(e, 0) + c * x
    return clean(r)


def mul(p, q):
    r = {}
    for e, x in p.items():
        for f, y in q.items():
            g = tuple(map(int.__add__, e, f))
            r[g] = r.get(g, 0) + x * y
    return clean(r)


def scale(p, c):
    return {e: x * c for e, x in p.items()} if c else {}


def degree(p):
    return max((sum(e) for e in p), default=-1)


def part(p, m):
    return {e: x for e, x in p.items() if sum(e) == m}


def value(p, a):
    s = Q(0)
    for e, x in p.items():
        for b, k in zip(a, e):
            x = x * b ** k
        s += x
    return s


def minus_unit(p, j):
    """The polynomial p(a - e_j)."""
    r = {}
    for e, x in p.items():
        for k in range(e[j] + 1):
            g = e[:j] + (k,) + e[j + 1:]
            r[g] = r.get(g, 0) + x * comb(e[j], k) * (-1) ** (e[j] - k)
    return clean(r)


def binomials(p, one, kmax):
    """The polynomials binom(p, 0), ..., binom(p, kmax)."""
    out = [one]
    for k in range(1, kmax + 1):
        out.append(scale(mul(out[-1], add(p, one, -(k - 1))), Q(1, k)))
    return out


# ---------------------------------------------------------------- the construction

class Moments:
    def __init__(self, d, top):
        """Polynomials for d letters and all r + s <= top."""
        self.d = d
        zero = (0,) * d
        self.one = one = {zero: Q(1)}
        self.x = x = [{zero[:k] + (1,) + zero[k + 1:]: Q(1)} for k in range(d)]
        self.N = N = {e: c for p in x for e, c in p.items()}
        self.D = []
        for i in range(d):
            p = {}
            for k in range(d):
                if k != i:
                    p = add(p, x[k], Q(1 if k > i else -1, 2))
            self.D.append(p)
        self.W = {}
        for i in range(d):
            bd = binomials(self.D[i], one, top)
            for j in range(d):
                b = scale(add(N, x[i], -1), Q(-1, 2))
                if j > i:
                    b = add(b, N)
                bb = binomials(b, one, top)
                for k in range(top + 1):
                    for l in range(top + 1 - k):
                        self.W[i, j, k, l] = mul(bd[k], bb[l])
        self.f = {(i, 0, 0): one for i in range(d)}
        self.h = {(0, 0): one}
        self.u = {}
        for t in range(1, top + 1):
            for r in range(t + 1):
                self.step(r, t - r)

    def T(self, p):
        r = {}
        for j in range(self.d):
            r = add(r, mul(self.x[j], add(p, minus_unit(p, j), -1)))
        return r

    def T_inverse(self, p):
        assert (0,) * self.d not in p
        h = {}
        for m in range(degree(p), 0, -1):
            q = scale(part(p, m), Q(1, m))
            h = add(h, q)
            p = add(p, self.T(q), -1)
            assert degree(p) < m
        assert not p
        return h

    def divide_by_N(self, p):
        last = self.d - 1
        q = {}
        while p:
            e = max(p, key=lambda e: e[last])
            assert e[last] > 0, "division by N leaves a remainder"
            m = {e[:last] + (e[last] - 1,): p[e]}
            q = add(q, m)
            p = add(p, mul(m, self.N), -1)
        return q

    def g(self, i, r, s):
        out = {}
        for j in range(self.d):
            inner = {}
            for k in range(r + 1):
                for l in range(s + 1):
                    if k + l:
                        c = Q(factorial(r) * factorial(s), factorial(r - k) * factorial(s - l))
                        inner = add(inner, scale(mul(self.W[i, j, k, l], self.f[j, r - k, s - l]), c))
            out = add(out, mul(self.x[j], inner))
        return out

    def step(self, r, s):
        d = self.d
        g = [self.g(i, r, s) for i in range(d)]
        u = [self.divide_by_N(p) for p in g]
        assert all((0,) * d not in p for p in u)
        R = {}
        for j in range(d):
            R = add(R, mul(self.x[j], minus_unit(u[j], j)))
        h = self.T_inverse(R)
        self.h[r, s] = h
        for i in range(d):
            self.f[i, r, s] = minus_unit(add(h, u[i]), i)
            self.u[i, r, s] = u[i]
        # (i)
        left = {}
        for j in range(d):
            left = add(left, mul(self.x[j], self.f[j, r, s]))
        assert left == mul(self.N, h)
        # (ii): f_i(a + e_i) = h(a) + u_i(a), and N u_i = g_i
        for i in range(d):
            assert add(mul(self.N, add(h, u[i])), left, -1) == g[i]
        # (iii)
        for i in range(d):
            assert value(self.f[i, r, s], [int(k == i) for k in range(d)]) == 0
        assert (0,) * d not in h
        # degrees
        t = r + s
        assert 2 * degree(h) <= 3 * t
        for i in range(d):
            assert 2 * degree(self.f[i, r, s]) <= 3 * t
            if t % 2 == 0:
                assert degree(add(self.f[i, r, s], h, -1)) <= 3 * t // 2 - 1


def leading_terms(M, top):
    """The recursion for the terms of degree 3(r+s)/2, r + s even."""
    d, x = M.d, M.x
    m12, m21, e3 = {}, {}, {}
    for i, j in combinations(range(d), 2):
        m12 = add(m12, mul(x[i], mul(x[j], x[j])))
        m21 = add(m21, mul(mul(x[i], x[i]), x[j]))
    for i, j, k in combinations(range(d), 3):
        e3 = add(e3, mul(x[i], mul(x[j], x[k])))
    var = scale(add(add(m12, m21), e3, 2), Q(1, 12))
    cov = scale(add(m12, m21, -1), Q(1, 12))
    c = {(0, 0): M.one}
    n = 0
    for t in range(2, top + 1, 2):
        for r in range(t + 1):
            s = t - r
            p = {}
            if r >= 2:
                p = add(p, mul(var, c[r - 2, s]), r * (r - 1))
            if s >= 2:
                p = add(p, mul(var, c[r, s - 2]), s * (s - 1))
            if r and s:
                p = add(p, mul(cov, c[r - 1, s - 1]), 2 * r * s)
            c[r, s] = scale(p, Q(1, t))
            assert c[r, s], "the leading term should not vanish"
            assert part(M.h[r, s], 3 * t // 2) == c[r, s]
            n += 1
    return n


# ---------------------------------------------------------------- joint distributions of long words

def distributions(top):
    """For all contents a <= top: a list with one dictionary (inv, maj) -> number of words for each last letter."""
    d = len(top)
    table = {}
    for a in sorted(product(*(range(t + 1) for t in top)), key=sum):
        n = sum(a)
        row = []
        for i in range(d):
            cur = {}
            if a[i]:
                b = a[:i] + (a[i] - 1,) + a[i + 1:]
                larger = sum(b[i + 1:])
                if n == 1:
                    cur[0, 0] = 1
                else:
                    for j in range(d):
                        jump = n - 1 if j > i else 0
                        for (v, m), c in table[b][j].items():
                            key = (v + larger, m + jump)
                            cur[key] = cur.get(key, 0) + c
            row.append(cur)
        table[a] = row
    return table


def falling(x2, k):
    """2^k times the falling factorial of x2/2."""
    p = 1
    for t in range(k):
        p *= x2 - 2 * t
    return p


def compare(M, top, box):
    """Values of f_i and h against the moments of the words of content a, for all a <= box."""
    d = M.d
    n = 0
    for a, row in distributions(box).items():
        if not sum(a):
            continue
        e2 = sum(a[i] * a[j] for i, j in combinations(range(d), 2))       # twice the center mu
        total = [sum(cur.values()) for cur in row]
        for t in range(1, top + 1):
            for r in range(t + 1):
                s = t - r
                whole = 0
                for i in range(d):
                    if a[i]:
                        m = sum(c * falling(2 * v - e2, r) * falling(2 * w - e2, s) for (v, w), c in row[i].items())
                        whole += m
                        assert Q(m, 2 ** t * total[i]) == value(M.f[i, r, s], a)
                        n += 1
                assert Q(whole, 2 ** t * sum(total)) == value(M.h[r, s], a)
                n += 1
    return n


# ---------------------------------------------------------------- printing

def show(p, names):
    den = 1
    for c in p.values():
        den = den * c.denominator // __import__("math").gcd(den, c.denominator)
    out = []
    for e in sorted(p, key=lambda e: (-sum(e), tuple(-k for k in e))):
        c = int(p[e] * den)
        mon = "*".join(n + ("^%d" % k if k > 1 else "") for n, k in zip(names, e) if k)
        out.append("%+d%s" % (c, "*" + mon if mon else ""))
    return "(1/%d)*(%s)" % (den, " ".join(out))


def ordinary(M, r, s):
    """E((inv-mu)^r (maj-mu)^s) from the factorial moments, with Stirling numbers of the second kind."""
    def stirling(n, k):
        return sum((-1) ** (k - j) * comb(k, j) * j ** n for j in range(k + 1)) // factorial(k)
    p = {}
    for k in range(r + 1):
        for l in range(s + 1):
            p = add(p, M.h[k, l], stirling(r, k) * stirling(s, l))
    return p


def main():
    tops = {1: 4, 2: 6, 3: 4, 4: 3}
    models = {}
    for d in (1, 2, 3, 4):
        models[d] = M = Moments(d, tops[d])
        print("%d letter(s): construction carried out for all r + s <= %d, identities (i), (ii), (iii) and degrees right"
              % (d, tops[d]))
        if d > 1:
            print("   terms of highest degree: %d pairs (r, s) agree with the normal moments" % leading_terms(M, tops[d]))
    # the two formulas (1.4) as identities between polynomials; r + s <= 3 needs at most 4 letters
    for d in (2, 3, 4):
        M, x = models[d], models[d].x
        cov, third = {}, {}
        for j, k in combinations(range(d), 2):
            pair = mul(x[j], x[k])
            cov = add(cov, mul(pair, add(add(x[k], x[j], -1), M.one, 3)), Q(1, 12))
            third = add(third, mul(pair, add(x[j], M.one, -1)), Q(-1, 6))
        assert ordinary(M, 1, 1) == cov and ordinary(M, 1, 2) == third
    print("both formulas (1.4): right for 2, 3 and 4 letters")
    # quasisymmetry: the coefficient of a_{i_1}^{k_1} ... a_{i_l}^{k_l} depends on (k_1, ..., k_l) only
    n = 0
    for t in range(1, 5):
        for r in range(t + 1):
            s = t - r
            small = models[2].h[r, s]
            big = models[3].h[r, s]
            for e, c in big.items():
                k = tuple(x for x in e if x)
                if len(k) == 3:
                    continue
                k = k + (0,) * (2 - len(k))
                assert small.get(k, 0) == c
                n += 1
            for e, c in small.items():
                for pos in range(3):
                    assert big.get(e[:pos] + (0,) + e[pos:], 0) == c
    print("leaving out letters: %d coefficients agree" % n)
    if "show" in sys.argv[1:]:
        for t in range(1, 5):
            for r in range(t, -1, -1):
                print("ordinary moment", (r, t - r), "two letters:", show(ordinary(models[2], r, t - r), "ab"))
        for t in range(1, 5):
            for r in range(t, -1, -1):
                p = ordinary(models[3], r, t - r)
                three = {e: c for e, c in p.items() if all(e) or e[2] == 0 and (e[1] or not e[0]) or e[1:] == (0, 0)}
                print("ordinary moment", (r, t - r), "three letters, one of each kind:", show(three, "xyz"))
        for t in range(1, 4):
            for r in range(t, -1, -1):
                for i in (0, 1):
                    print("f, last letter", i + 1, (r, t - r), show(models[2].f[i, r, t - r], "ab"))
    print("comparison with joint distributions, two letters up to 9 of each kind: %d values agree"
          % compare(models[2], 4, (9, 9)))
    print("comparison with joint distributions, three letters up to 4 of each kind: %d values agree"
          % compare(models[3], 4, (4, 4, 4)))
    print("CONFIRMED")


if __name__ == "__main__":
    main()
