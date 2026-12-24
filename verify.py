#!/usr/bin/env python3
"""Checks the statements of the paper on the mixed moments of inv and maj by going through all words.

The program lists every word with 2, 3 or 4 letters up to a certain length and computes its inversion number and its
major index from the definitions. For all multiplicities a = (a_1, ..., a_d) and every last letter i it gets the exact
mixed factorial moments FM(a, i, r, s) as fractions, with the center at the mean of the words that end with i, and
tests

  - Theorem 1.1: the moments of the short words determine a polynomial of degree at most 3(r+s)/2 (Newton
    interpolation), and this polynomial gives the moments of all longer words, r + s <= 4,
  - that the bound for the degree is attained when r + s is even,
  - the table for the words 1122, ..., 2211, formulas (1.4) and (1.5) and Table 2,
  - the formula for permutations.

Python 3, no packages. The last line is CONFIRMED, or the program stops with an error.
"""
from fractions import Fraction
from itertools import permutations, product
from math import comb

LENGTH = {2: 12, 3: 9, 4: 8}          # number of letters -> longest words
TOP = 4                               # r + s <= TOP


def inv(w):
    return sum(w[k] > w[l] for l in range(len(w)) for k in range(l))


def maj(w):
    return sum(k + 1 for k in range(len(w) - 1) if w[k] > w[k + 1])


def collect(d, longest):
    """(content, last letter) -> {(inv, maj): number of words}"""
    table = {}
    for n in range(1, longest + 1):
        for w in product(range(d), repeat=n):
            a = [0] * d
            for x in w:
                a[x] += 1
            cell = table.setdefault((tuple(a), w[-1]), {})
            key = (inv(w), maj(w))
            cell[key] = cell.get(key, 0) + 1
    return table


def mean(cell, which):
    return Fraction(sum(key[which] * c for key, c in cell.items()), sum(cell.values()))


def moment(cell, center, r, s, factorial=True):
    """Mean of X^(r) Y^(s), X = inv - center, Y = maj - center, with falling factorials or with ordinary powers.
    Twice the center is an integer, so everything is computed with 2X and 2Y in whole numbers."""
    twice = int(2 * center)
    assert twice == 2 * center
    step = 2 if factorial else 0
    total = 0
    for (v, m), c in cell.items():
        for t in range(r):
            c *= 2 * v - twice - step * t
        for t in range(s):
            c *= 2 * m - twice - step * t
        total += c
    return Fraction(total, 2 ** (r + s) * sum(cell.values()))


def points(d, total):
    """All vectors of d nonnegative integers with the given sum."""
    if d == 1:
        yield (total,)
        return
    for x in range(total + 1):
        for rest in points(d - 1, total - x):
            yield (x,) + rest


def newton(f, d, D):
    """Coefficients c_k, |k| <= D, with f(b) = sum c_k binom(b_1, k_1) ... binom(b_d, k_d) for |b| <= D."""
    c = {b: f[b] for t in range(D + 1) for b in points(d, t)}
    for axis in range(d):
        for step in range(1, D + 1):
            for b in sorted(c, key=lambda b: -b[axis]):
                if b[axis] >= step:
                    c[b] = c[b] - c[b[:axis] + (b[axis] - 1,) + b[axis + 1:]]
    return {k: v for k, v in c.items() if v}


def evaluate(c, b):
    s = 0
    for k, v in c.items():
        for x, y in zip(b, k):
            v = v * comb(x, y)
        s += v
    return s


def unit(d, i):
    return tuple(int(k == i) for k in range(d))


def plus(a, b):
    return tuple(x + y for x, y in zip(a, b))


# Table 2: the moments E((inv - mu)^r (maj - mu)^s) of the words with a letters 1 and b letters 2
def table2(a, b):
    second = Fraction(a * b * (a + b + 1), 12)
    fourth = Fraction(a * b * (a + b + 1) * (5 * a * b * (a + b) - 2 * (a * a + b * b) + 3 * a * b - 2 * (a + b)), 240)
    return {
        (1, 0): 0, (0, 1): 0,
        (2, 0): second, (0, 2): second,
        (1, 1): Fraction(a * b * (b - a + 3), 12),
        (3, 0): 0, (0, 3): 0,
        (2, 1): Fraction(-a * b * (a - 1) * (b + 1), 12),
        (1, 2): Fraction(-a * b * (a - 1), 6),
        (4, 0): fourth, (0, 4): fourth,
        (3, 1): Fraction(a * b * (-5 * a**3 * b + 5 * a * b**3 + 2 * a**3 + 18 * a**2 * b + 12 * a * b**2 - 2 * b**3
                                  - 15 * a * b - 10 * a + 10 * b), 240),
        (2, 2): Fraction(a * b * (15 * a**3 * b - 10 * a**2 * b**2 + 15 * a * b**3 - 6 * a**3 - 30 * a**2 * b
                                  + 90 * a * b**2 - 6 * b**3 + 76 * a**2 - 15 * a * b - 44 * b**2 - 186 * a + 54 * b
                                  + 92), 720),
        (1, 3): Fraction(a * b * (-5 * a**3 * b + 5 * a * b**3 + 2 * a**3 + 6 * a**2 * b + 24 * a * b**2 - 2 * b**3
                                  + 12 * a**2 + 45 * a * b - 12 * b**2 - 82 * a - 38 * b + 60), 240),
    }


def main():
    for d, longest in LENGTH.items():
        table = collect(d, longest)
        # means: formula (1.1)
        center = {}
        for (a, i), cell in table.items():
            b = a[:i] + (a[i] - 1,) + a[i + 1:]
            e2 = Fraction(sum(b) ** 2 - sum(x * x for x in b), 2)
            center[a, i] = e2 / 2 + sum(a[i + 1:])
            assert mean(cell, 0) == mean(cell, 1) == center[a, i]
        tested = attained = 0
        for t in range(1, TOP + 1):
            D = 3 * t // 2
            for r in range(t + 1):
                for i in range(d):
                    f = {}
                    for n in range(longest):
                        for b in points(d, n):
                            a = plus(b, unit(d, i))
                            f[b] = moment(table[a, i], center[a, i], r, t - r)
                    c = newton(f, d, D)
                    for b, value in f.items():
                        if sum(b) > D:
                            assert evaluate(c, b) == value, (d, i, r, t - r, b)
                            tested += 1
                    if t % 2 == 0:
                        assert any(sum(k) == D for k in c)
                        attained += 1
        print("%d letters, words up to length %d: %d moments agree with the polynomials found from shorter words,"
              " degree attained in %d cases" % (d, longest, tested, attained))
        # the formulas (1.4) and the variance
        merged = {}
        for (a, i), cell in table.items():
            m = merged.setdefault(a, {})
            for key, c in cell.items():
                m[key] = m.get(key, 0) + c
        for a, cell in merged.items():
            mu = Fraction(sum(a) ** 2 - sum(x * x for x in a), 4)
            assert mean(cell, 0) == mean(cell, 1) == mu
            cov = Fraction(sum(a[i] * a[j] * (a[j] - a[i] + 3) for j in range(d) for i in range(j)), 12)
            assert moment(cell, mu, 1, 1, False) == cov
            e3 = sum(a[i] * a[j] * a[k] for k in range(d) for j in range(k) for i in range(j))
            var = Fraction(sum(a[i] * a[j] * (a[i] + a[j] + 1) for j in range(d) for i in range(j)) + 2 * e3, 12)
            assert moment(cell, mu, 2, 0, False) == moment(cell, mu, 0, 2, False) == var
            third = Fraction(-sum(a[i] * (a[i] - 1) * a[j] for j in range(d) for i in range(j)), 6)
            assert moment(cell, mu, 1, 2, False) == third
        print("   variance, covariance and both formulas (1.4): right for %d contents" % len(merged))
        if d == 2:
            for (a, b), cell in merged.items():
                mu = Fraction(a * b, 2)
                for (r, s), v in table2(a, b).items():
                    assert moment(cell, mu, r, s, False) == v, (a, b, r, s)
            print("   Table 2: right for %d contents" % len(merged))
            for (a, i), cell in table.items():
                x, y = a
                v = Fraction((x - 1) * y * (y - x - 2), 12) if i == 0 else Fraction(x * (y - 1) * (y - x + 2), 12)
                assert moment(cell, center[a, i], 1, 1) == v
            # Table 1
            words = {"1221": (2, 3), "2121": (3, 4), "2211": (4, 2), "1122": (0, 0), "1212": (1, 2), "2112": (2, 1)}
            for w, pair in words.items():
                assert (inv(w), maj(w)) == pair
            assert sum(table[(2, 2), 0].values()) == sum(table[(2, 2), 1].values()) == 3
            assert moment(table[(2, 2), 0], 3, 1, 1) == Fraction(-1, 3)
            assert moment(table[(2, 2), 1], 1, 1, 1) == Fraction(1, 3)
            print("   the words with two letters 1 and two letters 2, and the formulas (1.5): right")
    # permutations: all multiplicities 1
    values = {}
    for n in range(1, 9):
        cell = {}
        for w in permutations(range(n)):
            key = (inv(w), maj(w))
            cell[key] = cell.get(key, 0) + 1
        mu = Fraction(n * (n - 1), 4)
        for t in range(1, TOP + 1):
            for r in range(t + 1):
                values[r, t - r, n] = moment(cell, mu, r, t - r, False)
        assert values[2, 0, n] == values[0, 2, n] == Fraction(n * (n - 1) * (2 * n + 5), 72)
        assert values[1, 1, n] == Fraction(n * (n - 1), 8)
        assert values[2, 1, n] == values[1, 2, n] == 0
    for t in range(1, TOP + 1):
        for r in range(t + 1):
            f = {(n,): values.get((r, t - r, n), 0) for n in range(9)}
            c = newton(f, 1, 3 * t // 2)
            assert all(evaluate(c, b) == v for b, v in f.items())
    print("permutations of at most 8 letters: the moments are polynomials in n of degree at most 3(r+s)/2")
    print("CONFIRMED")


if __name__ == "__main__":
    main()
