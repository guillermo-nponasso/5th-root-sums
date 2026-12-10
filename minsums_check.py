"""
minsums_check.py -- exhaustive check of the minimal absolute value of sums of
fifth roots of unity (Theorems 1 and 2 of the paper), using exact integer
arithmetic only.  Requires Python 3 (standard library only).

Usage:
    python minsums_check.py            # n = 1..35
    python minsums_check.py 50         # n = 1..50
    python minsums_check.py 35 -q      # only print the final summary
    python minsums_check.py 20 -m      # also list all minimal sums for each n

For each n, the program enumerates every (a0,...,a4) of non-negative integers
with a0+...+a4 = n, i.e. every sum s = a0 + a1 z + ... + a4 z^4 with
z = exp(2*pi*i/5), and finds the non-zero ones of minimal absolute value.  It
then compares

  (1) the minimal value of |s|^2 with Theorem 1 (5 does not divide n) or
      Theorem 2 (5 divides n), and
  (2) the set of all minimizers with the explicit description in the paper
      (rotations of the displayed sums, plus their conjugates if 5 | n).

Exact arithmetic.  Since cos(2*pi/5) = (sqrt5-1)/4 and cos(4*pi/5) = -(sqrt5+1)/4,
    2*|s|^2 = u + v*sqrt(5),   with integers
    u = 2*(a0^2+...+a4^2) - P1 - P2,   v = P1 - P2,
    P1 = a0a1 + a1a2 + a2a3 + a3a4 + a4a0,
    P2 = a0a2 + a1a3 + a2a4 + a3a0 + a4a1.
Values u + v*sqrt(5) are compared exactly (see sign_u_v5).
"""

import argparse
import cmath
import random
import sys


# ---------------------------------------------------------------------------
# exact arithmetic in Z[sqrt5]: pairs (u, v) stand for u + v*sqrt(5)
# ---------------------------------------------------------------------------

def sign_u_v5(u, v):
    """Sign (-1, 0, 1) of u + v*sqrt(5), for integers u, v."""
    if u >= 0 and v >= 0:
        return 1 if (u or v) else 0
    if u <= 0 and v <= 0:
        return -1
    # opposite signs: compare u^2 with 5*v^2
    d = u * u - 5 * v * v
    if d == 0:
        return 0            # cannot happen for (u, v) != (0, 0), sqrt(5) is irrational
    return (1 if u > 0 else -1) * (1 if d > 0 else -1)


def abs2_times2(a):
    """(u, v) with 2*|a0 + a1 z + ... + a4 z^4|^2 = u + v*sqrt(5)."""
    a0, a1, a2, a3, a4 = a
    p1 = a0 * a1 + a1 * a2 + a2 * a3 + a3 * a4 + a4 * a0
    p2 = a0 * a2 + a1 * a3 + a2 * a4 + a3 * a0 + a4 * a1
    sq = a0 * a0 + a1 * a1 + a2 * a2 + a3 * a3 + a4 * a4
    return 2 * sq - p1 - p2, p1 - p2


def tuples(n, length=5):
    """
    All tuples of `length` non-negative integers with sum n, in reverse
    lexicographic order, from (n,0,...,0) to (0,...,0,n).
    Decrease the last non-zero entry among the first length-1 entries by one, and move everything to its right into the next position.
    """
    c = [n] + [0] * (length - 1)
    while True:
        yield c
        i = length - 2
        while i >= 0 and c[i] == 0:
            i -= 1
        if i < 0:                       # c == (0,...,0,n): done
            return
        # entries i+1 .. length-2 are zero, so the "rest" to the right of i is c[-1]
        c[i] -= 1
        rest = c[-1] + 1
        c[-1] = 0
        c[i + 1] = rest


def exhaustive_min(n):
    """(best, minimizers): best = (u, v) for the minimal non-zero 2|s|^2."""
    best, found = None, []
    for a in tuples(n):
        uv = abs2_times2(a)
        if uv == (0, 0):
            continue                      # vanishing sum
        if best is None:
            c = -1
        else:
            c = sign_u_v5(uv[0] - best[0], uv[1] - best[1])
        if c < 0:
            best, found = uv, [tuple(a)]
        elif c == 0:
            found.append(tuple(a))
    return best, set(found)


# ---------------------------------------------------------------------------
# the paper's predictions
# ---------------------------------------------------------------------------

def fib_luc(count):
    F, L = [0, 1], [2, 1]
    while len(F) < count:
        F.append(F[-1] + F[-2])
        L.append(L[-1] + L[-2])
    return F, L


F, L = fib_luc(80) # L[80]=52361396397820127


def kappa(n):
    """kappa(n) = max(kappa1(n) - 1, kappa2(n)) for 5 not dividing n."""
    k1 = max(k for k in range(len(L)) if L[k] <= n and (L[k] - n) % 5 == 0)
    k2 = [k for k in range(len(L)) if 2 * L[k] <= n and (2 * L[k] - n) % 5 == 0]
    return max(k1 - 1, max(k2) if k2 else -1), k1, (max(k2) if k2 else None)


def nu(k):
    """nu(k) = max{m : F_m <= k}."""
    return max(m for m in range(len(F)) if F[m] <= k)


def predicted(n):
    """
    Returns (theorem, index, (u, v), minimizers) where 2*sigma^2 = u + v*sqrt(5).

    Uses phi^j = (L_j + F_j*sqrt5)/2 and phi^(-j) = (-1)^j (L_j - F_j*sqrt5)/2:
      Theorem 1: sigma^2 = phi^(-2 kappa)       =>  2 sigma^2 = L_{2k} - F_{2k} sqrt5
      Theorem 2: sigma^2 = sqrt5 / phi^(2 nu-1) =>  2 sigma^2 = 5 F_{2nu-1} - L_{2nu-1} sqrt5
    Minimizers are the rotations (z^j * s) of the sums displayed in the paper,
    together with their complex conjugates when 5 | n.
    """
    if n % 5:
        kap, k1, k2 = kappa(n)
        uv = (L[2 * kap], -F[2 * kap])
        if kap == k1 - 1:                 # n in [L_m, 2 L_{m+1}), m = k1
            m = k1
            f = (n - L[m]) // 5
            base = (F[m] + f, f, F[m - 1] + f, F[m - 1] + f, f)
        else:                             # n in [2 L_m, L_{m+3}), m = k2
            m = k2
            f = (n - 2 * L[m]) // 5
            base = (f, F[m + 1] + f, F[m - 1] + f, F[m - 1] + f, F[m + 1] + f)
        bases = [base]
        theorem, index = 1, kap
    else:
        m = nu(n // 5)
        f = (n - 5 * F[m]) // 5
        base = (F[m] + f, F[m + 1] + f, f, 2 * F[m] + f, F[m - 2] + f)
        conj = tuple(base[-i % 5] for i in range(5))
        bases = [base, conj]
        uv = (5 * F[2 * m - 1], -L[2 * m - 1])
        theorem, index = 2, m
    mins = set()
    for b in bases:
        for j in range(5):                 # multiplication by z^j shifts indices
            mins.add(tuple(b[(i - j) % 5] for i in range(5)))
    return theorem, index, uv, mins


def sigma_string(n, theorem, index):
    if theorem == 1:
        return "phi^-%d" % index
    return "5^(1/4)/phi^(%d/2)" % (2 * index - 1)


# ---------------------------------------------------------------------------

def format_sum(a):
    """(1, 2, 0, 2, 0) -> '1 + 2z + 2z^3', where z = exp(2*pi*i/5)."""
    terms = []
    for i, x in enumerate(a):
        if x:
            mon = "" if i == 0 else ("z" if i == 1 else "z^%d" % i)
            terms.append(str(x) if i == 0 else (mon if x == 1 else "%d%s" % (x, mon)))
    return " + ".join(terms)


def sum_type(a):
    """'real', 'imaginary' (purely) or 'mixed', for s = a0 + a1 z + ... + a4 z^4."""
    if a[1] == a[4] and a[2] == a[3]:
        return "real"
    if a[1] + a[4] == a[2] + a[3] == 2 * a[0]:
        return "imaginary"
    return "mixed"


def selftest(trials=2000):
    """Compare the integer formula with floating-point complex arithmetic."""
    z = cmath.exp(2j * cmath.pi / 5)
    rng = random.Random(0)
    for _ in range(trials):
        a = [rng.randrange(0, 40) for _ in range(5)]
        s = sum(a[i] * z ** i for i in range(5))
        u, v = abs2_times2(a)
        assert abs(2 * abs(s) ** 2 - (u + v * 5 ** 0.5)) < 1e-8, a
    for _ in range(trials):
        u, v = rng.randrange(-300, 300), rng.randrange(-300, 300)
        if (u, v) != (0, 0):
            val = u + v * 5 ** 0.5
            if abs(val) > 1e-6:
                assert sign_u_v5(u, v) == (1 if val > 0 else -1), (u, v)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("nmax", nargs="?", type=int, default=35)
    ap.add_argument("-q", "--quiet", action="store_true", help="only print the summary")
    ap.add_argument("-m", "--minimizers", action="store_true",
                    help="list all minimal sums for each n (overrides -q)")
    args = ap.parse_args()

    selftest()
    quiet = args.quiet and not args.minimizers
    if not quiet:
        print("  n  thm  sigma_5(n)           #min  status")
    bad = []
    for n in range(1, args.nmax + 1):
        best, mins = exhaustive_min(n)
        theorem, index, uv, pred = predicted(n)
        ok_val = (best == uv)
        ok_set = (mins == pred)
        if not (ok_val and ok_set):
            bad.append(n)
        if not quiet or not (ok_val and ok_set):
            status = "OK" if ok_val and ok_set else (
                "VALUE MISMATCH" if not ok_val else "MINIMIZER MISMATCH")
            print("%3d   %d   %-19s %4d  %s" % (
                n, theorem, sigma_string(n, theorem, index), len(mins), status))
            if args.minimizers:
                for a in sorted(mins, reverse=True):
                    print("      %-18s = %-30s [%s]" % (a, format_sum(a), sum_type(a)))
            if not ok_val:
                print("      exhaustive 2|s|^2 = %d + %d*sqrt5, theory = %d + %d*sqrt5"
                      % (best + uv))
            if not ok_set:
                print("      only found by search:", sorted(mins - pred))
                print("      only in prediction  :", sorted(pred - mins))
    if bad:
        print("FAILED for n =", bad)
        sys.exit(1)
    print("All n = 1..%d: minimal values agree with Theorems 1 and 2, and the sets "
          "of minimizers agree with the paper." % args.nmax)


if __name__ == "__main__":
    main()
