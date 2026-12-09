*5th Root Sums*

This repository includes the Python script minsums_check.py to confirm the validity of Theorems 1 and 2 in the paper _The minimal absolute value of sums of fifth roots of unity_, by Akihiro Munemasa, Guillermo Núñez Ponasso, and Yohei Tachiya.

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

Copyright © 2026 Akihiro Munemasa, Guillermo Núñez Ponasso, and Yohei Tachiya.

This repository is licensed under the
Creative Commons Attribution 4.0 International License (CC BY 4.0).

https://creativecommons.org/licenses/by/4.0/
