# 5th Root Sums

This repository contains the Python script `minsums_check.py`, which verifies Theorems 1 and 2 of the paper *The Minimal Absolute Value of Sums of Fifth Roots of Unity*, by Akihiro Munemasa, Guillermo Núñez Ponasso, and Yohei Tachiya. It also contains the document `minsums_check.pdf`, which gives additional details on the computational approach employed here.

## Script

`minsums_check.py` performs an exhaustive check of the minimal absolute values of sums of fifth roots of unity (Theorems 1 and 2 of the paper), using exact integer arithmetic only. Theorems 1 and 2 handle the general case and rely on exhaustive computation only for small $n$ ($n\le 10$ for Theorem 1, and $n\le 35$ for Theorem 2). The code provided here checks both theorems. If desired, the user can compute minimal sums exhaustively for a range larger than $1\le n \le 35$.

**Requirements:** Python 3 (standard library only).

## Usage

```bash
python minsums_check.py       # n = 1,...,35 (default)
python minsums_check.py 50    # n = 1,...,50
python minsums_check.py 35 -q # only print the final summary
python minsums_check.py 20 -m # also list all minimal sums for each n
```

For each integer $n$, the program enumerates all tuples of non-negative integers $(a_0,\ldots,a_4)$ satisfying

$$
a_0+\cdots+a_4=n,
$$

corresponding to sums

$$
s=a_0+a_1\zeta+\cdots+a_4\zeta^4,
\qquad
\zeta=\exp(2\pi i/5).
$$

It identifies the nonzero sums of minimal absolute value and checks the following:

1. The minimum value of $|s|^2$ against the claim of Theorem 1 (when $5\nmid n$) or Theorem 2 (when $5\mid n$).
2. The set of all minimizers against the explicit description given in the paper.

## Exact Arithmetic

Since

$$
\cos(2\pi/5)=\frac{\sqrt{5}-1}{4},
\qquad
\cos(4\pi/5)=-\frac{\sqrt{5}+1}{4},
$$

we can express

$$
2|s|^2=u+v\sqrt{5},
$$

where $u,v$ are integers given by

$$
\begin{aligned}
u &= 2(a_0^2+\cdots+a_4^2)-P_1-P_2,\\
v &= P_1-P_2,
\end{aligned}
$$

with

$$
\begin{aligned}
P_1 &= a_0a_1+a_1a_2+a_2a_3+a_3a_4+a_4a_0,\\
P_2 &= a_0a_2+a_1a_3+a_2a_4+a_3a_0+a_4a_1.
\end{aligned}
$$

Elements of $\mathbb{Z}[\sqrt{5}]$ are compared exactly using integer arithmetic (see `sign_u_v5`).

## License

Copyright © 2026 Akihiro Munemasa, Guillermo Núñez Ponasso, and Yohei Tachiya.

- The code (`minsums_check.py`) is licensed under the [MIT License](LICENSE).
- The document `minsums_check.pdf` is licensed under the
  [Creative Commons Attribution 4.0 International License (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/).
