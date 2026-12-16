# Divisor Sum Sprint: Fastest Python

[![make.fun](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/C-kamei/makefun-divisor-sum-sprint/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/C-kamei/makefun-divisor-sum-sprint/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Compute sigma(X), the sum of all positive divisors, for up to 128
integers below 2^62 in pure Python, inside a 1.4 s cap per test. It reads
one test case from `/input/<id>.in` (or `$MAKEFUN_INPUT_DIR`) and writes
one sigma(X) per line to `/output/<id>.out` (or `$MAKEFUN_OUTPUT_DIR`),
falling back to stdin/stdout when no input file is present.

Method: trial division by the primes below 1000, exact integer-square
splitting, deterministic Miller–Rabin (tiered base sets that decide every
number below 2^64), then Pollard's rho with Brent's cycle search and
batched gcds, driven by a small LCG seeded from the number itself so two
runs write identical bytes. Sigma is built in exact integers (sums can
pass 2^64).

Checked against the kit's public examples (ex1-example, ex2-edges,
p1-practice, p2-full — all pass, 83–116 ms wall each locally) and an
81-number self-generated hold-out verified with sympy (all correct,
257 ms total, including 8 semiprimes of two primes near 2^31). Entry:
main.py, Python 3.13 standard library only.

Try make.fun: https://make.fun/r/fk5m5avs
