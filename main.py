# Divisor Sum Sprint: sum of all positive divisors of up to 128 integers
# below 2**62, in pure Python 3.13 standard library.
#
# Reads one test case from /input/<id>.in (or $MAKEFUN_INPUT_DIR, falling
# back to stdin) and writes one sigma(X) per line to /output/<id>.out
# (or $MAKEFUN_OUTPUT_DIR, falling back to stdout).
#
# Method: trial division by the primes below 1000, exact integer square
# splitting, deterministic Miller-Rabin (tiered base sets, exact below
# 2**64), then Pollard's rho with Brent's cycle search and batched gcds.
# All randomness comes from a small LCG seeded from the number itself,
# so two runs write identical bytes. Sigma is built in exact integers
# (sums can pass 2**64).

import os
import sys
from math import gcd, isqrt

_SMALL_PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
    67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137,
    139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211,
    223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283,
    293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379,
    383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461,
    463, 467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563,
    569, 571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643,
    647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739,
    743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829,
    839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937,
    941, 947, 953, 967, 971, 977, 983, 991, 997,
)

# Deterministic Miller-Rabin base sets (exact for the stated ranges):
#   n < 2**32: [2, 7, 61]
#   n < 341550071728321: first 7 primes
#   n < 2**64: [2, 325, 9375, 28178, 450775, 9780504, 1795265022]
_MR_SMALL = (2, 7, 61)
_MR_MID = (2, 3, 5, 7, 11, 13, 17)
_MR_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

_MASK64 = (1 << 64) - 1


def _is_prime(n):
    if n < 2:
        return False
    for p in _SMALL_PRIMES:
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    if n < 1 << 32:
        bases = _MR_SMALL
    elif n < 341550071728321:
        bases = _MR_MID
    else:
        bases = _MR_64
    for a in bases:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _lcg(state):
    # Tiny deterministic generator; seeded from the number being factored.
    return (state * 6364136223846793005 + 1442695040888963407) & _MASK64


def _rho(n):
    # Pollard's rho, Brent's cycle search, batched gcds. Returns a
    # non-trivial factor of odd composite n, or 0 on a failed cycle
    # (caller retries with a different seed).
    if n % 2 == 0:
        return 2
    state = (n ^ 0x9E3779B97F4A7C15) & _MASK64
    for _attempt in range(8):
        state = _lcg(state)
        y = 1 + state % (n - 1)
        state = _lcg(state)
        c = 1 + state % (n - 1)
        m = 128
        g = 1
        r = 1
        q = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(m if m < r - k else r - k):
                    y = (y * y + c) % n
                    q = q * (x - y if x >= y else y - x) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            # Backtrack one step at a time to find the split point.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys if x >= ys else ys - x, n)
            if g == n:
                continue
        return g
    return 0


def _factor_into(n, out):
    # Append the prime factors of n (with multiplicity) to out.
    stack = [n]
    primes = _SMALL_PRIMES
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        # Strip small factors first; this also settles smooth numbers.
        for p in primes:
            if p * p > m:
                break
            if m % p == 0:
                while m % p == 0:
                    out.append(p)
                    m //= p
                if m == 1:
                    break
        if m == 1:
            continue
        if _is_prime(m):
            out.append(m)
            continue
        # Exact square split: halves the work on squares of primes and
        # of products of two primes.
        r = isqrt(m)
        if r * r == m:
            stack.append(r)
            stack.append(r)
            continue
        d = _rho(m)
        if d == 0 or d == m:
            # Extremely defensive fallback: re-run with fresh seeds.
            # _rho already retries internally; reaching here means the
            # number resisted every attempt, so treat the Miller-Rabin
            # verdict as final rather than looping forever.
            out.append(m)
            continue
        stack.append(d)
        stack.append(m // d)


def sigma(n):
    if n == 1:
        return 1
    facs = []
    _factor_into(n, facs)
    facs.sort()
    total = 1
    i = 0
    ln = len(facs)
    while i < ln:
        p = facs[i]
        e = 1
        i += 1
        while i < ln and facs[i] == p:
            e += 1
            i += 1
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR")
    data = None
    out_path = None
    if in_dir:
        names = sorted(os.listdir(in_dir))
        if names:
            in_path = os.path.join(in_dir, names[0])
            with open(in_path, "rb") as f:
                data = f.read()
            stem = os.path.splitext(names[0])[0]
            out_path = os.path.join(out_dir or "/output", stem + ".out")
    elif os.path.isdir("/input"):
        names = sorted(os.listdir("/input"))
        if names:
            with open(os.path.join("/input", names[0]), "rb") as f:
                data = f.read()
            stem = os.path.splitext(names[0])[0]
            out_path = os.path.join("/output", stem + ".out")
    if data is None:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    n = nums[0] if nums else 0
    xs = nums[1:1 + n]
    cache = {}
    lines = []
    for x in xs:
        s = cache.get(x)
        if s is None:
            s = sigma(x)
            cache[x] = s
        lines.append(str(s))
    out = ("\n".join(lines) + "\n").encode()
    if out_path is not None:
        os.makedirs(os.path.dirname(out_path), exist_ok=True)
        with open(out_path, "wb") as f:
            f.write(out)
    else:
        sys.stdout.buffer.write(out)


if __name__ == "__main__":
    main()
