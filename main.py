"""Sum of all positive divisors (sigma) for up to 128 integers up to 2^62-1.

Reads /input/<id>.in, writes /output/<id>.out (falls back to MAKEFUN_*_DIR).
Method: trial division by primes below 1024, deterministic Miller-Rabin
(7 bases proven for every n < 2^64), Pollard rho in Brent's form with
several restart constants, sigma built exactly with Python big integers.
"""
import os
import sys

_INPUT = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
_OUTPUT = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")

# Deterministic Miller-Rabin bases proven correct for all n < 2^64.
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

# Small primes below 1024 from a simple sieve at import time.
def _small_primes(limit=1024):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    i = 2
    while i * i < limit:
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
        i += 1
    return [i for i in range(limit) if sieve[i]]

_SMALL = _small_primes()


def _is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    r = 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in _MR_BASES:
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _pollard_brent(n):
    """Return a non-trivial factor of composite odd n (not a prime power check)."""
    if n % 2 == 0:
        return 2
    for c in range(1, 64):
        y = 2
        m = 128
        g = r = q = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    d = x - y
                    q = q * (d if d >= 0 else -d) % n
                g = _gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            # Backtrack one step at a time from ys.
            g = 1
            y = ys
            while g == 1:
                y = (y * y + c) % n
                d = x - y
                g = _gcd(d if d >= 0 else -d, n)
        if g != n:
            return g
    # Last resort: exhaustive small-step rho with fresh x each round.
    for c in range(1, 64):
        for start in range(3, 40, 2):
            x = y = start
            g = 1
            while g == 1:
                x = (x * x + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                g = _gcd(abs(x - y), n)
            if g != n:
                return g
    raise RuntimeError("factorization failed for %d" % n)


def _gcd(a, b):
    while b:
        a, b = b, a % b
    return a


def _factor(n, out):
    """Push prime factors of n (with multiplicity) into list out."""
    if n == 1:
        return
    if _is_prime(n):
        out.append(n)
        return
    # Check for a perfect square (fast path for p^2 and p^4 shapes).
    r = _isqrt(n)
    if r * r == n:
        _factor(r, out)
        _factor(r, out)
        return
    d = _pollard_brent(n)
    _factor(d, out)
    _factor(n // d, out)


def _isqrt(n):
    import math
    return math.isqrt(n)


def _sigma(n):
    total = 1
    for p in _SMALL:
        if p * p > n:
            break
        if n % p == 0:
            term = 1
            pk = 1
            while n % p == 0:
                n //= p
                pk *= p
                term += pk
            total *= term
    if n > 1:
        facs = []
        _factor(n, facs)
        from collections import Counter
        for p, e in Counter(facs).items():
            total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    # Pick up the single test input file mounted for this run.
    names = sorted(os.listdir(_INPUT))
    src = os.path.join(_INPUT, names[0])
    with open(src, "r") as fh:
        data = fh.read().split()
    n = int(data[0])
    xs = [int(t) for t in data[1 : 1 + n]]
    lines = "".join(str(_sigma(x)) + "\n" for x in xs)
    names_out = sorted(os.listdir(_OUTPUT))
    dst = os.path.join(_OUTPUT, names_out[0] if names_out else names[0])
    base = os.path.splitext(os.path.basename(src))[0]
    dst = os.path.join(_OUTPUT, base + ".out")
    with open(dst, "w") as fh:
        fh.write(lines)


if __name__ == "__main__":
    main()
