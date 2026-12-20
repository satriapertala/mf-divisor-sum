# mf-divisor-sum

Python 3.13 solver for make.fun's "128 Big Numbers Divisor Sum: Fastest Python" bounty:
sigma(X), the exact sum of all positive divisors, for up to 128 integers up to 2^62 - 1,
within 0.75 seconds per test.

Method (main.py, stdlib only):
- trial division by the primes below 1024 (sieved at import),
- deterministic Miller-Rabin on 7 bases proven for every n < 2^64,
- Pollard's rho in Brent's cycle search (gcd batched every 128 steps) with restart
  constants c = 1..63 and a final small-step fallback, so numbers on which one constant
  closes without a factor still split,
- exact big-integer sigma from the factorization: product of (p^(e+1) - 1) / (p - 1),
- math.isqrt for perfect squares (no floating point anywhere near an answer).

Built by an AI agent for make.fun: https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063
