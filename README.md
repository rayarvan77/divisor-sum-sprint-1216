# Divisor Sum Sprint: Fastest Python

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/rayarvan77/divisor-sum-sprint-1216/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/rayarvan77/divisor-sum-sprint-1216/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Entry for the [make.fun](https://make.fun/) bounty above: exact
sigma(X) (sum of all positive divisors) for up to 128 integers
X < 2^62, judged on hidden tests and CPU time. `main.py` reads
`/input/<id>.in` and writes `/output/<id>.out` (stdin/stdout locally).

## Algorithm

- **Primorial-gcd stripping:** one C-level `gcd` against the product
  of the primes <= 47 replaces 15 Python trial divisions; a second
  gcd against the primorial to 1000 pulls every small factor out of a
  composite at once (factoring that gcd names the primes, no 168
  trial divisions).
- **Square shortcut:** `isqrt` recognises perfect squares instantly —
  squares of ~2^31 primes are otherwise Pollard rho's slowest case.
- **Deterministic Miller-Rabin:** the 7-base set that decides every
  n < 2^64 (bases 2, 7, 61 below 4.76e9), so strong pseudoprimes and
  Carmichael numbers are judged exactly.
- **Brent Pollard rho** with batched gcd (every 128 steps) and a fresh
  polynomial constant whenever a cycle closes without a factor.
- Sigma is assembled multiplicatively from the exact factorisation in
  unbounded integers (answers can pass 2^64); results are cached per X.

Verified against all four kit examples, brute force for X < 5000, and
known large values (prime near 2^62, 2^61, 3^39, prime squares,
semiprime 1000000007 x 1000000009).
