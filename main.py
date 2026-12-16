"""sigma(X), X < 2^62: primorial-gcd small-factor stripping, isqrt
square shortcut, deterministic Miller-Rabin (< 2^64), one gcd against
the primorial to 1000, then Brent Pollard rho. Exact integers."""
import os
import sys
from math import gcd, isqrt

_SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)
_PRIMORIAL = 614889782588491410


def _primorial(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
    out = 1
    for i in range(2, limit + 1):
        if sieve[i]:
            out *= i
    return out


_P1000 = _primorial(1000)
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)  # det. < 2^64
_cache = {}


def _is_prime(n):  # exact < 2^64; n odd, no factor <= 47
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in (2, 7, 61) if n < 4759123141 else _BASES:  # 2,7,61 det. below
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def _rho(n):  # one nontrivial factor, Brent + batched gcd
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        m = 128
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = m if m < r - k else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 2  # this polynomial cycled shut; try the next constant


def _factor(n, out):  # add prime factorisation of n > 1 into out
    if gcd(n, _PRIMORIAL) != 1:
        for p in _SMALL:
            if n % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                out[p] = out.get(p, 0) + e
                if n == 1:
                    return
    r = isqrt(n)
    if r * r == n:
        sub = {}
        _factor(r, sub)
        for p, e in sub.items():
            out[p] = out.get(p, 0) + 2 * e
        return
    if _is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    g = gcd(n, _P1000)
    if 1 < g < n:  # g = product of n's distinct prime factors <= 1000
        sub = {}
        _factor(g, sub)
        for p in sub:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            out[p] = out.get(p, 0) + e
        if n > 1:
            _factor(n, out)
        return
    d = _rho(n)
    _factor(d, out)
    _factor(n // d, out)


def sigma(n):
    got = _cache.get(n)
    if got is not None:
        return got
    fac = {}
    _factor(n, fac)
    total = 1
    for p, e in fac.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)  # 1 + p + ... + p**e
    _cache[n] = total
    return total


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join("/input", name), "rb") as fh:
            data = fh.read()
    else:  # local run: plain stdin/stdout
        name = ""
        data = sys.stdin.buffer.read()
    nums = data.split()
    count = int(nums[0]) if nums else 0
    out = "\n".join(str(sigma(int(x))) for x in nums[1:1 + count])
    if out:
        out += "\n"
    if name:
        stem = name[:-3] if name.endswith(".in") else name
        with open(os.path.join("/output", stem + ".out"), "w") as fh:
            fh.write(out)
    else:
        sys.stdout.write(out)


if __name__ == "__main__":
    main()
