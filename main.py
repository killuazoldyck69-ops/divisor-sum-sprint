"""Fast sigma(X) for up to 128 integers below 2^62.

Trial division by small primes, deterministic Miller-Rabin for <2^64,
Pollard-Brent factorisation, exact integer sigma from prime exponents.
"""
import os
import random
from collections import Counter
from math import gcd, isqrt

# Primes below 100 for quick small-factor stripping.
SMALL = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53,
         59, 61, 67, 71, 73, 79, 83, 89, 97]
# Deterministic Miller-Rabin bases for n < 2^64.
BASES = [2, 325, 9375, 28178, 450775, 9780504, 1795265022]


def is_prime(n):
    if n < 2:
        return False
    for p in SMALL:
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
        a %= n
        if a == 0:
            continue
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


def pollard(n):
    if n % 2 == 0:
        return 2
    rng = random.Random(n)
    while True:
        y = rng.randrange(1, n)
        c = rng.randrange(1, n)
        m = 256  # batch gcd: fewer gcd calls on hard semiprimes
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
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g


def factor(n, out):
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    r = isqrt(n)
    if r * r == n:
        factor(r, out)
        factor(r, out)
        return
    d = pollard(n)
    factor(d, out)
    factor(n // d, out)


def sigma(n):
    if n == 1:
        return 1
    factors = []
    for p in SMALL:
        if p * p > n:
            break
        while n % p == 0:
            factors.append(p)
            n //= p
    if n > 1:
        factor(n, factors)
    total = 1
    for p, e in Counter(factors).items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    inp = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = next(f for f in os.listdir(inp) if f.endswith(".in"))
    with open(os.path.join(inp, name)) as f:
        data = f.read().split()
    nums = [int(x) for x in data[1:1 + int(data[0])]]
    cache = {}
    lines = []
    for x in nums:
        if x not in cache:
            cache[x] = str(sigma(x))
        lines.append(cache[x])
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, name[:-3] + ".out"), "w") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
