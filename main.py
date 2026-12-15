"""128 Big Numbers Divisor Sum: sigma(X) for up to 128 integers < 2^62.

Strategy: strip small prime factors by trial division, prove primality
with deterministic Miller-Rabin for 64-bit integers, and split stubborn
composites with Pollard's rho (Brent's cycle search). sigma is then the
product over prime powers p^e of (p^(e+1) - 1) // (p - 1).
"""
import os
from math import gcd
from random import Random


def small_primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i, ok in enumerate(sieve) if ok]


SMALL = small_primes()
# Deterministic Miller-Rabin bases for n < 3,317,044,064,679,887,385,961,981.
BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
rng = Random(0xC0FFEE)


def is_prime(n):
    if n < 2:
        return False
    for p in BASES:
        if n % p == 0:
            return n == p
    d = n - 1
    r = 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in BASES:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def pollard_brent(n):
    if n % 2 == 0:
        return 2
    while True:
        y = rng.randrange(1, n)
        c = rng.randrange(1, n)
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
    d = pollard_brent(n)
    factor(d, out)
    factor(n // d, out)


def sigma(x):
    # Repeated inputs are cheap to memoize at the call site if needed;
    # here each X is factored once, small primes first.
    factors = {}
    n = x
    for p in SMALL:
        if p * p > n:
            break
        while n % p == 0:
            factors[p] = factors.get(p, 0) + 1
            n //= p
    if n > 1:
        rest = []
        factor(n, rest)
        for p in rest:
            factors[p] = factors.get(p, 0) + 1
    total = 1
    for p, e in factors.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    names = os.listdir("/input")
    name = names[0]
    with open("/input/" + name, "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    cache = {}
    answers = []
    for tok in data[1 : 1 + count]:
        x = int(tok)
        if x not in cache:
            cache[x] = str(sigma(x))
        answers.append(cache[x])
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    os.makedirs("/output", exist_ok=True)
    with open("/output/" + out_name, "w") as fh:
        fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
