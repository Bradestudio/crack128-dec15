"""Factor up to 128 integers below 2**62 into primes, as fast as pure
Python allows.

Pipeline per number:
  1. One gcd against the primorial of the primes up to 1000 strips every
     small factor at C speed (no Python trial-division loop).
  2. Perfect-square and perfect-cube checks catch prime powers that
     Pollard's rho would otherwise spend tens of thousands of steps on.
  3. Deterministic Miller-Rabin with size-tiered base sets (Jaeschke's
     bounds, then Sinclair's 7 bases below 2**64) decides primality.
  4. Composites go to Pollard-Brent rho with batched gcd (the product of
     differences is reduced mod n only every four steps).  After the
     first ~2048 rho evaluations the search pauses once: if the number
     is still unsplit it is probably a hard semiprime, so Pollard's p-1
     method runs in exponent chunks (primes up to 3000) via the C-speed
     built-in pow().  About a third of hard semiprimes have a factor p
     with p-1 smooth enough to fall here; the rest resume rho exactly
     where it paused.
"""

import os
from math import cbrt, gcd, isqrt, prod


def _sieve(limit):
    flags = bytearray(b"\x01") * (limit + 1)
    flags[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if flags[i]:
            flags[i * i :: i] = b"\x00" * len(flags[i * i :: i])
    return [i for i in range(limit + 1) if flags[i]]


_PRIMES_3000 = _sieve(3000)
PRIMES = [p for p in _PRIMES_3000 if p <= 1000]
PRIMORIAL = prod(PRIMES)
_pm1_chunks = None


def is_prime(n):
    """Deterministic for n < 2**64.  Callers guarantee n has no prime
    factor <= 1000 (the primorial gcd ran first), so no small-prime
    screening is needed here and every base is below n."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    elif n < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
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


def rho(n, c=1):
    """Pollard-Brent rho as a generator: yields None once, when the
    block size passes 1024, so the caller can try Pollard p-1 before
    resuming; returns a nontrivial factor of n."""
    y = 2
    r = 1
    g = 1
    paused = False
    while g == 1:
        if r > 1024 and not paused:
            paused = True
            yield None
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            q = 1
            m = 128 if r - k >= 128 else r - k
            for _ in range(m // 4):
                y = (y * y + c) % n
                d1 = x - y
                y = (y * y + c) % n
                d2 = x - y
                y = (y * y + c) % n
                d3 = x - y
                y = (y * y + c) % n
                d4 = x - y
                q = q * d1 * d2 * d3 * d4 % n
            for _ in range(m % 4):
                y = (y * y + c) % n
                q = q * (x - y) % n
            g = gcd(q, n)
            k += 128
        r <<= 1
    if g == n:
        g = 1
        while g == 1:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
        if g == n:
            return (yield from rho(n, c + 1))
    return g


def pm1_chunks():
    """Exponent chunks for Pollard p-1, built lazily: chunk i is the
    product of p**e over primes p in (100, 300, 1000, 3000] ranges,
    with p**e the largest power of p below 2**31, so any factor whose
    p-1 is 3000-smooth divides the accumulated exponent."""
    global _pm1_chunks
    if _pm1_chunks is None:
        chunks = []
        lo = 0
        for hi in (100, 300, 1000, 3000):
            terms = []
            for p in _PRIMES_3000:
                if lo < p <= hi:
                    q = p
                    while q * p < 1 << 31:
                        q *= p
                    terms.append(q)
            chunks.append(prod(terms))
            lo = hi
        _pm1_chunks = chunks
    return _pm1_chunks


def split(m):
    """Return a nontrivial factor of composite m."""
    gen = rho(m)
    try:
        next(gen)
    except StopIteration as done:
        return done.value
    if m.bit_length() >= 50:
        x = 2
        for chunk in pm1_chunks():
            x = pow(x, chunk, m)
            g = gcd(x - 1, m)
            if 1 < g < m:
                gen.close()
                return g
            if g == m:
                break
    try:
        while True:
            next(gen)
    except StopIteration as done:
        return done.value


def factor(x):
    """Sorted prime factors of x, with multiplicity."""
    out = []
    n = x
    g = gcd(n, PRIMORIAL)
    if g > 1:
        for p in PRIMES:
            if g % p == 0:
                while n % p == 0:
                    out.append(p)
                    n //= p
                while g % p == 0:
                    g //= p
                if g == 1:
                    break
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if m < 1000000:
            # No factor <= 1000 remains, so a leftover below 10**6
            # (product of two such factors would exceed it) is prime.
            out.append(m)
            continue
        r = isqrt(m)
        if r * r == m:
            stack.append(r)
            stack.append(r)
            continue
        r = round(cbrt(m))
        if r * r * r == m:
            stack.extend((r, r, r))
            continue
        if is_prime(m):
            out.append(m)
            continue
        d = split(m)
        stack.append(d)
        stack.append(m // d)
    out.sort()
    return out


def main():
    name = [f for f in os.listdir("/input") if f.endswith(".in")][0]
    with open("/input/" + name, "rb") as fh:
        nums = list(map(int, fh.read().split()))
    cache = {}
    lines = []
    for x in nums[1 : 1 + nums[0]]:
        line = cache.get(x)
        if line is None:
            line = " ".join(map(str, factor(x)))
            cache[x] = line
        lines.append(line)
    with open("/output/" + name[:-3] + ".out", "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
