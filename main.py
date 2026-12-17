"""Factor up to 128 integers below 2^62 into primes, as fast as possible.

Reads the single case file in /input and writes the answers to the matching
file in /output (falls back to stdin/stdout when /input is absent, so the
public sample can be piped in locally).

Method: strip prime factors up to 47, decide primality with the seven-base
Miller-Rabin set that is exact below 2^64, strip further prime factors up to
1000, then split what remains with Pollard's rho using Brent's cycle search
and a gcd every 128 steps. Perfect squares are split by their root.
"""
import os
import sys
from math import gcd, isqrt


def _sieve(limit):
    flags = bytearray(b"\x01") * (limit + 1)
    flags[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if flags[i]:
            flags[i * i :: i] = b"\x00" * len(flags[i * i :: i])
    return [i for i in range(limit + 1) if flags[i]]


_PRIMES = _sieve(1000)
_SMALL = tuple(p for p in _PRIMES if p <= 47)
_REST = tuple(p for p in _PRIMES if p > 47)
# Deterministic for every n < 2^64.
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
_MASK64 = (1 << 64) - 1


def _is_prime(n):
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _BASES:
        if a >= n:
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


def _rho(n):
    """Return a nontrivial factor of composite n (Brent's variant)."""
    seed = (n ^ 0x9E3779B97F4A7C15) & _MASK64
    while True:
        seed = (seed * 6364136223846793005 + 1442695040888963407) & _MASK64
        y = seed % (n - 1) + 1
        seed = (seed * 6364136223846793005 + 1442695040888963407) & _MASK64
        c = seed % (n - 1) + 1
        g = 1
        r = 1
        q = 1
        x = y
        ys = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r:
                ys = y
                lim = 128 if r - k > 128 else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                if g != 1:
                    break
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                continue
        return g


def _factor(n, out):
    for p in _SMALL:
        if p * p > n:
            break
        while n % p == 0:
            out.append(p)
            n //= p
        if n == 1:
            return
    if n == 1:
        return
    if n < 2209:  # 47^2: nothing left to divide it, so it is prime
        out.append(n)
        return
    if _is_prime(n):
        out.append(n)
        return
    for p in _REST:
        if p * p > n:
            break
        while n % p == 0:
            out.append(p)
            n //= p
        if n == 1:
            return
    if n == 1:
        return
    if _is_prime(n):
        out.append(n)
        return
    root = isqrt(n)
    if root * root == n:
        _factor(root, out)
        _factor(root, out)
        return
    d = _rho(n)
    _factor(d, out)
    _factor(n // d, out)


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    count = nums[0]
    values = nums[1 : 1 + count]
    cache = {}
    lines = []
    for value in values:
        line = cache.get(value)
        if line is None:
            factors = []
            _factor(value, factors)
            factors.sort()
            line = " ".join(map(str, factors))
            cache[value] = line
        lines.append(line)
    return ("\n".join(lines) + "\n").encode()


def main():
    try:
        names = [name for name in os.listdir("/input") if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join("/input", name), "rb") as handle:
            data = handle.read()
        answer = solve(data)
        os.makedirs("/output", exist_ok=True)
        out_name = name[:-3] + ".out"
        with open(os.path.join("/output", out_name), "wb") as handle:
            handle.write(answer)
    else:
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
