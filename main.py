"""Factor up to 128 integers below 2^62 into primes, as fast as possible.

Reads the single case file in /input and writes the answers to the matching
file in /output (falls back to stdin/stdout when /input is absent, so the
public sample can be piped in locally).

Method: strip prime factors up to 47, decide primality with a deterministic
Miller-Rabin set chosen by size (the seven-base set that is exact below
2^64 for large numbers, smaller proven sets below their bounds), strip
further prime factors up to 1000, then split the composite remainders that
are left with Pollard's rho using Brent's cycle search.

The rho search runs on several remainders at once. Their product N is
formed and the polynomial iteration y -> y^2 + 1 is run modulo N; the
residue of y modulo each remainder evolves exactly as it would in a
separate search on that remainder, but one big-integer multiply-mod in C
advances every lane at once instead of one Python loop iteration per
lane. A gcd of the accumulated product of (x - y) terms against N, every
512 steps, reveals when any lane has collided modulo one of its prime
factors; that lane is isolated with a gcd against its own remainder,
removed from the product, and the search continues on the rest. A lane
the packed search does not split falls back to a plain Brent search on
its own. Perfect squares are split by their root.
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
_BASES_SMALL = (2, 7, 61)
_BASES_MID = (2, 3, 5, 7, 11)
_MASK64 = (1 << 64) - 1
_GROUP = 8
_BATCH = 512


def _is_prime(n):
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 4759123141:
        bases = _BASES_SMALL
    elif n < 2152302898747:
        bases = _BASES_MID
    else:
        bases = _BASES
    for a in bases:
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
                lim = _BATCH if r - k > _BATCH else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                if g != 1:
                    break
                k += _BATCH
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                continue
        return g


def _packed_rho(lanes):
    """Split as many composite lanes as possible in one packed search.

    Returns a dict mapping each split lane to a nontrivial factor of it.
    Lanes missing from the dict are left to the caller's fallback.
    """
    lanes = list(lanes)
    result = {}
    if not lanes:
        return result
    modulus = 1
    for n in lanes:
        modulus *= n
    y = 2
    q = 1
    r = 1
    while lanes and r <= (1 << 19):
        x = y
        for _ in range(r):
            y = (y * y + 1) % modulus
        k = 0
        while k < r and lanes:
            ys = y
            lim = _BATCH if r - k > _BATCH else r - k
            for _ in range(lim):
                y = (y * y + 1) % modulus
                q = q * (x - y) % modulus
            if gcd(q, modulus) > 1:
                remaining = []
                for n in lanes:
                    g = gcd(q % n, n)
                    if g == 1:
                        remaining.append(n)
                    elif g < n:
                        result[n] = g
                    else:
                        # Both factors collided in this batch: replay it
                        # on this lane alone to isolate one of them.
                        yy = ys % n
                        xx = x % n
                        for _ in range(lim):
                            yy = (yy * yy + 1) % n
                            g = gcd(xx - yy, n)
                            if g > 1:
                                if g < n:
                                    result[n] = g
                                break
                lanes = remaining
                if lanes:
                    modulus = 1
                    for n in lanes:
                        modulus *= n
                    y %= modulus
                    x %= modulus
                    q = 1
            k += _BATCH
        r <<= 1
    return result


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    values = nums[1 : 1 + nums[0]]
    factors = {v: [] for v in set(values)}
    stack = []

    def classify(value, n):
        """Append every prime factor of n that is cheap to find; queue the
        composite remainder, if any, for the rho search."""
        for p in _SMALL:
            if p * p > n:
                break
            while n % p == 0:
                factors[value].append(p)
                n //= p
            if n == 1:
                return
        if n == 1:
            return
        if n < 2209:  # 47^2: nothing left to divide it, so it is prime
            factors[value].append(n)
            return
        if _is_prime(n):
            factors[value].append(n)
            return
        for p in _REST:
            if p * p > n:
                break
            while n % p == 0:
                factors[value].append(p)
                n //= p
            if n == 1:
                return
        if n == 1:
            return
        if _is_prime(n):
            factors[value].append(n)
            return
        root = isqrt(n)
        if root * root == n:
            classify(value, root)
            classify(value, root)
            return
        stack.append((value, n))

    for value in factors:
        classify(value, value)
    while stack:
        pending = stack
        stack = []
        uniq = []
        seen = set()
        for _, n in pending:
            if n not in seen:
                seen.add(n)
                uniq.append(n)
        splits = {}
        for i in range(0, len(uniq), _GROUP):
            splits.update(_packed_rho(uniq[i : i + _GROUP]))
        for value, n in pending:
            d = splits.get(n)
            if d is None:
                d = _rho(n)
            classify(value, d)
            classify(value, n // d)
    lines = []
    for value in values:
        found = factors[value]
        found.sort()
        lines.append(" ".join(map(str, found)))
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
