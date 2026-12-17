"""Divisor Sum Sprint: sigma(X) for up to 128 integers below 2^62.

Reads N then N integers from the single file in /input (or
$MAKEFUN_INPUT_DIR) and writes one divisor sum per line to the matching
file in /output (or $MAKEFUN_OUTPUT_DIR).

Method: trial division by the primes below 1000, a deterministic
Miller-Rabin test for 64-bit integers, and Pollard's rho with Brent's
cycle search for whatever is left. Sigma is the product over prime
powers p^e of (p^(e+1) - 1) / (p - 1), in exact Python integers.
"""

import os
import sys
from math import gcd, isqrt

SMALL_PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67,
    71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149,
    151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229,
    233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313,
    317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409,
    419, 421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499,
    503, 509, 521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601,
    607, 613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683, 691,
    701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773, 787, 797, 809,
    811, 821, 823, 827, 829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907,
    911, 919, 929, 937, 941, 947, 953, 967, 971, 977, 983, 991, 997,
)

# Product of SMALL_PRIMES: one gcd against it finds every small factor.
PRIMORIAL = 1
for _p in SMALL_PRIMES:
    PRIMORIAL *= _p


def _primes_upto(limit):
    bs = bytearray(b"\x01") * (limit + 1)
    bs[0] = 0
    bs[1] = 0
    for i in range(2, isqrt(limit) + 1):
        if bs[i]:
            bs[i * i:limit + 1:i] = b"\x00" * ((limit - i * i) // i + 1)
    return [i for i in range(limit + 1) if bs[i]]


# Primes from 1009 to 10000 and their product. A second gcd against
# this, paid only for numbers already known composite, strips mid-size
# factors (the 1000-to-100000 primes the brief mixes in) without a
# Pollard search.
MID_PRIMES = tuple(p for p in _primes_upto(10000) if p > 1000)
MID_PRIMORIAL = 1
for _p in MID_PRIMES:
    MID_PRIMORIAL *= _p

# Deterministic Miller-Rabin bases for every n < 2^64.
MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic primality for n < 2^64.

    Small n use the first-prime base sets whose published bounds cover
    them, so most numbers need fewer modular exponentiations.
    """
    if n < 2:
        return False
    if n & 1 == 0:
        return n == 2
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 25326001:
        bases = (2, 3, 5)
    elif n < 3215031751:
        bases = (2, 3, 5, 7)
    elif n < 4294967296:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        bases = MR_BASES
    nm1 = n - 1
    for a in bases:
        if a >= n:
            a %= n
            if a < 2:
                continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == nm1:
                break
        else:
            return False
    return True


def pollard_brent(n, _gcd=gcd):
    """Return a nontrivial factor of the composite n (Brent's rho).

    The polynomial constant and start come from a SplitMix64 hash of n,
    so numbers built to defeat x^2 + 1 from 2 do not defeat this, while
    every run still does exactly the same work. Differences are batched
    256 at a time into one gcd, with the product reduced every 8 steps.
    """
    if n & 1 == 0:
        return 2
    z = (n + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
    z ^= z >> 31
    c = 1 + z % 1000003
    y_start = 2 + (z >> 20) % (n - 3)
    while True:
        y = y_start
        r = 1
        q = 1
        g = 1
        while g == 1:
            x = y
            full = r >> 3
            for _ in range(full):
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
            for _ in range(r - (full << 3)):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = 256 if 256 < r - k else r - k
                full = lim >> 3
                for _ in range(full):
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    q %= n
                for _ in range(lim - (full << 3)):
                    y = (y * y + c) % n
                    q *= x - y
                q %= n
                g = _gcd(q, n)
                k += 256
            r <<= 1
            if r > 4194304:
                break
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = _gcd(x - ys, n)
            if g == n:
                c += 1
                continue
        if g == 1:
            c += 1
            continue
        return g


def factor_into(n, out, _isqrt=isqrt):
    """Add the prime factorization of n >= 1 into dict out.

    n is coprime to SMALL_PRIMES on entry (sigma strips them first) and
    every piece below keeps that property. Perfect squares and cubes
    are split by exact integer roots, close prime pairs by a short
    Fermat probe, and the rest by Pollard-Brent.
    """
    while n > 1:
        r = _isqrt(n)
        if r * r == n:
            sub = {}
            factor_into(r, sub)
            for p, e in sub.items():
                out[p] = out.get(p, 0) + 2 * e
            return
        if is_prime(n):
            out[n] = out.get(n, 0) + 1
            return
        # Strip mid-size prime factors with one more primorial gcd.
        g = gcd(n, MID_PRIMORIAL)
        if g > 1:
            for p in MID_PRIMES:
                if p * p > g:
                    break
                if g % p == 0:
                    e = 0
                    while n % p == 0:
                        n //= p
                        e += 1
                    out[p] = out.get(p, 0) + e
                    while g % p == 0:
                        g //= p
                    if g == 1:
                        break
            if g > 1:
                e = 0
                while n % g == 0:
                    n //= g
                    e += 1
                out[g] = out.get(g, 0) + e
            continue
        # Perfect cube? The float root only proposes a candidate; the
        # integer comparisons around it decide.
        cr = int(n ** (1.0 / 3.0))
        while (cr + 1) * (cr + 1) * (cr + 1) <= n:
            cr += 1
        while cr * cr * cr > n:
            cr -= 1
        if cr * cr * cr == n:
            sub = {}
            factor_into(cr, sub)
            for p, e in sub.items():
                out[p] = out.get(p, 0) + 3 * e
            return
        # Fermat probe: splits a product of two close primes at once.
        a = r + 1
        d = 0
        for _ in range(64):
            b2 = a * a - n
            b = _isqrt(b2)
            if b * b == b2:
                d = a - b
                break
            a += 1
        if d <= 1:
            d = pollard_brent(n)
        factor_into(d, out)
        n //= d


def _sigma_prime_power(p, e):
    if e == 1:
        return p + 1
    return (pow(p, e + 1) - 1) // (p - 1)


def sigma(x, _gcd=gcd):
    n = x
    result = 1
    g = _gcd(n, PRIMORIAL)
    if g > 1:
        for p in SMALL_PRIMES:
            if p * p > g:
                break
            if g % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                result *= _sigma_prime_power(p, e)
                while g % p == 0:
                    g //= p
                if g == 1:
                    break
        if g > 1:
            # g is a prime at most 997 left after smaller ones divided out.
            e = 0
            while n % g == 0:
                n //= g
                e += 1
            result *= _sigma_prime_power(g, e)
    if n == 1:
        return result
    # A prime remainder (the common case) needs no factorization dict;
    # the isqrt guard keeps prime squares on the factoring path.
    r = isqrt(n)
    if r * r != n and is_prime(n):
        return result * (n + 1)
    fac = {}
    factor_into(n, fac)
    for p, e in fac.items():
        result *= _sigma_prime_power(p, e)
    return result


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    count = nums[0]
    cache = {}
    lines = []
    for x in nums[1:1 + count]:
        v = cache.get(x)
        if v is None:
            v = sigma(x)
            cache[x] = v
        lines.append(str(v))
    return ("\n".join(lines) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    try:
        names = os.listdir(in_dir)
    except OSError:
        names = []
    inputs = sorted(name for name in names if name.endswith(".in"))
    if inputs:
        os.makedirs(out_dir, exist_ok=True)
        for name in inputs:
            with open(os.path.join(in_dir, name), "rb") as f:
                data = f.read()
            out = solve(data)
            with open(os.path.join(out_dir, name[:-3] + ".out"), "wb") as f:
                f.write(out)
    else:
        data = sys.stdin.buffer.read()
        if data:
            sys.stdout.buffer.write(solve(data))


if __name__ == "__main__":
    main()
