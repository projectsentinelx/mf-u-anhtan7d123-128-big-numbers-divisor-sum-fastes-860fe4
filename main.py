"""sigma(n), the sum of every divisor, for up to 128 integers below 2**62.

Each X is factored by trial division by the primes below 1000, then a
deterministic Miller-Rabin test (the seven bases that are exact below 2**64),
then Pollard's rho in Brent's form, restarting with another constant when a
cycle closes without a factor.  A perfect square is split by its root first, so
squares cost no rho at all.  sigma is then the product of (p**(e+1) - 1) // (p - 1)
over the prime powers p**e, in exact integers: a sum can pass 2**64.
"""

import os
import sys
from math import gcd, isqrt

BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def sieve(n):
    """Every prime below n."""
    flags = bytearray([1]) * n
    flags[0:2] = b"\x00\x00"
    for i in range(2, isqrt(n - 1) + 1):
        if flags[i]:
            flags[i * i::i] = bytearray(len(range(i * i, n, i)))
    return [i for i in range(n) if flags[i]]


SMALL = sieve(1000)


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in BASES:
        a %= n
        if a < 2:            # a base that is a multiple of n proves nothing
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


def brent(n):
    """A non-trivial factor of odd composite n, by Pollard's rho in Brent's form."""
    c = 1
    while True:
        x = ys = y = 2
        r = g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            q = 1
            while k < r and g == 1:
                ys = y
                for _ in range(min(128, r - k)):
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
        if g != n:
            return g
        c += 1


def factor(n, out):
    """Fill out with the prime exponents of n."""
    for p in SMALL:
        if p * p > n:
            break
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            out[p] = out.get(p, 0) + e
    if n > 1:
        if is_prime(n):
            out[n] = out.get(n, 0) + 1
        elif isqrt(n) ** 2 == n:
            root = isqrt(n)
            sub = {}
            factor(root, sub)
            for p, e in sub.items():
                out[p] = out.get(p, 0) + 2 * e
        else:
            d = brent(n)
            factor(d, out)
            factor(n // d, out)


def sigma(n):
    f = {}
    factor(n, f)
    s = 1
    for p, e in f.items():
        s *= (p ** (e + 1) - 1) // (p - 1)
    return s


def main():
    src_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    dst_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = sorted(f for f in os.listdir(src_dir) if f.endswith(".in"))
    if names:
        name = names[0]
        with open(os.path.join(src_dir, name), "rb") as fh:
            data = fh.read()
        out_path = os.path.join(dst_dir, name[:-3] + ".out")
    else:
        data = sys.stdin.buffer.read()
        out_path = None
    fields = data.split()
    seen = {}
    lines = []
    for tag in fields[1:int(fields[0]) + 1]:
        x = int(tag)
        s = seen.get(x)
        if s is None:
            s = seen[x] = sigma(x)
        lines.append(str(s))
    text = ("\n".join(lines) + "\n").encode()
    if out_path is None:
        sys.stdout.buffer.write(text)
        return
    with open(out_path, "wb") as fh:
        fh.write(text)


main()
