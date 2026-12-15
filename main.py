"""Factor up to 128 integers below 2^62 into primes, fast in pure Python.

Strategy, cheapest test first:
  1. Batch-gcd against the primorial of the primes <= 1000 strips every
     small factor in one C-level gcd (instead of a Python trial-division
     loop over 168 primes).
  2. An isqrt check catches prime squares (and every even power) at once.
  3. Deterministic Miller-Rabin decides primality: bases (2, 7, 61) below
     4,759,123,141, the first five primes below 2,152,302,898,747, and the
     known seven-base set that decides every integer below 2^64 above that.
  4. A cube-root check catches prime cubes before rho has to.
  5. Composites get one more batch-gcd, against the product of the primes
     in (1000, 10000], so a mid-sized factor never reaches rho.
  6. What is left has two large prime factors: Pollard's rho with Brent's
     cycle search, gcd batched every 256 steps (the measured optimum:
     fewer gcds against the average half-batch of overshoot once a
     collision lands inside a batch), the product of differences reduced
     mod n only every 4 steps, inner loops unrolled.  Seeds are fixed
     (start 2, polynomial x^2 + c for c = 1, 2, ...), so two runs write
     identical bytes.

Input: the single /input/<id>.in file (MAKEFUN_INPUT_DIR overrides the
directory); output: /output/<id>.out (MAKEFUN_OUTPUT_DIR overrides).
With no input directory present, falls back to stdin/stdout for the
brief's sample check.
"""

import os
from math import gcd, isqrt


def _sieve(limit):
    bs = bytearray(b"\x01") * (limit + 1)
    bs[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if bs[i]:
            step = bs[i * i:limit + 1:i]
            bs[i * i:limit + 1:i] = b"\x00" * len(step)
    return [i for i in range(2, limit + 1) if bs[i]]


def _prod_tree(xs):
    xs = list(xs)
    while len(xs) > 1:
        xs = [xs[i] * xs[i + 1] if i + 1 < len(xs) else xs[i]
              for i in range(0, len(xs), 2)]
    return xs[0]


_PRIMES = _sieve(10000)
_SMALL = [p for p in _PRIMES if p <= 1000]          # primes <= 1000
_MID = [p for p in _PRIMES if p > 1000]             # primes in (1000, 10000]
_PRIMORIAL = _prod_tree(_SMALL)                     # product of _SMALL
_MIDORIAL = _prod_tree(_MID)                        # product of _MID


def _extract(g, primes):
    """Distinct prime factors of squarefree g, all drawn from `primes`.

    Trial division with an early stop: once p*p exceeds what is left,
    the remainder (if any) is itself prime.
    """
    out = []
    for p in primes:
        if p * p > g:
            break
        if g % p == 0:
            out.append(p)
            g //= p
            if g == 1:
                return out
    if g > 1:
        out.append(g)
    return out


def _is_prime(m):
    """Deterministic Miller-Rabin; caller guarantees m > 1000, no factor
    <= 1000 (so m is odd and coprime to every small base)."""
    d = m - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if m < 4759123141:
        bases = (2, 7, 61)
    elif m < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    # Every base above is < m in its tier (m > 1000 here, and the magic
    # set only runs for m >= 2,152,302,898,747), so no base reduction
    # or zero-base guard is needed.
    for a in bases:
        x = pow(a, d, m)
        if x == 1 or x == m - 1:
            continue
        for _ in range(s - 1):
            x = x * x % m
            if x == m - 1:
                break
        else:
            return False
    return True


def _rho(n):
    """A nontrivial factor of composite n (no factor <= 10000)."""
    _gcd = gcd
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        while g == 1:
            x = y
            i = r
            while i >= 4:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                i -= 4
            while i:
                y = (y * y + c) % n
                i -= 1
            k = 0
            while k < r and g == 1:
                ys = y
                m = 256 if r - k > 256 else r - k
                i = m
                while i >= 4:
                    y = (y * y + c) % n
                    q *= (x - y)
                    y = (y * y + c) % n
                    q *= (x - y)
                    y = (y * y + c) % n
                    q *= (x - y)
                    y = (y * y + c) % n
                    q *= (x - y)
                    q %= n
                    i -= 4
                while i:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    i -= 1
                g = _gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = _gcd(x - ys, n)
            if g == n:
                c += 1
                continue
        return g


def _factor(n):
    """Sorted prime factors of n with multiplicity, as a list."""
    out = []
    g = gcd(n, _PRIMORIAL)
    if g > 1:
        for p in _extract(g, _SMALL):
            while n % p == 0:
                out.append(p)
                n //= p
        if n == 1:
            out.sort()
            return out
    # Stack items are (m, stage2_done): m has no prime factor <= 1000,
    # and if stage2_done, none in (1000, 10000] either.
    stack = [(n, False)]
    while stack:
        m, done = stack.pop()
        r = isqrt(m)
        if r * r == m:
            stack.append((r, done))
            stack.append((r, done))
            continue
        if _is_prime(m):
            out.append(m)
            continue
        c = round(m ** (1 / 3))
        for cand in (c - 1, c, c + 1):
            if cand > 1 and cand * cand * cand == m:
                stack.append((cand, done))
                stack.append((cand, done))
                stack.append((cand, done))
                break
        else:
            if not done:
                g = gcd(m, _MIDORIAL)
                if g > 1:
                    for p in _extract(g, _MID):
                        while m % p == 0:
                            out.append(p)
                            m //= p
                    if m > 1:
                        stack.append((m, True))
                    continue
            d = _rho(m)
            stack.append((d, True))
            stack.append((m // d, True))
    out.sort()
    return out


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    if os.path.isdir(in_dir):
        for entry in sorted(os.listdir(in_dir)):
            if entry.endswith(".in"):
                name = entry
                break
    if name is not None:
        with open(os.path.join(in_dir, name), "rb") as f:
            data = f.read()
    else:
        data = os.read(0, 1 << 20)
    nums = data.split()
    count = int(nums[0])
    cache = {}
    lines = []
    for tok in nums[1:1 + count]:
        x = int(tok)
        line = cache.get(x)
        if line is None:
            line = " ".join(map(str, _factor(x)))
            cache[x] = line
        lines.append(line)
    text = ("\n".join(lines) + "\n").encode()
    if name is not None:
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, name[:-3] + ".out"), "wb") as f:
            f.write(text)
    else:
        os.write(1, text)


if __name__ == "__main__":
    main()
