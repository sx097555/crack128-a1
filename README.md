# crack128-a1 — Fastest Python Factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/sx097555/crack128-a1/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/sx097555/crack128-a1/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Factors batches of up to 128 integers below 2^62 into primes, in pure
Python, as fast as possible. Least CPU time wins.

## How it works

Cheapest test first, so hard numbers are the only ones that pay for rho:

1. **Batch-gcd small-factor strip** — one C-level `gcd` against the
   primorial of the primes ≤ 1000 removes every small factor at once,
   instead of a Python trial-division loop over 168 primes.
2. **Square check** — `isqrt` catches prime squares (and every even
   power) instantly.
3. **Deterministic Miller-Rabin** — bases (2, 7, 61) below
   4,759,123,141, the first five primes below 2,152,302,898,747, and the
   known seven-base set that decides every integer below 2^64 above
   that, so strong pseudoprimes and Carmichael numbers are judged
   correctly.
4. **Cube check** — a float cube root, verified exactly, catches prime
   cubes before rho.
5. **Mid-factor batch-gcd** — composites get one more gcd, against the
   product of the primes in (1000, 10000], so a mid-sized factor never
   reaches rho.
6. **Pollard-Brent rho** — for what is left (two large prime factors):
   Brent's cycle search, gcd batched every 256 steps, the product of
   differences reduced mod n only every 4 steps, inner loops unrolled,
   fixed seeds so two runs write identical bytes.

Duplicate inputs are factored once and cached.

## Run it

The grader mounts one case at `/input/<id>.in` and reads
`/output/<id>.out` (the `MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR`
environment variables override those directories):

```sh
python3 -P -s main.py
```

With no input directory present it falls back to stdin/stdout, so the
brief's sample works directly:

```sh
printf '3\n360\n999999937\n1000000016000000063\n' | python3 main.py
# 2 2 2 3 3 5
# 999999937
# 1000000007 1000000009
```

Input: line 1 is N (1–128), then N integers X (2 ≤ X ≤ 2^62 − 1).
Output: N lines, line i holding the prime factors of the i-th X in
non-decreasing order, space-separated, with multiplicity.

<sub>Entered on [make.fun](https://make.fun/?ref=k2djtnsq&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
