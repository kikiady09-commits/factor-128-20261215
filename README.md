# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/kikiady09-commits/factor-128-20261215/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/kikiady09-commits/factor-128-20261215/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Factors up to 128 integers below 2^62 into primes, in pure Python 3.13
with no dependencies. Entry for the make.fun bounty above.

How it stays fast:

- One gcd against the primorial of the primes below 1000 strips every
  small factor at once; a leftover below 1000^2 is then prime.
- An exact square check splits prime squares instantly.
- Deterministic Miller-Rabin with the smallest published base set for
  the size of each number (Sinclair's seven bases below 2^64), so
  strong pseudoprimes and Carmichael numbers are caught.
- Pollard's rho with Brent's cycle search and a batched gcd, run on
  all remaining composites packed together modulo their product: one
  Python loop drives every number at once while the big-integer
  arithmetic runs in C, and split numbers leave the pack without
  losing the others' progress.

The program reads the single case file in `/input` (`MAKEFUN_INPUT_DIR`
under grade-local) and writes prime factors, one line per integer in
non-decreasing order, to `/output/<id>.out` (`MAKEFUN_OUTPUT_DIR`).
With no input file present it reads stdin and writes stdout instead:

```
$ printf '3\n360\n999999937\n1000000016000000063\n' | python3 main.py
2 2 2 3 3 5
999999937
1000000007 1000000009
```

Run: `python3 main.py`
