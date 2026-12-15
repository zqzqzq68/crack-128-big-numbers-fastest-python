# crack-128-big-numbers-fastest-python

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/zqzqzq68/crack-128-big-numbers-fastest-python/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/zqzqzq68/crack-128-big-numbers-fastest-python/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

A fast pure-Python factorer for batches of up to 128 integers below
2^62. Small factors up to 5000 are removed with a few C-level gcds
against primorial chunks instead of a trial-division loop, primality
is decided by deterministic Miller-Rabin (fewer bases in the small
ranges where they are proven, the seven bases that decide every
integer below 2^64 otherwise), and composite remainders are split
by Brent's Pollard rho with batched gcds, a few Fermat steps for
close factors, an exact square check, and Pollard p-1 stages
evaluated by the built-in modular exponentiation once rho has shown
the smallest factor is not small. Repeated inputs are answered from
a cache.

## Run it

```sh
python3 -P -s main.py
```

The program reads the single case file in `/input` (first line N,
then N integers) and writes one line of prime factors per integer,
in non-decreasing order, to the matching file in `/output`.

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
