# Divisor Sum Sprint: Fastest Python

[![make.fun bounty](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/cryoras/makefun-divisor-sum-dec20/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/cryoras/makefun-divisor-sum-dec20/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Reads the single case file in `/input`, factors each integer up to
2^62 - 1, and writes the exact sum of its positive divisors to the
matching file in `/output`, one answer per line.

The factorisation strips prime factors up to 1000 with one batch gcd
against their primorial, decides primality with deterministic
Miller-Rabin bases for 64-bit inputs, splits perfect squares by their
root, and factors the rest with Brent's Pollard rho. While rho runs on
a hard composite it pauses at growing intervals for staged Pollard
p-1 attempts (bounds 1000, 3000, 10000) computed with the built-in
modular exponentiation, which catches factors whose order modulo the
factor is smooth long before rho would collide.

## Run

```sh
python3 -P -s main.py
```

Standard library only. The program reads `/input/<id>.in` and writes
`/output/<id>.out`.

Built for make.fun.
