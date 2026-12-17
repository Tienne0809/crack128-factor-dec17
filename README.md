# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Tienne0809/crack128-factor-dec17/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Tienne0809/crack128-factor-dec17/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

An entry for the [make.fun](https://make.fun) bounty
**Crack 128 Big Numbers: Fastest Python Factorer**.

`main.py` (Python 3.13, standard library only) reads the single case file in
`/input`: a count N (1 to 128) followed by N integers, each between 2 and
2^62 - 1. It writes one line per integer to the matching file in `/output`,
listing the prime factors in non-decreasing order separated by single spaces.
With no `/input` directory it reads stdin and writes stdout instead, so the
public sample can be piped in locally:

```text
3
360
999999937
1000000016000000063
```

produces

```text
2 2 2 3 3 5
999999937
1000000007 1000000009
```

## How it works

- Strip prime factors up to 47 by trial division; smooth numbers and small
  leftovers finish here.
- Decide primality with the seven-base Miller-Rabin set
  (2, 325, 9375, 28178, 450775, 9780504, 1795265022), which is exact for
  every integer below 2^64, so strong pseudoprimes and Carmichael numbers
  are judged correctly.
- For composites, strip further prime factors up to 1000, split perfect
  squares by their root, and split what remains with Pollard's rho using
  Brent's cycle search and a batched gcd every 128 steps. Starts are drawn
  from a deterministic generator seeded by the number itself, so repeated
  runs write identical bytes.
- Repeated inputs are answered from a cache; input and output move as single
  byte strings to keep overhead low.

## License

MIT, see `LICENSE`.
