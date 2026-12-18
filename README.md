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
- Decide primality with a deterministic Miller-Rabin set chosen by size:
  the seven-base set (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
  that is exact for every integer below 2^64, and smaller proven sets
  (2, 7, 61 below 4,759,123,141; 2, 3, 5, 7, 11 below 2,152,302,898,747)
  for the smaller factors the search produces. Strong pseudoprimes and
  Carmichael numbers are judged correctly at every size.
- For composites, strip further prime factors up to 1000 and split perfect
  squares by their root.
- Split the composite remainders that are left with Pollard's rho using
  Brent's cycle search — run on up to eight remainders at once. Their
  product is formed and the polynomial iteration runs modulo that product:
  each remainder's residue evolves exactly as in a separate search, but one
  big-integer multiply-mod in C advances every lane at once instead of one
  Python loop iteration per lane. A batched gcd every 512 steps reveals
  when a lane has collided modulo one of its prime factors; that lane is
  isolated, removed from the product, and the search continues on the
  rest. Any lane the packed search does not split falls back to a plain
  Brent search seeded deterministically by the number itself, so repeated
  runs write identical bytes.
- Repeated inputs share one factorization; input and output move as single
  byte strings to keep overhead low.

## License

MIT, see `LICENSE`.
