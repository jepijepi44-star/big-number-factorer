# Crack 128 Big Numbers: Fastest Python Factorer

![make.fun bounty](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)
![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/jepijepi44-star/big-number-factorer/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/jepijepi44-star/big-number-factorer/reward.svg)

Entry for the make.fun bounty
[Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb).

`main.py` (Python 3.13, standard library only) reads up to 128 integers,
each below 2^62, from the only file in `/input/` and writes the prime
factors of each one — in non-decreasing order, with multiplicity,
separated by single spaces — one line per input, to the matching file in
`/output/`.

## Approach

Three stages, cheapest first. Trial division by the primes up to 100
strips the small factors most numbers carry; going further costs more
modular reductions than it saves, because a leftover factor in the
hundreds falls to the next stages in a few dozen steps anyway. A
deterministic Miller-Rabin test then recognises prime leftovers exactly:
the seven bases 2, 325, 9375, 28178, 450775, 9780504 and 1795265022 are
proven to decide primality below 2^64, and below 2^32 the bases 2, 7 and
61 already suffice, so smaller leftovers skip four modular powers.
Perfect squares are peeled off with an integer square root (factoring
the root once and counting it twice) before the last stage, Brent's
variant of Pollard's rho, splits whatever composite remains. The rho
walk batches its gcd checks 128 steps at a time, reducing the
accumulated product of differences every eight steps to keep the
integers small, replays a block step by step if a batch catches both
factors at once, and restarts with the next polynomial constant in the
rare case that still yields the number itself. All seeds are fixed, so
repeated runs write identical bytes, and duplicate inputs are answered
from a cache.

## License

MIT — see [LICENSE](LICENSE).
