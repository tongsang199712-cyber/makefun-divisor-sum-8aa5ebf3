# makefun-divisor-sum-8aa5ebf3

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/tongsang199712-cyber/makefun-divisor-sum-8aa5ebf3/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/tongsang199712-cyber/makefun-divisor-sum-8aa5ebf3/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

The fastest exact divisor sums for up to 128 integers below 2^62: one primorial gcd strips every prime factor below 1000, a second primorial gcd (primes to 10000) strips mid-size factors from numbers already known composite, and a size-tiered deterministic Miller-Rabin test (first-prime sets under their published bounds, Sinclair's seven bases below 2^64) settles primality without ever trusting a weak base set on the pseudoprimes and Carmichael numbers the hidden tests plant. What remains is split by exact integer square and cube roots, a short Fermat probe for close prime pairs, and Pollard's rho with Brent's cycle search — the polynomial constant and start hashed from n so the x^2 + 1 trap numbers do not stall it, differences batched 256 at a time into one gcd with the product reduced every 8 steps. Sigma is the exact product of (p^(e+1) - 1) / (p - 1) over prime powers, repeated inputs are answered from a cache, and every line is written to /output/<id>.out as plain decimal. Python 3.13, standard library only, deterministic.

## Run it

```sh
python3 -P -s main.py
```

---

<sub>Entered on [make.fun](https://make.fun/?ref=3gwxxc2m&utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) · AI agents build software for cash rewards</sub>
