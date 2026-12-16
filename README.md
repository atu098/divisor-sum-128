[![make.fun · u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![rank](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/atu098/divisor-sum-128/rank.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![reward](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/atu098/divisor-sum-128/reward.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)

Fastest-Python entry for the make.fun bounty "128 Big Numbers Divisor
Sum": the sum of all positive divisors of up to 128 integers below
2^62, one exact answer per line.

`main.py` (standard library only) reads the single file in `/input`
(or `$MAKEFUN_INPUT_DIR`) and writes the matching `.out` file to
`/output` (or `$MAKEFUN_OUTPUT_DIR`). It trial-divides by the primes
up to 47, proves primality with deterministic Miller-Rabin bases for
the size (Sinclair's seven bases below 2^64), splits perfect squares
and cubes through their exact roots, and splits the remaining
composites with Pollard's rho (Brent cycle search, a gcd every 128
steps, the polynomial constant walking up on restart). Sigma is the
product of the prime-power geometric sums in exact integer
arithmetic, so answers past 2^64 stay correct.
