#!/usr/bin/env python3
"""Sum of all positive divisors (sigma) for up to 128 big integers.

Every input X satisfies 2 <= X < 2**62 and each test must finish well
inside 0.75 seconds, Python start included, so the whole design is
aimed at spending time only where a number is genuinely hard:

  1. Trial-divide by the small primes up to 47.  That strips every
     smooth part (the highly composite numbers, the prime powers of
     small primes, the small factor of a small-times-large product)
     for a handful of cheap remainders.  Going further is pointless:
     a leftover factor of at most 1000 is found by Pollard's rho in
     about sqrt(1000) ~ 32 steps, less than trial-dividing every
     prime up to 1000 would cost on the many prime inputs.
  2. Prove primality of what is left with a deterministic
     Miller-Rabin test.  Below 3.4e14 a few small prime bases are
     proven enough; above that Sinclair's seven bases decide every
     number below 2**64, so the strong pseudoprimes and Carmichael
     numbers in the tests are still judged composite.  A prime
     leftover contributes a factor (p + 1) and is done.
  3. Split a composite leftover that is a perfect square or cube
     directly through its exact root: prime squares above 2**28 and
     cubes are named test kinds, and a root costs one isqrt instead
     of thousands of rho steps.
  4. Split anything else with Pollard's rho in Brent's form,
     batching the gcd every 128 steps.  The polynomial constant
     walks 1, 2, 3, ... so a number on which x*x + 1 closes its
     cycle without a factor (a named test kind) simply restarts
     with the next constant instead of looping forever.

Sigma is then the product over prime powers p**e of
(p**(e+1) - 1) / (p - 1), kept in Python's exact integers because
the sum can pass both 2**63 and 2**64.  Repeated inputs are answered
from a cache.  Everything is deterministic: the same input always
writes the same bytes.
"""

import os
from math import cbrt, gcd, isqrt

# The primes up to 47, written out so no sieve runs at start-up.
# Fifteen remainders per number is the whole trial-division budget;
# see point 1 in the module docstring for why it stops here.
SMALL_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)

# Deterministic Miller-Rabin base sets, by size.  The first prime
# bases are proven exact below the thresholds used in is_prime();
# Sinclair's seven bases are proven exact below 2**64, which covers
# every X this bounty allows (X < 2**62).  Using the small sets where
# they suffice saves several modular exponentiations per prime.
SMALL_BASES = (2, 3, 5, 7, 11, 13, 17)
SINCLAIR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Exact primality for n < 2**64 (deterministic Miller-Rabin)."""
    # Trial division has already removed every factor up to 47, so
    # here n is odd, not divisible by 3, 5, ... and at least 53 --
    # but keep the small cases correct anyway for safety.
    if n < 2:
        return False
    # Write n - 1 = d * 2**s with d odd; the squaring chain of each
    # base is then checked against 1 and n - 1 in the usual way.
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    # Pick the cheapest base set proven for this size: the first
    # five primes decide everything below 2,152,302,898,747, the
    # first seven decide everything below 341,550,071,728,321, and
    # Sinclair's set decides everything below 2**64.  Mid-sized
    # primes are common in the tests, so the two saved bases on
    # the smallest tier are worth having.
    if n < 2152302898747:
        bases = SMALL_BASES[:5]
    elif n < 341550071728321:
        bases = SMALL_BASES
    else:
        bases = SINCLAIR_BASES
    for a in bases:
        a %= n
        if a == 0:
            # The base is a multiple of n itself; it says nothing.
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        # Square up to s - 1 more times looking for n - 1.  If it
        # never appears, n is certainly composite -- this is the
        # step a Fermat test or a too-small base set gets wrong on
        # the pseudoprime numbers the tests deliberately include.
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def pollard_brent(n):
    """Return a nontrivial factor of the composite n.

    Brent's cycle search on f(y) = y*y + c, with the differences
    multiplied together and one gcd taken every 128 steps: the gcd
    is the expensive part, the modular multiplications are not.
    The constant c starts at 1 and increases on every restart, so
    the inputs where x*x + 1 from 2 ends without a factor are split
    by x*x + 2 instead.  No randomness anywhere: two runs of the
    same test write byte-identical answers.
    """
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        # One attempt with this constant.  y walks the sequence,
        # x is the snapshot Brent compares against, r is the
        # current block length (doubling), q accumulates the
        # product of differences inside a block, and g is the gcd
        # that ends the attempt when it finds a factor.
        y = 2
        r = 1
        g = 1
        x = ys = 0
        while g == 1:
            x = y
            # Advance y by r steps to the end of this block.
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            q = 1
            # Walk the block again in batches of 128, folding each
            # difference (x - y) into q and taking one gcd per
            # batch.  A negative difference is fine: the product is
            # reduced mod n and gcd ignores the sign.
            while k < r and g == 1:
                ys = y
                batch = r - k
                if batch > 128:
                    batch = 128
                for _ in range(batch):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += batch
            r <<= 1
        if g == n:
            # The batch caught both factors at once (or x met y
            # exactly).  Replay the last batch one step at a time
            # from its saved start ys to isolate a single factor.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        # Even the replay only found n itself: this constant is
        # unlucky for this n, so restart with the next one.
        c += 1


def factor_into(n, out):
    """Append the prime factors of n (with multiplicity) to out.

    n has no factor up to 47 left when this is first called, and
    the parts produced by splitting only get smaller, so the same
    holds at every level.  The order of the factors does not
    matter; sigma() counts exponents from the collected list.
    """
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    # Perfect squares first: a prime square above 2**28 is a named
    # hard case, and isqrt settles it instantly.  Factoring the
    # root twice also handles fourth powers and squares of
    # products, with exponents counted later from the duplicates.
    root = isqrt(n)
    if root * root == n:
        factor_into(root, out)
        factor_into(root, out)
        return
    # Perfect cubes next, for the prime-cube cases above 1000**3.
    # Smaller cubes need no shortcut: rho finds a factor below
    # 1000 in a few dozen steps at most.  The float cube root of a
    # number below 2**62 is within a step or two of the true root
    # (the root itself is below 2**21, exactly representable), so
    # nudge it to exactness with integer checks and only trust it
    # when the cube matches n exactly.
    if n > 1000000000:
        root = int(cbrt(n))
        while (root + 1) ** 3 <= n:
            root += 1
        while root ** 3 > n:
            root -= 1
        if root ** 3 == n:
            factor_into(root, out)
            factor_into(root, out)
            factor_into(root, out)
            return
    # The general case: split once with Pollard-Brent and recurse
    # on both parts.  Neither part is assumed prime -- each goes
    # through the same primality proof, which is what keeps a
    # product of three or four mid-sized primes correct.
    d = pollard_brent(n)
    factor_into(d, out)
    factor_into(n // d, out)


def sigma(x):
    """Sum of all positive divisors of x, 1 and x included."""
    factors = []
    n = x
    # Strip the small primes, recording each occurrence so the
    # exponent of every small prime is exact.  Stop early when
    # p*p passes what is left: the leftover is then 1 or prime.
    for p in SMALL_PRIMES:
        if p * p > n:
            break
        while n % p == 0:
            factors.append(p)
            n //= p
        if n == 1:
            break
    # Whatever remains has no factor up to 47; factor it fully.
    if n > 1:
        factor_into(n, factors)
    # Count exponents and multiply the geometric sums.  For e == 1
    # the term is just p + 1; the general term (p**(e+1) - 1) //
    # (p - 1) is exact integer arithmetic, so sums past 2**64 --
    # which the large-sum tests include -- come out right.
    factors.sort()
    total = 1
    i = 0
    while i < len(factors):
        p = factors[i]
        e = 1
        i += 1
        while i < len(factors) and factors[i] == p:
            e += 1
            i += 1
        if e == 1:
            total *= p + 1
        else:
            total *= (p ** (e + 1) - 1) // (p - 1)
    return total


def main():
    # The grader mounts one test: the only .in file in the input
    # directory, answered by the matching .out file in the output
    # directory.  grade-local passes those directories through the
    # environment instead of mounting /input and /output, so read
    # the variables first and fall back to the mounted paths.
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    # Line 1 is N; the next N integers are the questions, in order.
    # Splitting on whitespace is safe because the format promises
    # plain decimal lines with no spaces or signs inside a number.
    count = int(data[0])
    answers = []
    cache = {}
    for token in data[1:1 + count]:
        x = int(token)
        # The same X may appear more than once; never factor twice.
        got = cache.get(x)
        if got is None:
            got = sigma(x)
            cache[x] = got
        answers.append(str(got))
    # One answer per line, plain decimal, trailing newline kept.
    out_name = name[:-3] + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(answers))
        fh.write("\n")


if __name__ == "__main__":
    main()
