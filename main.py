"""Prime-factor up to 128 integers, each below 2**62.

The work is split three ways.  Trial division by the primes up to 100
strips the small factors that most numbers carry.  A deterministic
Miller-Rabin test then recognises the primes that remain, so no time is
spent trying to split them.  Whatever composite is left goes to Brent's
variant of Pollard's rho, which batches its gcd checks 128 steps at a
time; perfect squares are recognised with an integer square root first,
since rho would otherwise crawl on a squared prime.
"""

from math import gcd, isqrt
from os import environ, listdir, path

# Trial-division primes.  Going further costs more modular reductions
# than it saves: a leftover factor between 100 and 1000 falls to rho in
# a few dozen steps anyway.
SMALL_PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
    67, 71, 73, 79, 83, 89, 97,
)

# Strong Miller-Rabin against these seven bases is proven to decide
# primality for every integer below 2**64, which covers the whole input
# range with room to spare.  Below 2**32 the three bases 2, 7 and 61
# already decide it, so smaller leftovers skip four modular powers.
WIDE_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
NARROW_BASES = (2, 7, 61)


def is_prime(n):
    """Decide primality of an odd n above 97, exactly, for n < 2**64."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    top = n - 1
    for a in NARROW_BASES if n < 4294967296 else WIDE_BASES:
        if a >= n:
            a %= n
            if a == 0:
                continue
        x = pow(a, d, n)
        if x == 1 or x == top:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == top:
                break
        else:
            return False
    return True


def split(n, _gcd=gcd):
    """Return a proper factor of the odd composite n via Pollard-Brent.

    The walk follows y -> y*y + c (mod n).  Brent's blocking compares a
    fixed anchor x against the next block of iterates, accumulating the
    product of the differences so one gcd covers 128 steps; the product
    is reduced every eight steps to keep the integers small.  If a batch
    catches both factors at once, the block is replayed step by step, and
    in the rare case that still yields n itself the walk restarts with
    the next constant.  Everything is seeded deterministically, so two
    runs of the program write identical bytes.
    """
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r // 8):
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
            for _ in range(r % 8):
                y = (y * y + c) % n
            k = 0
            while k < r:
                ys = y
                lim = 128 if r - k > 128 else r - k
                for _ in range(lim // 8):
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    q %= n
                for _ in range(lim % 8):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = _gcd(q, n)
                if g != 1:
                    break
                k += 128
            r *= 2
        if g == n:
            while True:
                ys = (ys * ys + c) % n
                g = _gcd(x - ys, n)
                if g > 1:
                    break
        if g != n:
            return g
        c += 1


def collect(n, out):
    """Append every prime factor of n (with multiplicity) to out."""
    for p in SMALL_PRIMES:
        if p * p > n:
            # No prime up to sqrt(n) divides what is left: it is prime.
            if n > 1:
                out.append(n)
            return
        if n % p == 0:
            while n % p == 0:
                out.append(p)
                n //= p
            if n == 1:
                return
    if n == 1:
        return
    if n < 10201:
        # Coprime to every prime up to 97 yet below 101**2, so prime.
        out.append(n)
        return
    # The leftover is odd, coprime to the small primes, and at least
    # 101**2.  Split it with an explicit stack so deep factor trees
    # never touch the recursion limit.
    stack = [n]
    while stack:
        m = stack.pop()
        if m < 10201:
            # A divisor of the leftover inherits its small-prime
            # coprimality, so below 101**2 it can only be prime.
            out.append(m)
            continue
        root = isqrt(m)
        if root * root == m:
            # Factor the root once and count its factors twice.
            sub = []
            collect(root, sub)
            out.extend(sub)
            out.extend(sub)
            continue
        if is_prime(m):
            out.append(m)
            continue
        d = split(m)
        stack.append(d)
        stack.append(m // d)


def main():
    in_dir = environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = next(f for f in listdir(in_dir) if f.endswith(".in"))
    with open(path.join(in_dir, name), "rb") as handle:
        numbers = list(map(int, handle.read().split()))
    numbers = numbers[1:1 + numbers[0]]
    cache = {}
    lines = []
    for n in numbers:
        line = cache.get(n)
        if line is None:
            factors = []
            collect(n, factors)
            factors.sort()
            line = " ".join(map(str, factors))
            cache[n] = line
        lines.append(line)
    with open(path.join(out_dir, name[:-3] + ".out"), "w") as handle:
        handle.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
