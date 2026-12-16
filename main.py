import os
from math import gcd, isqrt

SMALL_PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
    67, 71, 73, 79, 83, 89, 97,
)
# Product of SMALL_PRIMES: one C-level gcd tells whether any of them
# divides n, which is the common case to rule out for large primes and
# semiprimes, instead of 25 Python-level modulo operations.
PRIMORIAL = 2305567963945518424753102147331756070

# Deterministic Miller-Rabin bases for n < 2**64.
BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Exact primality for n with no prime factor <= 97, n < 2**64."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    elif n < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        bases = BASES_64
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def pollard_brent(n):
    """Return a nontrivial factor of composite n."""
    if n % 2 == 0:
        return 2
    attempt = 0
    while True:
        # Deterministic but n-dependent start/constant, so no single
        # planted polynomial failure can stall every retry.
        y = 2 + (n + attempt * 97) % 89
        c = 1 + (n // 89 + attempt * 31) % 83
        # Small batches: the product of differences is accumulated
        # without a modulo each step (cheaper than q*(x-y) % n in
        # Python for batches this size) and a factor is spotted at
        # most 15 steps late instead of up to 127.
        m = 16
        g = 1
        r = 1
        ys = y
        x = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = m if m < r - k else r - k
                q = 1
                for _ in range(lim):
                    y = (y * y + c) % n
                    q *= x - y
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        attempt += 1


def sigma(n):
    """Sum of all positive divisors of n, exact."""
    counts = {}
    stack = [(n, 1)]
    while stack:
        m, mult = stack.pop()
        if m == 1:
            continue
        # Strip small prime factors with their exponents. The gcd with
        # the primorial names exactly which small primes divide m.
        g = gcd(m, PRIMORIAL)
        if g > 1:
            for p in SMALL_PRIMES:
                if g % p == 0:
                    e = 0
                    while m % p == 0:
                        m //= p
                        e += 1
                    counts[p] = counts.get(p, 0) + e * mult
                    g //= p
                    if g == 1 or m == 1:
                        break
            if m == 1:
                continue
        # No prime factor <= 97 remains, so a leftover below 101**2
        # must itself be prime.
        if m < 10201:
            counts[m] = counts.get(m, 0) + mult
            continue
        # Perfect squares (incl. prime squares) factor through the root.
        root = isqrt(m)
        if root * root == m:
            stack.append((root, mult * 2))
            continue
        if is_prime(m):
            counts[m] = counts.get(m, 0) + mult
            continue
        d = pollard_brent(m)
        stack.append((d, mult))
        stack.append((m // d, mult))
    result = 1
    for p, e in counts.items():
        if e == 1:
            result *= p + 1
        else:
            result *= (p ** (e + 1) - 1) // (p - 1)
    return result


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    if name is None:
        name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        tokens = fh.read().split()
    count = int(tokens[0])
    cache = {}
    lines = []
    for tok in tokens[1:1 + count]:
        x = int(tok)
        ans = cache.get(x)
        if ans is None:
            ans = sigma(x)
            cache[x] = ans
        lines.append(str(ans))
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    try:
        fh = open(os.path.join(out_dir, out_name), "wb")
    except OSError:
        os.makedirs(out_dir, exist_ok=True)
        fh = open(os.path.join(out_dir, out_name), "wb")
    with fh:
        fh.write(("\n".join(lines) + "\n").encode())


if __name__ == "__main__":
    main()
