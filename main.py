import os
from math import gcd, isqrt, prod

SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)
SMALL_PROD = 614889782588491410


def primes_upto(limit):
    size = (limit + 1) // 2
    sieve = bytearray(b"\x01") * size
    sieve[0] = 0
    root = isqrt(limit)
    i = 3
    while i <= root:
        if sieve[i // 2]:
            start = i * i // 2
            sieve[start::i] = b"\x00" * ((size - 1 - start) // i + 1)
        i += 2
    return [2] + [2 * i + 1 for i in range(1, size) if sieve[i]]


# Primes to 5000, built once.  Their product in three chunks lets one
# C-level gcd per chunk replace a Python trial-division loop over the
# whole range; the prime list itself is only walked for a chunk that
# actually shares a factor with the number being factored.
PRIMES = primes_upto(5000)
CHUNKS = []
for _i in range(15, len(PRIMES), 220):
    _part = PRIMES[_i:_i + 220]
    CHUNKS.append((prod(_part), _part))
# Exponents for Pollard p-1 stages: lcm(1..2000) and lcm(1..5000),
# each as a product of the largest prime powers within the bound.
# pow() evaluates a stage in C, so it is a cheap way to catch a
# factor p when p - 1 is smooth.  The second stage applies only the
# ratio of the exponents to the first stage's result.
def _lcm_exponent(bound):
    powers = []
    for p in PRIMES:
        if p > bound:
            break
        q = p
        while q * p <= bound:
            q *= p
        powers.append(q)
    return prod(powers)


P1_EXP_2000 = _lcm_exponent(2000)
P1_EXP_5000 = _lcm_exponent(5000)
P1_RATIO = P1_EXP_5000 // P1_EXP_2000


def _split_exponents(exp):
    # If a p-1 stage returns gcd == n, every prime factor p has
    # p - 1 dividing the exponent, so no other base can split n.
    # Removing one prime's whole power from the exponent can: the
    # reduced exponent may still be a multiple of one factor's
    # p - 1 but not another's.
    result = []
    for prime in (2, 3, 5, 7, 11, 13, 17, 19):
        reduced = exp
        while reduced % prime == 0:
            reduced //= prime
        result.append(reduced)
    return result


P1_SPLIT_2000 = _split_exponents(P1_EXP_2000)
P1_SPLIT_5000 = _split_exponents(P1_EXP_5000)[:4]
del _i, _part


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2**62.

    Small ranges use the smallest strong-pseudoprime bounds for the
    first prime bases; the full range uses the seven bases known to
    decide every integer below 2**64.  Callers have already removed
    every prime factor up to 47, so n is coprime to them here.
    """
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
        if a % n == 0:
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


def extract_small(n, out):
    """Remove prime factors up to 5000 from n, appending them to out."""
    if gcd(n, SMALL_PROD) != 1:
        for p in SMALL:
            if p * p > n:
                break
            while n % p == 0:
                out.append(p)
                n //= p
            if n == 1:
                return 1
    if n < 25000000:
        # No factor up to 47 remains; below 5000**2 that still leaves
        # room for a factor between 53 and 5000, so only the chunk
        # test below can finish it, but it is cheap to fall through.
        pass
    for chunk, part in CHUNKS:
        if n == 1:
            break
        g = gcd(n, chunk)
        if g == 1:
            continue
        for p in part:
            if p * p > n:
                break
            if g % p == 0:
                while n % p == 0:
                    out.append(p)
                    n //= p
                while g % p == 0:
                    g //= p
                if g == 1:
                    break
    return n


def pollard_brent(n):
    """Return a nontrivial factor of composite n (no factor <= 5000)."""
    # A perfect square (a prime square is a named test kind) splits
    # at once instead of after a rho walk of length about sqrt(p),
    # and a few Fermat steps split a product of two close primes.
    a = isqrt(n)
    if a * a == n:
        return a
    for _ in range(8):
        a += 1
        b2 = a * a - n
        b = isqrt(b2)
        if b * b == b2 and a > b + 1:
            return a - b
    y = 2
    c = 1
    stage = 0
    p1_value = 0
    while True:
        # Brent's cycle search: the checkpoint x stays fixed for a
        # block of doubling length while y walks on, with the gcd
        # batched over sub-blocks of 128 steps.  Between blocks,
        # once rho has shown the smallest factor is not small, a
        # Pollard p-1 stage is tried (2000-smooth after the 1024
        # block, extended to 5000-smooth after the 4096 block);
        # pow() runs it in C and the rho state is kept, so a failed
        # stage only costs its own time.
        block = 128
        collapsed = False
        while not collapsed:
            x = y
            done = 0
            while done < block:
                ys = y
                q = 1
                # Four steps between reductions of q: q grows to
                # about 248 bits, still cheap to multiply, and three
                # of four modular reductions are saved.
                for _ in range(32):
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    q %= n
                g = gcd(q, n)
                if g != 1:
                    if g == n:
                        # The batch caught every factor at once;
                        # walk it again one step at a time.
                        y = ys
                        while True:
                            y = (y * y + c) % n
                            g = gcd(x - y, n)
                            if g != 1:
                                break
                    if g == n:
                        collapsed = True
                        break
                    return g
                done += 128
            if collapsed:
                break
            if block == 1024 and stage == 0:
                stage = 1
                p1_value = pow(2, P1_EXP_2000, n)
                g = gcd(p1_value - 1, n)
                if g == n:
                    for exp in P1_SPLIT_2000:
                        g = gcd(pow(2, exp, n) - 1, n)
                        if g != n:
                            break
                if 1 < g < n:
                    return g
            elif block == 4096 and stage == 1:
                stage = 2
                p1_value = pow(p1_value, P1_RATIO, n)
                g = gcd(p1_value - 1, n)
                if g == n:
                    for exp in P1_SPLIT_5000:
                        g = gcd(pow(2, exp, n) - 1, n)
                        if g != n:
                            break
                if 1 < g < n:
                    return g
            block <<= 1
        # This polynomial collapsed modulo n; try the next one.
        c += 1
        y = 2 + c


def factor_into(n, out):
    """Append the prime factors of n to out (unsorted)."""
    if n == 1:
        return
    if n < 25000000 or is_prime(n):
        out.append(n)
        return
    d = pollard_brent(n)
    factor_into(d, out)
    factor_into(n // d, out)


def factor_line(n):
    out = []
    rem = extract_small(n, out)
    if rem != 1:
        if rem < 25000000:
            out.append(rem)
        elif is_prime(rem):
            out.append(rem)
        else:
            factor_into(rem, out)
    out.sort()
    return " ".join(map(str, out))


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = os.listdir(input_dir)
    name = names[0]
    with open(os.path.join(input_dir, name), "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    cache = {}
    lines = []
    for token in data[1:1 + count]:
        value = int(token)
        line = cache.get(value)
        if line is None:
            line = factor_line(value)
            cache[value] = line
        lines.append(line)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(output_dir, out_name), "w") as fh:
        fh.write("\n".join(lines))
        fh.write("\n")


if __name__ == "__main__":
    main()
