"""Factor up to 128 integers below 2**62, fastest in pure Python.

Strategy, cheapest test first:

1. One gcd against the primorial of the primes below 1000 strips every
   small factor of a number at once (the gcd and the primorial product
   run in C, unlike a Python trial-division loop over 168 primes).
   A leftover below 1000**2 with no factor below 1000 must be prime.
2. An exact square check (math.isqrt, in C) splits prime squares and
   other squares instantly instead of leaving them to Pollard rho.
3. Deterministic Miller-Rabin: the smallest published base set for the
   size of n, ending with Sinclair's seven bases, which decide every
   n < 2**64.  Strong pseudoprimes and Carmichael numbers are caught.
4. Pollard's rho with Brent's cycle search and a batched gcd, run on
   all remaining composites *packed together*: the iteration
   y -> y*y + c is done modulo N, the product of every composite still
   unsplit.  Reducing that iteration modulo any one composite gives
   exactly the sequence rho would follow for that composite alone, so
   one Python loop drives every number at once and the big-integer
   arithmetic runs in C.  The step count is set by the hardest number
   in the pack, not by the sum over all of them.  When a number
   splits it leaves the pack by reducing y, the snapshot x and the
   batch product modulo the smaller product, which preserves every
   remaining number's sequence, so no progress is lost.  Composite
   parts of a split go into the next packed round.  Packs are capped
   at about 384 bits of modulus (largest numbers first, so the hard
   ones share a pack): past that, the C big-integer multiplications
   on the whole product cost more than the extra packs' steps.

Input: the single file in /input (MAKEFUN_INPUT_DIR under grade-local),
first line N, then N integers.  Output: /output/<id>.out
(MAKEFUN_OUTPUT_DIR), one line of prime factors per integer, in
non-decreasing order.  With no input file present, stdin/stdout are
used instead, so the brief's sample can be piped in locally.
Everything is deterministic: fixed polynomial, fixed start, no random.
"""

import os
from math import gcd, isqrt, prod


def _primes_below(limit):
    """Sieve of Eratosthenes; slice assignment keeps it in C."""
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * ((limit - 1 - i * i) // i + 1)
    return [i for i in range(2, limit) if sieve[i]]


SMALL_PRIMES = _primes_below(1000)
PRIMORIAL = prod(SMALL_PRIMES)

# Deterministic Miller-Rabin base sets by size (Jaeschke; Sinclair).
# Each set decides every odd n below its bound; the last covers 2**64.
_MR_TIERS = (
    (9080191, (31, 73)),
    (4759123141, (2, 7, 61)),
    (1122004669633, (2, 13, 23, 1662803)),
    (2152302898747, (2, 3, 5, 7, 11)),
    (1 << 64, (2, 325, 9375, 28178, 450775, 9780504, 1795265022)),
)


def is_prime(n):
    """Deterministic for n < 2**64.  Caller guarantees n is odd, has no
    prime factor below 1000, and n >= 1000**2 (so n > every base that
    could divide it, apart from bases reduced below)."""
    d = n - 1
    s = (d & -d).bit_length() - 1  # exponent of 2 in n - 1
    d >>= s
    for bound, bases in _MR_TIERS:
        if n < bound:
            break
    for a in bases:
        if a >= n:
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


def _split_one(n, c):
    """Plain Pollard-Brent for a single n; fallback for the rare packed
    case where a batch gcd returns n itself and backtracking cannot
    separate its factors.  Tries successive polynomials until one works."""
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            # Backtrack through the last block one step at a time.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def _packed_round(items, results, next_queue):
    """Split every composite in items [(n, multiplicity, owner), ...],
    in packs whose modulus stays near 384 bits, largest numbers first
    so the hardest numbers share a pack and its step count.

    Prime parts are appended to results[owner] (multiplicity times);
    composite parts are queued in next_queue for another round.
    """
    groups = {}
    for item in items:
        groups.setdefault(item[0], []).append(item)
    pack = []
    pack_bits = 0
    for n in sorted(groups, reverse=True):
        if pack and pack_bits + n.bit_length() > 384:
            _packed_pack(pack, groups, results, next_queue)
            pack = []
            pack_bits = 0
        pack.append(n)
        pack_bits += n.bit_length()
    if pack:
        _packed_pack(pack, groups, results, next_queue)


def _packed_pack(pending, groups, results, next_queue):
    """Run packed Pollard-Brent until every value in pending splits."""

    def accept(n, divisor):
        """Record a split of n into divisor and n // divisor."""
        for _, mult, owner in groups[n]:
            _accept_part(divisor, mult, owner, results, next_queue)
            _accept_part(n // divisor, mult, owner, results, next_queue)

    modulus = prod(pending)
    y = 2
    c = 1
    r = 1  # Brent phase length, doubled each phase
    q = 1  # batched product of (snapshot - y) differences
    block = 64  # steps between batched gcds

    while pending:
        x = y  # snapshot for this phase
        for _ in range(r):
            y = (y * y + c) % modulus
        k = 0
        while k < r and pending:
            block_start = y
            steps = block if block <= r - k else r - k
            for _ in range(steps):
                y = (y * y + c) % modulus
                q = q * (x - y) % modulus
            k += steps
            g = gcd(q, modulus)
            if g == 1:
                continue
            # Some pending number shares a factor with the batch product.
            # Extract every proper split the gcd already reveals.
            split = []
            stuck = []
            for n in pending:
                d = gcd(g, n)
                if d == n:
                    stuck.append(n)
                elif d > 1:
                    split.append((n, d))
            # A number whose whole value divides g needs the block
            # replayed step by step to find a separating difference.
            for n in stuck:
                yy = block_start
                divisor = None
                for _ in range(steps):
                    yy = (yy * yy + c) % modulus
                    d = gcd(x - yy, n)
                    if 1 < d < n:
                        divisor = d
                        break
                if divisor is None:
                    # The snapshot itself was reached modulo n; split
                    # this one alone with a different polynomial.
                    divisor = _split_one(n, c + 1)
                split.append((n, divisor))
            # Remove the split numbers from the pack.  Reducing the
            # state modulo the smaller product keeps every remaining
            # number's rho sequence exactly where it was.
            for n, d in split:
                accept(n, d)
                pending.remove(n)
                modulus //= n
            q = 1
            if pending:
                y %= modulus
                x %= modulus
        r <<= 1
        if r > 1 << 21:
            # Far beyond the expected search for a factor below 2**31;
            # restart the pack on a fresh polynomial rather than spin.
            c += 1
            y = 2 + c
            r = 1
            q = 1


def _accept_part(v, mult, owner, results, queue):
    """Classify one factor part: prime, square, or composite to pack.

    v divides a number already stripped of prime factors below 1000,
    so v has none either; below 1000**2 that makes v prime outright.
    """
    if v == 1:
        return
    if v < 1000000:
        results[owner].extend([v] * mult)
        return
    root = isqrt(v)
    if root * root == v:
        _accept_part(root, mult * 2, owner, results, queue)
    elif is_prime(v):
        results[owner].extend([v] * mult)
    else:
        queue.append((v, mult, owner))


def factor_all(values):
    """Return {value: [prime factors in non-decreasing order]}."""
    results = {v: [] for v in values}
    queue = []
    for value in results:
        n = value
        g = gcd(n, PRIMORIAL)
        if g > 1:
            # g holds each small prime factor of n once.  Peel them off
            # smallest first; once p*p exceeds what is left of g, the
            # remainder of g is itself prime.
            for p in SMALL_PRIMES:
                if g == 1:
                    break
                if p * p > g:
                    while n % g == 0:
                        results[value].append(g)
                        n //= g
                    break
                if g % p == 0:
                    while g % p == 0:
                        g //= p
                    while n % p == 0:
                        results[value].append(p)
                        n //= p
        if n > 1:
            _accept_part(n, 1, value, results, queue)
    while queue:
        next_queue = []
        _packed_round(queue, results, next_queue)
        queue = next_queue
    for factors in results.values():
        factors.sort()
    return results


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = [name for name in os.listdir(input_dir)
                 if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        with open(os.path.join(input_dir, names[0]), "rb") as handle:
            data = handle.read()
    else:
        import sys
        data = sys.stdin.buffer.read()
    numbers = list(map(int, data.split()))
    values = numbers[1:1 + numbers[0]] if numbers else []
    results = factor_all(values)
    text = "".join(
        " ".join(map(str, results[v])) + "\n" for v in values)
    if names:
        out_name = names[0][:-3] + ".out"
        with open(os.path.join(output_dir, out_name), "w") as handle:
            handle.write(text)
    else:
        import sys
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
