# Batch-gcd trial division to 1000, deterministic Miller-Rabin for 64-bit
# inputs, then Brent Pollard rho with staged Pollard p-1 attempts in between.
# Sigma is built from the full prime factorisation, so prime powers count.
import os
from math import gcd, isqrt

PRIMES = (
    2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,
    59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,
    137,139,149,151,157,163,167,173,179,181,191,193,197,199,211,223,
    227,229,233,239,241,251,257,263,269,271,277,281,283,293,307,311,
    313,317,331,337,347,349,353,359,367,373,379,383,389,397,401,409,
    419,421,431,433,439,443,449,457,461,463,467,479,487,491,499,503,
    509,521,523,541,547,557,563,569,571,577,587,593,599,601,607,613,
    617,619,631,641,643,647,653,659,661,673,677,683,691,701,709,719,
    727,733,739,743,751,757,761,769,773,787,797,809,811,821,823,827,
    829,839,853,857,859,863,877,881,883,887,907,911,919,929,937,941,
    947,953,967,971,977,983,991,997,
)
PRIMORIAL = 1
for _p in PRIMES:
    PRIMORIAL *= _p
_RATIOS = None


def _ratios():
    global _RATIOS
    if _RATIOS is None:
        sieve = bytearray(b"\x01") * 10001
        sieve[0:2] = b"\x00\x00"
        for i in range(2, 101):
            if sieve[i]:
                sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
        bounds = (1000, 3000, 10000)
        totals = [1, 1, 1]
        for p in range(2, 10001):
            if not sieve[p]:
                continue
            for j, bound in enumerate(bounds):
                if p > bound:
                    break
                q = p
                while q <= bound // p:
                    q *= p
                totals[j] *= q
        _RATIOS = (totals[0], totals[1] // totals[0], totals[2] // totals[1])
    return _RATIOS


def _is_prime(n):
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    for a in bases:
        a %= n
        if not a:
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


def _rho(n):
    c = 1
    stage = 0
    a = 2
    hard = n.bit_length() > 44
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        while g == 1:
            if hard and stage < 3 and r == (256, 1024, 4096)[stage]:
                a = pow(a, _ratios()[stage], n)
                stage += 1
                gg = gcd(a - 1, n)
                if 1 < gg < n:
                    return gg
                if gg == n:
                    stage = 3
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = 64 if r - k > 64 else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 64
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                c += 1
                continue
        return g


def _sigma(x):
    factors = []
    stack = [x]
    while stack:
        n = stack.pop()
        g = gcd(n, PRIMORIAL)
        if g > 1:
            for p in PRIMES:
                if p * p > g:
                    break
                if g % p == 0:
                    while n % p == 0:
                        n //= p
                        factors.append(p)
                    while g % p == 0:
                        g //= p
                    if g == 1:
                        break
            if g > 1:
                while n % g == 0:
                    n //= g
                    factors.append(g)
        if n == 1:
            continue
        if n < 1000000:
            factors.append(n)
            continue
        root = isqrt(n)
        if root * root == n:
            stack.append(root)
            stack.append(root)
            continue
        if _is_prime(n):
            factors.append(n)
            continue
        d = _rho(n)
        stack.append(d)
        stack.append(n // d)
    factors.sort()
    result = 1
    i = 0
    total = len(factors)
    while i < total:
        p = factors[i]
        term = 1
        power = 1
        while i < total and factors[i] == p:
            power *= p
            term += power
            i += 1
        result *= term
    return result


def main():
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as handle:
        data = handle.read().split()
    cache = {}
    out = []
    for token in data[1:]:
        x = int(token)
        value = cache.get(x)
        if value is None:
            value = _sigma(x)
            cache[x] = value
        out.append(str(value))
    text = "\n".join(out) + "\n"
    target = "/output/" + name[:-2] + "out"
    try:
        with open(target, "w") as handle:
            handle.write(text)
    except FileNotFoundError:
        os.makedirs("/output", exist_ok=True)
        with open(target, "w") as handle:
            handle.write(text)


main()
