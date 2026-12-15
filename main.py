import os
from math import gcd, isqrt, prod

P = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]


def prime(n):
    # Miller-Rabin to the first 12 prime bases decides every n < 3.18e23.
    for p in P:
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in P:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def rho(n):
    # Pollard-Brent: a gcd every 128 steps, next constant on a dead cycle.
    c = 1
    while True:
        y, r, q, g = 2, 1, 1, 1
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
                g, k = gcd(q, n), k + 128
            r *= 2
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g < n:
            return g
        c += 1


def factor(n, f):
    if n > 1:
        if prime(n):
            f[n] = f.get(n, 0) + 1
        elif isqrt(n) ** 2 == n:
            factor(isqrt(n), f)
            factor(isqrt(n), f)
        else:
            d = rho(n)
            factor(d, f)
            factor(n // d, f)


def sigma(n):
    f = {}
    for p in P:
        while n % p == 0:
            f[p] = f.get(p, 0) + 1
            n //= p
    factor(n, f)
    return prod((p ** (e + 1) - 1) // (p - 1) for p, e in f.items())


i = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
o = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
name = os.listdir(i)[0]
nums = [int(t) for t in open(os.path.join(i, name)).read().split()]
cache, lines = {}, []
for x in nums[1:nums[0] + 1]:
    if x not in cache:
        cache[x] = sigma(x)
    lines.append(str(cache[x]))
open(os.path.join(o, name[:-3] + ".out"), "w").write("\n".join(lines) + "\n")
