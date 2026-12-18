# Crack 128 big numbers: primorial gcd, deterministic Miller-Rabin, Brent rho.
import os
import math
from random import Random

gcd = math.gcd
isqrt = math.isqrt
getrandbits = Random(0).getrandbits

# Deterministic for all integers below 2**64.
MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

# One GCD removes most small-factor cases before Miller-Rabin or rho.
SMALL_PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47,
    53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107,
    109, 113, 127
)
PRIMORIAL = math.prod(SMALL_PRIMES)


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p

    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s

    for a in MR_BASES:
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


def rho(n):
    # Brent's cycle detection, with one GCD per block.
    # Block 256 halves GCD calls versus 128 while keeping the
    # fallback re-scan (when g == n) short enough to stay cheap.
    _gcd = gcd
    _rand = getrandbits
    while True:
        y = _rand(62) % (n - 1) + 1
        c = _rand(62) % (n - 1) + 1
        r = 1
        g = 1

        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n

            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                block = min(256, r - k)
                for _ in range(block):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = _gcd(q, n)
                k += block
            r <<= 1

        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)

        if g != n:
            return g


cache = {1: ()}


def factor(n):
    cached = cache.get(n)
    if cached is not None:
        return cached

    original = n
    result = []

    common = gcd(n, PRIMORIAL)
    if common != 1:
        for p in SMALL_PRIMES:
            if common % p == 0:
                while n % p == 0:
                    result.append(p)
                    n //= p

    stack = [n] if n > 1 else []
    while stack:
        x = stack.pop()

        cached = cache.get(x)
        if cached is not None:
            result.extend(cached)
            continue

        if is_prime(x):
            cache[x] = (x,)
            result.append(x)
            continue

        root = isqrt(x)
        if root * root == x:
            stack.append(root)
            stack.append(root)
            continue

        d = rho(x)
        stack.append(d)
        stack.append(x // d)

    result.sort()
    answer = tuple(result)
    cache[original] = answer
    return answer


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")

    filename = next(name for name in os.listdir(input_dir) if name.endswith(".in"))
    input_path = os.path.join(input_dir, filename)
    output_path = os.path.join(output_dir, filename[:-3] + ".out")

    with open(input_path, "rb") as input_file:
        data = list(map(int, input_file.read().split()))

    count = data[0]
    output = []
    for x in data[1:count + 1]:
        output.append(" ".join(map(str, factor(x))))

    with open(output_path, "wb") as output_file:
        output_file.write(("\n".join(output) + "\n").encode("ascii"))


if __name__ == "__main__":
    main()
