import os
from math import gcd, isqrt

SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59,
         61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127,
         131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193,
         197, 199, 211, 223, 227, 229, 233, 239, 241, 251)
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    # BASES is deterministic only below 2**64. Crack-128 inputs can exceed
    # that, so above the threshold also test the first prime bases: a few
    # extra modular exponentiations are negligible next to Pollard-Brent,
    # and they rule out large strong pseudoprimes being reported prime.
    bases = BASES if n < 18446744073709551616 else BASES + (
        3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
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


def rho(n):
    # Brent's variant with a 256-step batched GCD: halving the number of
    # gcd() calls versus a 128-step batch (the dominant cost once the
    # modular multiplications are already minimal), while keeping the
    # backtrack window small enough that a g == n overshoot stays cheap.
    _gcd = gcd
    c = 1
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
                m = r - k
                if m > 256:
                    m = 256
                for _ in range(m):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = _gcd(q, n)
                k += 256
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def split(n, out):
    if n == 1:
        return
    r = isqrt(n)
    if r * r == n:
        split(r, out)
        split(r, out)
        return
    if is_prime(n):
        out.append(n)
        return
    d = rho(n)
    split(d, out)
    split(n // d, out)


def factor_line(x):
    out = []
    n = x
    for p in SMALL:
        if p * p > n:
            break
        while n % p == 0:
            out.append(p)
            n //= p
        if n == 1:
            break
    if n > 1:
        rest = []
        split(n, rest)
        rest.sort()
        out.extend(rest)
    return " ".join(map(str, out))


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = [f for f in os.listdir(in_dir) if f.endswith(".in")][0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    cache = {}
    lines = []
    for x in nums[1:1 + nums[0]]:
        line = cache.get(x)
        if line is None:
            line = factor_line(x)
            cache[x] = line
        lines.append(line)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(lines) + "\n")


main()
