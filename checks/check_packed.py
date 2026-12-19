"""Exact cyclotomic recursion and multiplication by integer substitution.
Python 3.9+, standard library only. See method.md.
"""
from functools import lru_cache
from math import prod

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


@lru_cache(None)
def phi(n):
    if n == 1:
        return (-1, 1)
    p = next(k for k in range(2, n+1) if n % k == 0)
    assert n % (p*p)
    f = phi(n//p)
    a = [0]*((len(f)-1)*p+1)
    a[::p] = f
    q = [0]*(len(a)-len(f)+1)
    terms = [(i, c) for i, c in enumerate(f) if c]
    for j in reversed(range(len(q))):
        v = a[j+len(f)-1]
        q[j] = v
        if v:
            for i, c in terms:
                a[i+j] -= v*c
    assert not any(a)
    return tuple(q)


def packed(indices):
    factors = [phi(d) for d in indices]
    bound = prod(sum(map(abs, f)) for f in factors)
    width = (bound.bit_length()+8)//8
    base = 1 << (8*width)
    assert base > 2*bound

    def encode(f):
        v = 0
        for c in reversed(f):
            v = v*base+c
        return v

    total = prod(map(encode, factors))
    size = 1+sum(len(f)-1 for f in factors)
    raw = total.to_bytes(size*width, "little")
    out = []
    carry = 0
    for i in range(0, len(raw), width):
        v = int.from_bytes(raw[i:i+width], "little")+carry
        carry = int(v >= base//2)
        out.append(v-base*carry)
    assert not carry and out[-1] == 1 and max(map(abs, out)) <= bound
    return out


def check(n, primes, move):
    assert prod(primes) == n and len(set(primes)) == len(primes)
    assert all(p >= 2 and all(p % k for k in range(2, p)) for p in primes)
    even, odd = {1}, set()
    for p in primes:
        even, odd = even | {d*p for d in odd}, odd | {d*p for d in even}
    assert abs(move) in (even if move < 0 else odd)
    changed = even ^ {abs(move)}
    a, b, f, g = [packed(s) for s in (even, odd, changed, (even | odd)-changed)]
    # The complementary identities follow coefficientwise if this evaluation
    # agrees and all coefficients of the difference are smaller than the base.
    for u, v in ((a, b), (f, g)):
        bound = min(len(u), len(v))*max(map(abs, u))*max(map(abs, v))+1
        x = 1 << bound.bit_length()
        def evaluate(poly):
            y = 0
            for c in reversed(poly):
                y = y*x+c
            return y
        assert evaluate(u)*evaluate(v) == x**n-1
    return tuple(max(map(abs, u)) for u in (a, b, f))


if __name__ == "__main__":
    assert check(15, (3, 5), 3)[:2] == (2, 3)
    assert check(210, (2, 3, 5, 7), 7)[:2] == (10188, 10188)
    for n, p, move in [(13090, 2, -55), (19635, 3, 7)]:
        a, b, h = check(n, (p, 5, 7, 11, 17), move)
        assert h > max(a, b)
        print(f"n={n}  even={a}  odd={b}  predicted={max(a,b)}  attained={h}")
        print(f"Complementary products: x^{n} - 1")
