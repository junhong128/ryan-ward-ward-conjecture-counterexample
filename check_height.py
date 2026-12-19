"""Run with Python 3.9+ (standard library only). Reads and writes no files.
Compute heights by exact multiplication and division by binomials.
Check the proposed factors and a complete small example. See method.md.
No novelty claim.
"""
from math import prod

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

# A negative index deletes a factor from the even product.
EXAMPLES = [(13090, -55), (19635, 7)]


def divisors(n):
    """Map each divisor to its number of prime factors."""
    if n < 1:
        raise ValueError("need a positive integer")
    counts = {1: 0}
    p = 2
    while n > 1:
        if n % p == 0:
            n //= p
            if n % p == 0:
                raise ValueError("repeated prime")
            counts.update({d*p: k+1 for d, k in counts.items()})
        p += 1
    return counts


def polynomial(indices, counts):
    # Exponents in the product of (x^e - 1) by Moebius inversion.
    powers = {e: sum((-1)**counts[d//e] for d in indices if d % e == 0)
              for e in counts}
    a = [1]
    for e, power in powers.items():
        for _ in range(power):
            a.extend([0]*e)
            for i in reversed(range(e, len(a))):
                a[i] = a[i-e] - a[i]
            for i in range(e):
                a[i] = -a[i]
    for e, power in powers.items():
        for _ in range(-power):
            # Monic long division. At step i the high term is eliminated.
            q = [0]*(len(a)-e)
            for i in reversed(range(len(q))):
                q[i] = a[i+e]
                a[i] += q[i]
            assert not any(a[:e])
            a = q
    assert a[-1] == 1
    return a


def multiply(a, b):
    out = [0]*(len(a)+len(b)-1)
    terms = [(j, v) for j, v in enumerate(b) if v]
    for i, u in enumerate(a):
        if u:
            for j, v in terms:
                out[i+j] += u*v
    return out


def small_maximum(n):
    counts = divisors(n)
    factors = sorted((polynomial([d], counts) for d in counts),
                     key=len, reverse=True)
    best = -1
    winners = 0

    def visit(i, a):
        nonlocal best, winners
        if i == len(factors):
            h = max(map(abs, a))
            if h > best:
                best, winners = h, 1
            elif h == best:
                winners += 1
            return
        visit(i+1, a)
        visit(i+1, multiply(a, factors[i]))

    visit(0, [1])
    return best, winners


def compare(n, change):
    counts = divisors(n)
    primes = sorted(d for d in counts if counts[d] == 1)
    assert prod(primes) == n and len(counts) == 2**len(primes)
    even = {d for d in counts if counts[d] % 2 == 0}
    odd = set(counts) - even
    if (change < 0 and -change not in even) or (change >= 0 and change not in odd):
        raise ValueError("invalid factor change")
    chosen = even ^ {abs(change)}
    assert chosen <= set(counts)
    e, o, f = [polynomial(s, counts) for s in (even, odd, chosen)]
    g = polynomial(set(counts)-chosen, counts)
    assert len(f)+len(g) == n+2
    heights = tuple(max(map(abs, a)) for a in (e, o, f))
    peaks = [i for i, v in enumerate(f) if abs(v) == heights[2]]
    return heights, peaks


if __name__ == "__main__":
    assert polynomial([1], divisors(1)) == [-1, 1]
    assert small_maximum(15) == (3, 1)
    for args in [(12, 3), (15, -3)]:
        try:
            compare(*args)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid input accepted")
    best, count = small_maximum(210)
    assert best == 10188 and count == 2
    assert compare(210, 7)[0][:2] == (best, best)
    print("B(210) =", best, "with", count, "monic maximizers.")
    expected = [(2308149723248, 2308149723248, 4348671530442),
                (170620141881989835, 1763785243643966, 179793508705359990)]
    assert len(EXAMPLES) == len(expected)
    for (n, move), target in zip(EXAMPLES, expected):
        heights, peaks = compare(n, move)
        a, b, h = heights
        assert h > max(a, b) and heights == target
        print(f"n={n}  even={a}  odd={b}  predicted={max(a,b)}  attained={h}")
        print(f"Factor change {move:+d}, peak indices {peaks}")
