#!/usr/bin/env python3
"""verify_bn.py - independent exact check of a divisor height.

Shares NO code with bn.py.  Python standard library, exact integers only.

Checks, for squarefree n and a set S of divisors of n, the height of
    f_S(x) = prod_{d in S} Phi_d(x)
against H(P_odd) and H(P_even), where P_odd / P_even = product of Phi_d over d | n
with an odd / even number of prime factors (Ryan-Ward-Ward, Conjecture 4.1).

Method A (schoolbook): Phi_d from the recursion  Phi_1 = x - 1,
    Phi_{p m}(x) = Phi_m(x^p) / Phi_m(x)   (p prime, p not dividing m),
  computed by exact long division with remainder check; products by schoolbook
  multiplication of coefficient lists.
Method B (binomial exponents): f_S = prod_{e | n} (x^e - 1)^{c_e},
    c_e = sum_{d in S, e | d} mu(d/e),
  computed by repeated multiplication by (x^e - 1) for c_e > 0 and then exact division
  by (x^e - 1) for c_e < 0 (remainder checked), on coefficient lists.
Both methods must give identical coefficient lists.  Sanity checks: for every d | n,
deg Phi_d = phi(d), Phi_d monic, prod_{e|d} Phi_e(x0) = x0^d - 1 at x0 = 2, 3, -2.

Usage:
  python3 -I -B checks/verify_bn.py N "d1 d2 ..."      (S given explicitly)
  python3 -I -B checks/verify_bn.py N even+D           (S = P_even with D added)
"""
import sys
import time


def primes_of(n):
    ps, d = [], 2
    while d * d <= n:
        if n % d == 0:
            ps.append(d)
            n //= d
            if n % d == 0:
                raise ValueError("not squarefree")
        d += 1
    if n > 1:
        ps.append(n)
    return ps


def all_divisors(ps):
    ds = [1]
    for p in ps:
        ds = ds + [d * p for d in ds]
    return sorted(ds)


def poly_divmod_exact(num, den):
    """Exact division num/den for monic den (lists, index = exponent).  Raises on remainder."""
    num = list(num)
    m = len(den) - 1
    assert den[-1] == 1
    q = [0] * (len(num) - m)
    for i in range(len(num) - 1, m - 1, -1):
        c = num[i]
        if c:
            q[i - m] = c
            for j in range(m + 1):
                if den[j]:
                    num[i - m + j] -= c * den[j]
    if any(num[:m]):
        raise ArithmeticError("nonzero remainder")
    return q


def subs_power(f, p):
    """f(x^p)."""
    g = [0] * ((len(f) - 1) * p + 1)
    for i, c in enumerate(f):
        g[i * p] = c
    return g


_memo = {1: [-1, 1]}


def cyc(d):
    if d in _memo:
        return _memo[d]
    ps = primes_of(d)
    p = ps[-1]
    m = d // p
    f = poly_divmod_exact(subs_power(cyc(m), p), cyc(m))
    _memo[d] = f
    return f


def schoolbook(a, b):
    r = [0] * (len(a) + len(b) - 1)
    bn = [(j, c) for j, c in enumerate(b) if c]
    for i, x in enumerate(a):
        if x:
            for j, y in bn:
                r[i + j] += x * y
    return r


def product_A(S):
    f = [1]
    for d in sorted(S, key=lambda d: -len(cyc(d))):
        f = schoolbook(f, cyc(d))
    return f


def mu_sqfree(k):
    return -1 if len(primes_of(k)) % 2 else 1


def product_B(S, n):
    ds = all_divisors(primes_of(n))
    c = {e: sum(mu_sqfree(d // e) for d in S if d % e == 0) for e in ds}
    f = [1]
    for e, k in c.items():
        for _ in range(max(k, 0)):
            g = [0] * (len(f) + e)
            for i, x in enumerate(f):
                g[i + e] += x
                g[i] -= x
            f = g
    for e, k in c.items():
        for _ in range(max(-k, 0)):
            m = len(f) - e
            q = [0] * m
            for i in range(m):
                q[i] = (q[i - e] if i >= e else 0) - f[i]
            for i in range(m, m + e):
                if f[i] != (q[i - e] if 0 <= i - e < m else 0):
                    raise ArithmeticError("binomial division not exact")
            f = q
    while len(f) > 1 and f[-1] == 0:
        f.pop()
    return f, c


def evaluate(f, x0):
    v = 0
    for c in reversed(f):
        v = v * x0 + c
    return v


def H(f):
    return max(abs(c) for c in f)


def main(argv):
    print(f"# python {sys.version.split()[0]} argv={argv[1:]}", flush=True)
    n = int(argv[1])
    ps = primes_of(n)
    ds = all_divisors(ps)
    odd = [d for d in ds if len(primes_of(d)) % 2 == 1]
    even = [d for d in ds if len(primes_of(d)) % 2 == 0]
    spec = argv[2]
    if spec.startswith("even+"):
        S = sorted(set(even) | {int(x) for x in spec[5:].split(",")})
    elif spec.startswith("odd+"):
        S = sorted(set(odd) | {int(x) for x in spec[4:].split(",")})
    else:
        S = sorted({int(x) for x in spec.split()})
    assert all(n % d == 0 for d in S)
    t0 = time.time()
    # sanity checks on the cyclotomic polynomials
    for d in ds:
        f = cyc(d)
        phi = d
        for p in primes_of(d):
            phi = phi // p * (p - 1)
        assert len(f) - 1 == phi and f[-1] == 1, d
    for x0 in (2, 3, -2):
        val = {e: evaluate(cyc(e), x0) for e in ds}
        for d in ds:
            prod = 1
            for e in ds:
                if d % e == 0:
                    prod *= val[e]
            assert prod == x0 ** d - 1, (d, x0)
    print(f"n={n} primes={ps} divisors={len(ds)}: Phi_d degrees = phi(d), monic, and prod_(e|d) Phi_e(x0) = x0^d - 1 "
          f"for all d | n at x0 = 2, 3, -2: OK ({time.time()-t0:.1f}s)", flush=True)
    res = {}
    # Also the two products with the factor Phi_1 moved (in case a reading puts d = 1 on the other side).
    odd1 = sorted(set(odd) | {1})
    even1 = sorted(set(even) - {1})
    for name, T in (("P_odd", odd), ("P_even", even), ("P_odd*Phi_1", odd1), ("P_even/Phi_1", even1), ("S", S)):
        t1 = time.time()
        fa = product_A(T)
        fb, c = product_B(T, n)
        same = fa == fb
        res[name] = (H(fa), same, len(fa) - 1)
        print(f"{name}: |set|={len(T)} degree={len(fa)-1} H_methodA={H(fa)} H_methodB={H(fb)} "
              f"coefficient lists identical={same} ({time.time()-t1:.1f}s)", flush=True)
        if name == "S":
            print(f"   S = {T}", flush=True)
            print(f"   exponents c_e of (x^e - 1): { {e: k for e, k in c.items() if k} }", flush=True)
            imax = max(range(len(fa)), key=lambda i: abs(fa[i]))
            print(f"   a coefficient of maximal absolute value: index {imax}, value {fa[imax]}", flush=True)
            print(f"   f_S(1) = {evaluate(fa, 1)}, f_S(-1) = {evaluate(fa, -1)}", flush=True)
    # Explicit divisibility check: f_S * g = x^n - 1 with g = prod_{d | n, d not in S} Phi_d.
    # Exact identity test at x = 2^K: if D = f_S*g - (x^n - 1) is a nonzero polynomial whose coefficients
    # are all below 2^(K-1) in absolute value, then D(2^K) != 0 (look at the lowest nonzero coefficient).
    t2 = time.time()
    fS = product_A(S)
    comp = [d for d in ds if d not in set(S)]
    g = product_B(comp, n)[0]
    bound = min(len(fS), len(g)) * H(fS) * H(g) + 1
    K = bound.bit_length() + 2
    X = 1 << K
    ident = evaluate(fS, X) * evaluate(g, X) == X ** n - 1
    print(f"COFACTOR: deg f_S + deg g = {len(fS)-1} + {len(g)-1} = {len(fS)+len(g)-2} (n = {n}); "
          f"f_S(2^K) * g(2^K) == 2^(K n) - 1 with K={K}: {ident}  => f_S divides x^n - 1: {ident} "
          f"({time.time()-t2:.1f}s)", flush=True)
    hS, hodd, heven = res["S"][0], res["P_odd"][0], res["P_even"][0]
    hv = max(res["P_odd*Phi_1"][0], res["P_even/Phi_1"][0])
    ok = all(v[1] for v in res.values())
    verdict = ("H(f_S) > max(H(P_odd), H(P_even))" if hS > max(hodd, heven) else "H(f_S) <= max(H(P_odd), H(P_even))")
    print(f"RESULT n={n}: H(P_odd)={hodd} H(P_even)={heven} H(f_S)={hS}  =>  {verdict}; methods agree: {ok}", flush=True)
    print(f"VARIANTS: H(P_odd*Phi_1)={res['P_odd*Phi_1'][0]} H(P_even/Phi_1)={res['P_even/Phi_1'][0]}; "
          f"H(f_S) > all four products: {hS > max(hodd, heven, hv)}", flush=True)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
