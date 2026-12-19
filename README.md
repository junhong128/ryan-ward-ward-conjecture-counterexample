# A Candidate Counterexample to the Ryan–Ward–Ward Conjecture on Divisor Height

**JunHong Ong** · [@junhong128](https://github.com/junhong128)  
Computer science undergraduate, Georgia Institute of Technology · Independent research

**v0.1.0 · Candidate counterexample · Independent human review pending**  
Example at 19,635 recorded 15 December 2026 · Example at 13,090 recorded 18 December 2026 · Note prepared 19 December 2026

At $n=19635$, the [proposed divisor](divisors.txt) of $x^n-1$ has height **179793508705359990**. The larger of the two heights proposed for the maximum is **170620141881989835**. At $n=13090$ the gap is wider in proportion, with **4348671530442** against **2308149723248**.

## The maximum height

Write $H(f)$ for the largest absolute value of a coefficient of $f$, and $B(n)$ for the maximum of $H(f)$ over divisors $f$ of $x^n-1$ in $\mathbb Z[x]$. For a squarefree positive integer $n=p_1\cdots p_t$ with distinct primes $p_i$, put

$$
E=\prod_{\substack{d\mid n\\ \omega(d)\text{ even}}}\Phi_d(x),
\qquad
O=\prod_{\substack{d\mid n\\ \omega(d)\text{ odd}}}\Phi_d(x).
$$

Here $\Phi_d$ is the cyclotomic polynomial of order $d$ and $\omega(d)$ counts distinct prime factors. In particular $\omega(1)=0$, so $\Phi_1=x-1$ belongs to $E$.

Ryan, Ward and Ward propose $B(n)=\max\{H(E),H(O)\}$ in [Conjecture 4.1 of their 2010 preprint, version 1](https://arxiv.org/pdf/1009.5970v1#page=6). [Conjecture 5.1 in *Involve* 3 (2010), p. 455](https://msp.org/involve/2010/3-4/involve-v3-n4-p08-s.pdf#page=6) prints “even” under both products, although the preceding three-prime example gives both parities.

| $n$ | Predicted maximum | Divisor $f$ | $H(f)$ |
|---:|---:|---|---:|
| $3\cdot5\cdot7\cdot11\cdot17=19635$ | 170620141881989835 | $E\Phi_7$ | 179793508705359990 |
| $2\cdot5\cdot7\cdot11\cdot17=13090$ | 2308149723248 | $E/\Phi_{55}$ | 4348671530442 |

Since $EO=x^n-1$, the cofactors are $O/\Phi_7$ and $O\Phi_{55}$ respectively. Both are integral polynomials. A single coefficient larger in absolute value than both proposed heights suffices.

## How to check the result

- **With Python.** Run `python3 check_height.py` and compare the [expected output](check-output.txt). This calculates the products by exact multiplication and division by binomials.
- **By integer substitution.** Run `python3 checks/check_packed.py` and compare the [expected output](checks/packed-output.txt). This recovers coefficients from products of large integers and verifies both cofactor identities.
- **With the original calculation.** The [verification script](checks/verify_bn.py) and its [recorded output](checks/verify_bn.out) give two coefficient calculations for $19635$.

All three programs use only the standard library, with Python 3.9 or later and assertions enabled. See [computational methods](method.md) for assumptions and reproduction details.

## Scope and review status

The examples exceed both proposed heights in the preprint and the repeated height in the journal. They give lower bounds on $B(n)$ at these two integers. The exact maxima and the least failing integer remain undetermined here. As a separate check at $210$, the proposed products do attain the maximum of $10188$, with exactly two monic maximizers.

This note makes no assertion about priority. The wording was compared with arXiv version 1 and the *Involve* text. The later checks were performed with the proposed result visible. Two searches for earlier results, the last on 19 December 2026, found none resolving this squarefree conjecture. The [reported tie at 156279](https://github.com/lefttosolve2/open-math-agents/issues/186454) concerns uniqueness in [OEIS A117215](https://oeis.org/A117215) and allows both proposed products to be maximal. Independent human review remains open.

## Use of AI

Claude Opus 5.5, Claude Mythos 5.2 and Codex (GPT-6) agents assisted with identifying the counterexample, computational verification, and developing the mathematical arguments.
