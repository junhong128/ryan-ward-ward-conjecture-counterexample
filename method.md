# Computational checks

[Return to the note](README.md) · [Input divisors](divisors.txt)

All three programs use the factorization $x^n-1=\prod_{d\mid n}\Phi_d(x)$ and take the largest absolute coefficient. The proposed values were known during preparation of this note. The two later calculations share ideas with different parts of the original verification.

The two expected outputs were transcribed from earlier calculations. On 19 December 2026, both scripts reproduced their respective outputs byte for byte under Python 3.12.16 with assertions enabled.

## 1. Binomial products

Run `python3 check_height.py` with Python 3.9 or later and assertions enabled. Compare the [expected output](check-output.txt).

The [script](check_height.py) factors $n$ by trial division and rejects repeated primes. It forms all subset products of the primes, separates them by parity and checks the requested insertion or deletion. For a chosen set $S$ of indices, Möbius inversion gives

$$
\prod_{d\in S}\Phi_d(x)=\prod_{e\mid n}(x^e-1)^{c_e},
\qquad c_e=\sum_{\substack{d\in S\\e\mid d}}(-1)^{\omega(d/e)}.
$$

Indeed each $\Phi_j$ on the right has exponent $\sum_{j\mid e}c_e$, equal to one for $j\in S$ and zero otherwise by cancellation over subsets. The program multiplies the positive powers, then divides by the remaining binomials from high degree to low, checking every remainder. It computes the complementary product in the same way and checks the degrees. The output gives the two proposed heights and the positions of all coefficients attaining the competing height.

The controls include $x-1$, an exhaustive calculation at $15$, rejection of $12$ and an invalid deletion at $15$. At $210$ there are sixteen distinct irreducible cyclotomic factors. Taking or skipping each factor covers all $65536$ monic divisors exactly once by unique factorization. Changing the overall sign preserves height. The program counts two monic maximizers and checks that both parity products reach $10188$.

## 2. Coefficients from integer products

Run `python3 checks/check_packed.py` and compare the [expected output](checks/packed-output.txt).

The [second script](checks/check_packed.py) checks the supplied primes and builds $\Phi_{pm}(x)=\Phi_m(x^p)/\Phi_m(x)$ for $p$ prime with $p\nmid m$. The orders of the roots on the numerator side are $m$ and $pm$. Each long division checks the remainder.

For a product of these factors let $M$ be the product of their sums of absolute coefficients. The triangle inequality bounds every product coefficient by $M$. The program multiplies their values at a power of $256$ greater than $2M$. Successive signed digits recover the coefficients uniquely, carrying one into the next position whenever a residue represents a negative coefficient.

For each proposed factorization $uv=x^n-1$, every coefficient of the difference has absolute value at most

$$
(\min(\deg u,\deg v)+1)H(u)H(v)+1.
$$

The program verifies the identity at an integer larger than this bound. If the difference were nonzero, dividing out its lowest power of $x$ and reducing modulo that integer would leave a nonzero residue.

## 3. Original verification

Run `python3 checks/verify_bn.py 19635 even+7` and compare the [recorded output](checks/verify_bn.out). The Python version and elapsed times describe the recording and can vary. The [script](checks/verify_bn.py) multiplies coefficient lists directly after cyclotomic recursion and separately applies the binomial formula, dividing from low degree to high. It compares whole lists, checks the cofactor by bounded evaluation and also reports the effect of moving $\Phi_1$. The note uses the convention $\omega(1)=0$.
