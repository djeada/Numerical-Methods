# Lagrange Evaluation for Secret Sharing

A company wants the key to its safe split among five directors so that any three of them can open it, but no two can. Cutting the key into pieces does not work: each piece would give away part of the key, and all of them would be needed. Adi Shamir found in 1979 that the problem is solved by a parabola.

Through two points there are infinitely many parabolas. Through three points there is exactly one. So hide the secret in a parabola and hand out points on it. The step that puts the parabola back together is Lagrange's interpolation formula, evaluated at a single place.

## The idea in ordinary numbers

Let the secret be $42$, and hide it as the height of a parabola at $x=0$. The directors receive points of the parabola at $x=1,2,3,\dots$

![Two points allow many parabolas and many secrets; three points fix one parabola and its value at zero](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/9_cryptography/resources/plots/lagrange_evaluation_parabolas.svg)

On the left, two directors compare their points. Parabolas through both can cross the dashed line at any height, and four of them are drawn. Nothing singles out the true one. On the right, a third point settles the matter: only one parabola remains, and it meets the dashed line at $42$.

In general, a polynomial of degree at most $t-1$ is fixed by $t$ points. We get a scheme with **threshold** $t$ by using such a polynomial.

## Evaluating the polynomial at zero

Given points $(x_1,y_1),\dots,(x_t,y_t)$ with distinct $x_i$, we want the value at $x=0$ of the polynomial through them. Lagrange's idea is to first solve a simpler problem: find a polynomial that equals $1$ at $x_i$ and $0$ at all the other nodes. The zeros dictate its factors, and dividing by the value at $x_i$ fixes the scale:

$$
L_i(x)=\prod_{j\ne i}\frac{x-x_j}{x_i-x_j}.
$$

Multiply each $L_i$ by the height $y_i$ and add. At node $x_i$ only one term survives, and it equals $y_i$, so

```math
P(x)=\sum_{i=1}^{t}y_i\,L_i(x)
```

passes through all the points. It is the only polynomial of degree at most $t-1$ that does. If there were two, their difference would have $t$ roots but degree at most $t-1$, and only the zero polynomial can do that.

The secret is $P(0)$. We never need the coefficients of $P$, only the weights

```math
L_i(0)=\prod_{j\ne i}\frac{-x_j}{x_i-x_j},\qquad s=\sum_{i=1}^{t}y_i\,L_i(0).
```

The weights depend only on *which* directors have come together, not on their shares. Computing them directly takes about $t^2$ multiplications.

## Why ordinary numbers are not good enough

The picture suggests that two shares reveal nothing. In ordinary arithmetic that is false. Suppose the secret and the coefficients of

$$
f(x)=s+a_1x+a_2x^2
$$

are whole numbers from $0$ to $96$, and we hold the single share $f(1)=s+a_1+a_2=80$. No term is negative, so the secret is at most $80$. Smaller secrets leave more ways to choose $a_1$ and $a_2$, so they are more likely.

With the second share $f(3)=s+3a_1+9a_2=294$ it gets much worse. Subtracting the two equations gives $a_1+4a_2=107$, and substituting $a_1=107-4a_2$ into the first gives

$$
s=3a_2-27.
$$

The secret is a multiple of 3. Since $a_1$ must lie between $0$ and $96$, only $a_2=9,\dots,26$ are possible, and just 18 candidates are left out of 97.

The cure is to calculate modulo a prime $p$, where "large" and "small" lose their meaning. All numbers are taken from $0,\dots,p-1$. Sums and products are reduced modulo $p$, and division by $d$ becomes multiplication by the inverse $d^{-1}$, the number for which $d\thinspace d^{-1}\equiv1\pmod p$. The argument for Lagrange's formula used only addition, multiplication, division by nonzero numbers, and the fact that a nonzero polynomial has no more roots than its degree. All of that remains true modulo a prime.

![Number of polynomials compatible with one share, for every candidate secret: decreasing in ordinary integers, flat modulo 97](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/9_cryptography/resources/plots/lagrange_evaluation_leak.svg)

Both panels count, for every candidate secret, the polynomials that fit the single share $f(1)=80$. On the left, in ordinary integers, the count falls from 81 to nothing. On the right, modulo 97, it is 97 for every candidate. The share has told us nothing.

## A complete example

Share the secret $s=42$ among five people with threshold three, modulo $p=97$.

**Making the shares.** Choose two random coefficients, say $15$ and $23$, and compute $f(x)=42+15x+23x^2$ modulo 97:

| Share $x$ | $42+15x+23x^2$ | modulo $97$ |
| --: | --: | --: |
| $1$ | $80$ | $80$ |
| $2$ | $164$ | $67$ |
| $3$ | $294$ | $3$ |
| $4$ | $470$ | $82$ |
| $5$ | $692$ | $13$ |

The secret sits at $x=0$, so nobody may receive that point.

![The polynomial modulo 97 is a cloud of points; five of them are the shares and the one at zero is the secret](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/9_cryptography/resources/plots/lagrange_evaluation_field.svg)

This is still a parabola as far as algebra is concerned, but the eye cannot continue it from the orange shares to the red secret.

**Recovering the secret.** Shares 1, 3 and 5 meet. Their weights are

```math
\begin{aligned}
L_1(0)&=\frac{(-3)(-5)}{(1-3)(1-5)}=\frac{15}{8}\equiv15\cdot85\equiv14,\\
L_3(0)&=\frac{(-1)(-5)}{(3-1)(3-5)}=\frac{5}{-4}\equiv5\cdot24\equiv23,\\
L_5(0)&=\frac{(-1)(-3)}{(5-1)(5-3)}=\frac{3}{8}\equiv3\cdot85\equiv61\pmod{97}.
\end{aligned}
```

The inverses are easy to check: $8\cdot85=680=7\cdot97+1$, and $-4\cdot24=-96\equiv1$. As a second check, the weights must add up to 1, because the constant polynomial $1$ is reproduced exactly: $14+23+61=98\equiv1$. Now combine them with the shares:

$$
s\equiv80\cdot14+3\cdot23+13\cdot61=1982=20\cdot97+42\equiv42\pmod{97}.
$$

Every division is exact, so there is no rounding error, unlike [interpolation in floating point](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/lagrange_polynomial_interpolation.md).

## Why two shares reveal nothing

Suppose two people collude, holding the shares at $x=1$ and $x=3$. Pick any candidate secret $s'$. The three points $(0,s')$, $(1,80)$ and $(3,3)$ determine exactly one polynomial of degree at most two. So each of the 97 candidates is explained by exactly one choice of coefficients, and all choices were equally likely. The colluders are no wiser than before.

The same count works for any threshold. With $k<t$ shares, each candidate secret is compatible with exactly $p^{\thinspace t-1-k}$ polynomials, the same number for all. This is *information-theoretic* secrecy. It does not depend on some problem being hard, and no computer, quantum or otherwise, can get around it.

The argument needs the coefficients to be uniform over *all* residues, including zero. It is tempting to insist that the leading coefficient be nonzero, so that the polynomial "really" has degree $t-1$. That would leak. With $t=2$ and $f(x)=s+a_1x$, a nonzero $a_1$ means that $f(1)\ne s$, so each shareholder could strike one candidate from the list.

A small prime also limits the secrecy, in a different way: there are only 97 possible secrets here, so anyone can guess with a 1 in 97 chance. **Such toy parameters are insecure.** Real use needs a prime larger than, say, a 256-bit key.

## When a share is wrong

The formula always returns a number, whether or not the shares are genuine. If share 3 is misread as $4$ in place of $3$, the shares 1, 3 and 5 give

$$
42+1\cdot L_3(0)=42+23=65.
$$

An error of one has become an error of 23, and nothing looks suspicious. The same is true with too few shares: feeding only shares 1 and 2 into the formula returns $93$.

Extra shares help. With five shares there are ten groups of three. Four of them avoid the corrupted share and agree on $42$. The six others return $43,40,65,34,37$ and $52$, all different. Disagreement proves that something is wrong, and the majority points to the truth. This only works against accidents or a few cheaters. A dishonest dealer could also hand out inconsistent shares from the start. *Verifiable* secret sharing, such as Feldman's scheme, publishes extra data against which every share can be checked.

## In code

```python
result = 0
for i in range(len(x_data)):
    basis = lagrange_basis(i, x_data, x, modulus)
    result = (result + int(y_data[i]) * basis) % modulus
```

`lagrange_interpolate` works in both worlds: with `modulus` it computes in the finite field, without it in ordinary arithmetic. Python's `pow(d, -1, p)` computes the inverses. If the modulus is not prime, some of them do not exist: modulo $91=7\cdot13$, the difference $8-1=7$ has none. The function then raises a `ValueError`.

`generate_shares` draws coefficients from Python's `secrets` module, which is meant for cryptography, and includes zero as it should. It rejects a modulus that is not prime, or not larger than both the secret and the number of shares; otherwise two people could receive the same point, or someone the point at $x=0$. `reconstruct_secret` rejects repeated shares and a share at $x=0$. It cannot know the threshold, so it is up to the caller to supply enough shares.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/9_cryptography/lagrange_evaluation/implementation/lagrange_evaluation.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/9_cryptography/lagrange_evaluation/examples/example.ipynb)

## When to use it

Secret sharing suits keys that must survive the loss of a few holders without trusting any single one: root signing keys, backup passphrases, the master key of a vault. For a large file, encrypt the file and share only the key, because each share is as long as the secret itself.

The scheme has two weak moments. The dealer knows everything while creating the shares, and whoever reconstructs the secret knows it afterwards. Threshold signature schemes avoid the second by computing with the shares without ever assembling the key. The original paper, [How to Share a Secret](https://dspace.mit.edu/entities/publication/91c51bfc-5678-409c-80c5-44ce8fcdbadf), is two pages long and still the best introduction.
