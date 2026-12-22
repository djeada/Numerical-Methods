# Elliptic Curves

Two people who have never met want to agree on a secret while everyone listens. Elliptic curves make this possible with a peculiar kind of arithmetic. The points of a certain curve can be *added*, and adding a point to itself many times is easy, while finding out how many times it was added appears to be extremely hard. That one-way street carries much of today's web traffic.

This note builds the arithmetic from a picture, moves it to a small finite field where every step can be done by hand, and carries out a key exchange with real numbers. The numbers are tiny so that you can follow them. **A curve of this size offers no security at all**, and the repository's code is for learning, not for protecting data.

## Adding points with a ruler

Take the curve

$$
y^2=x^3+ax+b
$$

over the real numbers, with $a=-7$ and $b=10$. It is symmetric about the horizontal axis, since $y$ and $-y$ give the same square. A straight line that meets it at two points usually meets it at a third, because substituting a line into the equation leaves a cubic in $x$.

That observation defines addition. To add $P$ and $Q$, draw the line through them, find the third intersection, and reflect it across the axis. To double a point, use the tangent instead.

![Adding (1,2) and (3,4) with a chord and doubling (1,2) with a tangent on the curve y^2 = x^3 - 7x + 10](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/9_cryptography/resources/plots/elliptic_curves_chord_tangent.svg)

In the left panel the line through $P=(1,2)$ and $Q=(3,4)$ leaves the curve at $(-3,-2)$, and reflection gives $P+Q=(-3,2)$. In the right panel the tangent at $P$ meets the curve again at $(-1,4)$, so $2P=(-1,-4)$.

What if the line is vertical? Then there is no third intersection. We add one extra element $\mathcal O$, the *point at infinity*, to stand for it. It plays the role of zero: $P+\mathcal O=P$. The mirror image $-P=(x,-y)$ satisfies $P+(-P)=\mathcal O$. With these rules the points form an abelian group. Everything is easy to check from the picture except associativity, $(P+Q)+R=P+(Q+R)$, which is true but takes real work to prove. The reflection step is what makes it hold.

## From the picture to formulas

Let the line through $P=(x_P,y_P)$ and $Q=(x_Q,y_Q)$ be $y=\lambda(x-x_P)+y_P$ with slope

$$
\lambda=\frac{y_Q-y_P}{x_Q-x_P}.
$$

Insert it into the curve equation and collect everything on one side:

$$
x^3-\lambda^2x^2+(\text{terms in }x\text{ and constants})=0.
$$

The three roots are the $x$-coordinates of the three intersections. In a cubic with leading coefficient 1, the sum of the roots is minus the coefficient of $x^2$, so $x_P+x_Q+x_R=\lambda^2$. We know two of the roots and can read off the third without solving anything:

$$
x_R=\lambda^2-x_P-x_Q.
$$

Put $x_R$ into the line and change the sign, because of the reflection:

$$
y_R=\lambda(x_P-x_R)-y_P.
$$

For doubling, the slope is that of the tangent. Differentiating $y^2=x^3+ax+b$ gives $2y\thinspace y'=3x^2+a$, hence

$$
\lambda=\frac{3x_P^2+a}{2y_P},
$$

and the other two formulas hold with $x_Q=x_P$. If $y_P=0$ the tangent is vertical and $2P=\mathcal O$.

Check it with the figure. For $P+Q$: $\lambda=\frac{4-2}{3-1}=1$, $x_R=1-1-3=-3$, $y_R=1\cdot(1+3)-2=2$. For $2P$: $\lambda=\frac{3-7}{4}=-1$, $x_R=1-2=-1$, $y_R=-1\cdot(1+1)-2=-4$.

The tangent must exist at every point, so the curve may not have a corner or a self-crossing. That is guaranteed when $4a^3+27b^2\neq0$. Here it equals $-1372+2700=1328$.

## Moving to a finite field

Real numbers are unsuitable for cryptography: coordinates would need rounding, and their size would betray how many additions had been made. So we keep the formulas and change the numbers. All arithmetic is done modulo a prime $p$, on the integers $0,1,\dots,p-1$.

Addition and multiplication need only a reduction at the end. Division by $d$ means multiplication by the *inverse* $d^{-1}$, the number with $d\thinspace d^{-1}\equiv1\pmod p$. It exists for every nonzero $d$ because $p$ is prime. For example $2\cdot16=32\equiv1\pmod{31}$, so dividing by 2 modulo 31 means multiplying by 16.

The derivation above used only the four arithmetic operations, so it survives unchanged. With $p=31$ our curve is

$$
y^2\equiv x^3-7x+10\pmod{31},
$$

and it is still non-singular, since $1328\equiv26\pmod{31}$.

![Points of the curve modulo 31, with the wrapped line y = x + 1 through P, Q and the third point, and the reflected sum](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/9_cryptography/resources/plots/elliptic_curves_finite_field.svg)

The smooth curve has become a scatter of points, yet the geometry survives. The points are still mirrored, now about the dashed line at $15.5$, because $-y$ has become $31-y$. The pale squares are the line $y=x+1$. It passes through $P$ and $Q$ as before and hits the curve once more at $(28,29)$, and the reflection is $(28,2)$. That is our old answer $(-3,2)$, since $-3\equiv28$. In the same way $2P=(-1,-4)\equiv(30,27)$.

There are 36 points in the picture. With $\mathcal O$ the group has 37 elements. Hasse's theorem says that the number is always close to $p+1$, differing by at most $2\sqrt p$. Because 37 is prime, *every* point other than $\mathcal O$ generates the whole group: adding $G=(1,2)$ to itself visits all 36 points before reaching $37G=\mathcal O$. The number 37 is called the **order** of $G$.

Two moduli are now in play and must not be confused. Coordinates are reduced modulo $p=31$. Multiples of $G$ repeat modulo the order $n=37$.

## Many additions, few steps

The product $kG=G+G+\cdots+G$ would take $k-1$ additions done naively. Doubling is much faster. Write $k$ in binary. For $k=13=8+4+1$, double three times to get

$$
G=(1,2),\quad 2G=(30,27),\quad 4G=(10,14),\quad 8G=(19,28),
$$

and add the ones that are needed: $13G=8G+4G+G=(13,16)$. This *double-and-add* method needs about $\log_2k$ doublings and at most as many additions. For a 256-bit $k$, that is a few hundred operations instead of about $10^{77}$.

Going back is another matter. Given $G$ and $kG$, find $k$.

![x-coordinate of kG for k from 1 to 36: it jumps erratically and is mirrored about 18.5](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/9_cryptography/resources/plots/elliptic_curves_multiples.svg)

If this curve rose steadily, we could home in on $k$ by bisection. Instead, neighbouring values of $k$ land at unrelated places. The only visible regularity is the mirror symmetry, which comes from $-kG=(37-k)G$. Finding $k$ is the **elliptic-curve discrete logarithm problem**. For well-chosen curves, the best known classical algorithms need about $\sqrt n$ operations. With $n\approx2^{256}$ that is $2^{128}$, and a machine doing $10^{12}$ additions per second would need about $10^{19}$ years. Here $n=37$, and you can look the answer up in the plot.

## A key exchange by hand

In elliptic-curve Diffie–Hellman (ECDH), the curve and $G=(1,2)$ are public. Each side picks a secret number between $1$ and $n-1$ and publishes the corresponding multiple of $G$.

**Alice** chooses $d_A=3$ and publishes $Q_A=3G$. She adds $2G=(30,27)$ and $G=(1,2)$. Using $-1\equiv30$ and $-4\equiv27$, the slope is $\frac{2+4}{1+1}=3$, so

$$
x=3^2-(-1)-1=9,\qquad y=3(-1-9)-(-4)=-26\equiv5,
$$

and $Q_A=(9,5)$.

**Bob** chooses $d_B=4$ and publishes $Q_B=4G=(10,14)$.

**Bob** now computes $4Q_A$ by doubling twice. The first doubling has the slope

$$
\lambda=\frac{3\cdot9^2-7}{2\cdot5}=\frac{236}{10}\equiv19\cdot28=532\equiv5\pmod{31},
$$

because $236\equiv19$ and $10^{-1}\equiv28$. Then $x=25-18=7$ and $y=5(9-7)-5=5$, so $2Q_A=(7,5)$. The second doubling has $\lambda=\frac{3\cdot49-7}{10}=\frac{140}{10}=14$, and

$$
x=196-14=182\equiv27,\qquad y=14(7-27)-5=-285\equiv25.
$$

**Alice** computes $3Q_B=2Q_B+Q_B$. Doubling $(10,14)$ gives $\lambda=\frac{293}{28}\equiv14\cdot10\equiv16$ and $2Q_B=(19,28)$. Adding $(10,14)$ gives $\lambda=\frac{28-14}{19-10}=14\cdot9^{-1}\equiv14\cdot7\equiv5$, and

$$
x=25-10-19=-4\equiv27,\qquad y=5(10-27)-14=-99\equiv25.
$$

Both arrive at $(27,25)$. They must, because $4(3G)=3(4G)=12G$. An eavesdropper has seen $(9,5)$ and $(10,14)$ but would need one of the secret numbers to combine them.

Real protocols add several things. They authenticate the public keys, since otherwise someone in the middle can hold one exchange with each party. They derive the encryption key from the shared point with a hash-based function, and do not use the coordinates directly. The requirements are collected in [NIST SP 800-56A](https://csrc.nist.gov/pubs/sp/800/56/a/r3/final).

## Two ways to fail

**A small subgroup.** On the curve $y^2\equiv x^3+2x+3\pmod{97}$ the group has 100 elements, and $(3,6)$ is one of them. Its multiples are

$$
(3,6),\ (80,10),\ (80,87),\ (3,91),\ \mathcal O,
$$

and then they repeat. The order is only 5, so $7G$ is the same as $2G$ and any secret key can be guessed in four tries. A big curve is no help if the base point generates a small group. This is why standards use base points of large prime order.

**A point that is not on the curve.** Look again at the addition formulas: $b$ does not appear. If someone sends a point from a *different* curve with the same $a$, the formulas do not notice. They work faithfully on the wrong curve.

Suppose an attacker sends Bob, whose key is $4$, the "public key" $(24,9)$. It satisfies $y^2\equiv x^3-7x+3$, not our equation, and has order 7. Bob computes $4\cdot(24,9)=(7,7)$ and uses it. If the attacker can recognize which of the seven multiples was used, she learns that $d_B\equiv4\pmod7$. A second query with $(5,6)$, which lies on the curve with $b=8$ and has order 5, reveals $d_B\equiv4\pmod5$. Together, $d_B\equiv4\pmod{35}$. The only such number between 1 and 36 is $4$, and Bob's key is gone after two messages.

The defence is one line: check the curve equation before using a received point. Full validation also rejects $\mathcal O$ and out-of-range coordinates, and confirms that the point has the right order.

## In code

Points are tuples, and `None` stands for $\mathcal O$. The core of `scalar_multiply` is

```python
result, addend = None, P
while k > 0:
    if k & 1:
        result = point_add(result, addend, a, p)
    addend = point_double(addend, a, p)
    k >>= 1
return result
```

The functions `point_add`, `point_double`, `scalar_multiply` and `ecdh_shared_secret` need only $a$ and $p$. Pass the optional argument `b` and they first verify that $p$ is prime, that the curve is non-singular and that every given point lies on it, raising `ValueError` otherwise. Without `b` they will compute on any curve, as in the attack above. A composite modulus is then noticed only when a division turns out to be impossible. The modulus must exceed 3, because the short equation relies on dividing by 2 and 3.

`ecdh_shared_secret` also refuses to return $\mathcal O$. It appears when the other side sends $\mathcal O$ itself, or a point whose order divides the private key, and a secret that everybody can guess is worthless.

The loop does extra work for each 1 in the binary expansion of $k$, so its running time leaks information about the key. Production libraries take the same time for every key. Use one of those for anything real.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/9_cryptography/elliptic_curves/implementation/elliptic_curves.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/9_cryptography/elliptic_curves/examples/example.ipynb)

## Why curves, and for how long

The older Diffie–Hellman and RSA systems rest on problems for which better-than-square-root attacks are known, so their numbers must be much larger. A 256-bit curve is usually rated equal to a 3072-bit RSA modulus, at about 128 bits of security. Smaller keys mean shorter messages and faster handshakes, which is why TLS, SSH and Bitcoin use curves.

A large quantum computer would change this. [Shor's algorithm](https://arxiv.org/abs/quant-ph/0301141) solves the discrete logarithm on elliptic curves efficiently, and larger curves would not help. Long-lived secrets are therefore moving to schemes built on different problems.
