# Bisection Method

Suppose you know that a continuous function is positive at one point and negative at another. Somewhere in between it must be zero. Look at the middle: whatever sign you find there, one of the two halves still has opposite signs at its ends, so the zero is trapped in that half. Throw the other half away and repeat.

That is the whole of bisection. It solves $f(x)=0$ knowing nothing about $f$ except its sign, and it can tell you in advance how many steps it will need. It is slower than its neighbours, but it does not get lost.

## The invariant that makes it work

Start with an interval $[a,b]$ on which $f$ is continuous and $f(a)f(b)<0$. Such an interval is called a **bracket**. The intermediate value theorem says a continuous function cannot change sign without passing through zero, so a bracket contains at least one root $\alpha$.

Compute the midpoint and the value there:

$$
c=\frac{a+b}{2},\qquad f(c).
$$

If $f(c)=0$ we are finished. Otherwise $f(c)$ has the sign of either $f(a)$ or $f(b)$, and it replaces the endpoint whose sign it shares:

```math
f(a)f(c)<0\;\Rightarrow\;[a,b]\leftarrow[a,c],\qquad
f(a)f(c)>0\;\Rightarrow\;[a,b]\leftarrow[c,b].
```

In both cases the new interval is again a bracket, and it is half as long. Everything else about the method follows from this one sentence.

## How many steps?

Number the midpoints $c_1,c_2,\dots$ and let $L=b_0-a_0$ be the length of the starting bracket. When $c_k$ is computed, the bracket has already been halved $k-1$ times, so its length is $L/2^{k-1}$. A root in that bracket cannot be further from its middle than half its length:

$$
\lvert c_k-\alpha\rvert\le\frac{L}{2^{k}}.
$$

To guarantee an error of at most $\varepsilon$ we need $L/2^k\le\varepsilon$, which means

$$
k\ge\log_2\frac{L}{\varepsilon}.
$$

For a bracket of length $5$ and $\varepsilon=10^{-6}$ this gives $\log_2(5\cdot10^6)=22.25$, so 23 midpoints are enough, whatever the function looks like. Each further decimal digit costs $\log_2 10\approx3.3$ more evaluations. Because the bound shrinks by a constant factor per step, the convergence is called *linear*, with factor $\frac12$.

## Worked example: how deep does a wooden ball float?

A ball of radius $1$ (say, one decimetre) is made of wood with $0.6$ times the density of water. It sinks until the water it displaces weighs as much as the ball. If the submerged depth is $h$, the submerged part is a spherical cap of volume $\frac{\pi h^2}{3}(3-h)$, and the balance reads

$$
\frac{\pi h^2}{3}(3-h)=0.6\cdot\frac{4\pi}{3}
\quad\Longrightarrow\quad
f(h)=h^3-3h^2+2.4=0.
$$

The physics hands us a bracket. With $h=0$ nothing is submerged and the ball is too heavy; with $h=2$ it is fully submerged and pushed up too strongly. Indeed $f(0)=2.4$ and $f(2)=-1.6$.

**Step 1.** The midpoint is $c_1=1$ and $f(1)=1-3+2.4=0.4$. This is positive, like $f(0)$, so $1$ replaces $0$ and the bracket becomes $[1,2]$. The ball floats more than half submerged.

**Step 2.** The midpoint is $c_2=1.5$ and $f(1.5)=3.375-6.75+2.4=-0.975$. This is negative, like $f(2)$, so the bracket becomes $[1,1.5]$.

Continuing in the same way:

| $k$ | bracket | midpoint $c_k$ | $f(c_k)$ | actual error | bound $2/2^k$ |
| --: | :-- | --: | --: | --: | --: |
| 1 | $[0,\thinspace2]$ | $1$ | $0.4000$ | $0.1341$ | $1.0000$ |
| 2 | $[1,\thinspace2]$ | $1.5$ | $-0.9750$ | $0.3659$ | $0.5000$ |
| 3 | $[1,\thinspace1.5]$ | $1.25$ | $-0.3344$ | $0.1159$ | $0.2500$ |
| 4 | $[1,\thinspace1.25]$ | $1.125$ | $0.0270$ | $0.0091$ | $0.1250$ |
| 5 | $[1.125,\thinspace1.25]$ | $1.1875$ | $-0.1559$ | $0.0534$ | $0.0625$ |
| 6 | $[1.125,\thinspace1.1875]$ | $1.15625$ | $-0.0649$ | $0.0221$ | $0.0313$ |
| 7 | $[1.125,\thinspace1.15625]$ | $1.140625$ | $-0.0191$ | $0.0065$ | $0.0156$ |

The errors are measured against the root $\alpha=1.134138$. The ball sits a little more than $1.13$ decimetres deep.

![Four midpoints on the curve above a stack of brackets, each half as long as the one before and all containing the root](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/1_root_and_extrema_finding/resources/plots/bisection_brackets.svg)

The bars in the lower panel are the brackets from the table. Follow the dashed line downward: it passes through every bar, which is the guarantee, while the orange midpoints jump from one side of it to the other.

## The error bound, not the error, halves

Look again at the error column. The fourth midpoint happened to land within $0.0091$ of the root, and the fifth was almost six times worse. Bisection uses only the sign of $f(c)$. When it hits a nearly perfect point it has no way of noticing, and it goes on to the middle of the remaining interval.

![Midpoint error zigzagging below the straight line of the guaranteed bound on a logarithmic axis](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/1_root_and_extrema_finding/resources/plots/bisection_error.svg)

On a logarithmic axis the bound is a straight line. The actual error zigzags beneath it, sometimes touching, never crossing. So it is the *guarantee* that improves by a factor of two per step; single errors may go up. This is worth knowing when you test an implementation: checking that every error is smaller than the previous one would fail on correct code.

## In code

```python
for _ in range(max_iterations):
    c = (a + b) / 2
    fc = f(c)

    if fc == 0 or (b - a) / 2 < tol or c in (a, b):
        return c
    if np.sign(fc) == np.sign(fa):
        a = c
    else:
        b = c
```

Before the loop, `bisection_search` returns an endpoint at once if the function is exactly zero there, and raises a `ValueError` if the endpoint values have the same sign. If `max_iterations` runs out it also raises, rather than returning a number that has not met the tolerance. Only one new function value is needed per step. For the floating ball with the default `tol=1e-8` it evaluates $f$ 30 times, twice at the ends and at 28 midpoints, and lands $8\times10^{-10}$ from the root.

Notice what the tolerance is compared with. The test $(b-a)/2<\text{tol}$ limits the error in $x$, which is what the bound above is about. There is no test of the form $\lvert f(c)\rvert<\text{tol}$. A small *residual* is not the same thing as a small error, as the last example below shows. For a bracket shorter than $1$ the tolerance is taken relative to its length, so a root near $10^{-12}$ in a bracket of that size is resolved as well.

The code compares signs instead of testing $f(a)f(c)<0$ as we do on paper. If both values are around $10^{-200}$, their product is too small for a floating-point number and becomes zero, and the test would give the wrong answer.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/1_root_and_extrema_finding/bisection_search/implementation/bisection_search.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/1_root_and_extrema_finding/bisection_search/examples/example.ipynb)

## When the guarantee does not apply

Bisection fails only when one of its assumptions does. The figure shows three ways this happens.

![Three panels: a pole of 1/x mistaken for a root, a double root with no sign change, and a flat ninth power whose values are tiny well away from the root](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/1_root_and_extrema_finding/resources/plots/bisection_pitfalls.svg)

**A sign change without continuity.** The function $1/x$ is negative at $-1$ and positive at $2$, so the starting test passes. The method faithfully closes in on the sign change and returns $1.9\times10^{-9}$. That is a pole. The function value there is about $5\times10^8$, so a look at $f(c)$ exposes the mistake.

**A root without a sign change.** The function $(x-1)^2$ touches zero at $x=1$ and stays positive on both sides. No bracket exists, and on $[0,2]$ the code raises an error. Every root of even multiplicity behaves this way. Look for a minimum of $\lvert f\rvert$ instead, or for a root of $f'$.

**A very flat function.** For $(x-1)^9$ on $[0,3]$ the third midpoint is $1.125$, where the value is only $0.125^9\approx7.5\times10^{-9}$. It is tempting to stop there: with a tolerance of $10^{-8}$ on $\lvert f\rvert$ the search would be over after five evaluations, and $x$ would be off by $0.125$. A residual can be turned into an error only if the slope is known: if $\lvert f'\rvert\ge m>0$ between $c$ and the root, then $\lvert c-\alpha\rvert\le\lvert f(c)\rvert/m$. Here the slope at the root is zero and no such $m$ exists. The same trap opens when $f$ is merely measured in small units, as in $10^{-12}(x-1)$, whose values on $[0,5]$ are all below $10^{-8}$. Since `bisection_search` watches only the bracket, it is not affected. It spends 31 evaluations on the flat function and lands $1.9\times10^{-9}$ from the root. If you write your own loop, do the same.

Two smaller points deserve care. A bracket may contain several roots, and bisection then finds one of them without saying that there are others: $(x-1)(x-2)(x-3)$ gives $3$ when started on $[0,5]$ but $1$ when started on $[0,3.5]$. And floating-point numbers have gaps, so a bracket cannot be halved forever. Near $\alpha=1$ a tolerance below about $10^{-16}$ can never be met in $x$. When the midpoint coincides with one of the ends, no number is left between them, and the code returns it as the best possible answer.

## When to use it

Choose bisection when you have a bracket and want an answer you can trust, when $f$ is noisy or has kinks so that slopes mean little, or when only the sign of the outcome is observable, as in "the beam broke" or "it did not".

If evaluations are expensive and $f$ is smooth, the [secant method](https://github.com/djeada/Numerical-Methods/blob/master/notes/1_root_and_extrema_finding/secant_method.md) or [Newton's method](https://github.com/djeada/Numerical-Methods/blob/master/notes/1_root_and_extrema_finding/newtons_method.md) reaches the same accuracy in far fewer. A common combination is to take a few bisection steps to get close and then switch. Brent's method, described in the [overview](https://github.com/djeada/Numerical-Methods/blob/master/notes/1_root_and_extrema_finding/root_finding.md), automates that idea and keeps the bracket throughout.
