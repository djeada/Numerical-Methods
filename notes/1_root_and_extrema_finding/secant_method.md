# Secant Method

[Newton's method](https://github.com/djeada/Numerical-Methods/blob/master/notes/1_root_and_extrema_finding/newtons_method.md) follows the tangent line down to zero, and for that it needs a derivative. Often there is none: $f$ may be the output of a simulation, or its derivative may cost as much as $f$ itself. The secant method makes do with what has already been computed. It draws a straight line through the last two points on the graph and follows that line to zero instead.

The replacement costs surprisingly little speed. Per step the secant method is a bit slower than Newton's, but it needs only one new function value per step, and measured by evaluations it usually comes out ahead.

## The update

Let $x_{n-1}$ and $x_n$ be the two latest guesses. The line through their points on the graph has slope

$$
s_n=\frac{f(x_n)-f(x_{n-1})}{x_n-x_{n-1}}.
$$

Starting at height $f(x_n)$ and moving with slope $s_n$, the line reaches zero at $x_n-f(x_n)/s_n$. Written out,

```math
x_{n+1}=x_n-f(x_n)\,\frac{x_n-x_{n-1}}{f(x_n)-f(x_{n-1})}.
```

This is Newton's formula with $f'(x_n)$ replaced by a [backward difference](https://github.com/djeada/Numerical-Methods/blob/master/notes/3_differentiation/backward_difference.md) over the last step. As the guesses close in on the root, the two points move together and the secant slope approaches the true derivative, without anyone having to choose a step size.

## Worked example

Take the same problem as in the Newton note, $f(x)=x^2-2$ with root $\sqrt2=1.414214$, and start from $x_0=1$ and $x_1=2$.

$$
x_2=2-2\cdot\frac{2-1}{2-(-1)}=1.333333.
$$

Now drop $x_0$ and use $x_1=2$ and $x_2=1.333333$, where $f=2$ and $f=-0.222222$:

$$
x_3=1.333333+0.222222\cdot\frac{1.333333-2}{-0.222222-2}=1.4.
$$

![Three secant steps for x squared minus 2, with the line and the curve merging as the points close in](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/1_root_and_extrema_finding/resources/plots/secant_steps.svg)

In each panel the filled dots are the two points in use and the open circle is where their line meets zero. In the first panel the line is a rough approximation of the curve. By the third the two can no longer be told apart.

| $n$ | $x_n$ | error $e_n$ | $e_n/(e_{n-1}e_{n-2})$ | $-\log_{10}\lvert e_n\rvert$ |
| --: | --: | --: | --: | --: |
| 2 | $1.3333333333$ | $-8.1\times10^{-2}$ | $0.3333$ | $1.09$ |
| 3 | $1.4000000000$ | $-1.4\times10^{-2}$ | $0.3000$ | $1.85$ |
| 4 | $1.4146341463$ | $4.2\times10^{-4}$ | $0.3659$ | $3.38$ |
| 5 | $1.4142114385$ | $-2.1\times10^{-6}$ | $0.3553$ | $5.67$ |
| 6 | $1.4142135621$ | $-3.2\times10^{-10}$ | $0.3535$ | $9.50$ |

The last column counts correct decimals. Each entry is roughly the sum of the two before it, plus about $0.45$: for example $3.38+1.85+0.45=5.68$. Numbers that grow by adding the previous two are Fibonacci numbers, and this is where the golden ratio enters.

## Why the order is 1.618

Let $r$ be a simple root and $e_n=x_n-r$. Near $r$ we can write

```math
f(r+e)\approx f'(r)\,(e+Ce^2),\qquad C=\frac{f''(r)}{2f'(r)}.
```

Put this into the update. The common factor $f'(r)$ cancels, and the denominator factors because $e_n^2-e_{n-1}^2=(e_n-e_{n-1})(e_n+e_{n-1})$:

```math
e_{n+1}\approx e_n-\frac{e_n(1+Ce_n)(e_n-e_{n-1})}{(e_n-e_{n-1})\bigl(1+C(e_n+e_{n-1})\bigr)}
=e_n-e_n\,\frac{1+Ce_n}{1+C(e_n+e_{n-1})}.
```

For small errors the fraction is approximately $1-Ce_{n-1}$. The two copies of $e_n$ cancel and what remains is a product:

```math
e_{n+1}\approx C\,e_n\,e_{n-1}.
```

Compare this with Newton's $e_{n+1}\approx C\thinspace e_n^2$. One of the two factors is the older, larger error, and that is the whole difference between the methods. In our example $C=1/(2\sqrt2)=0.3536$, which is the limit of the fourth column, and $-\log_{10}C=0.45$ is the constant we saw in the count of decimals.

To find the order, suppose $\lvert e_{n+1}\rvert\approx K\lvert e_n\rvert^p$ for large $n$. The same relation one step earlier says that $\lvert e_{n-1}\rvert$ behaves like $\lvert e_n\rvert^{1/p}$. The product $e_ne_{n-1}$ therefore behaves like $\lvert e_n\rvert^{1+1/p}$, and matching exponents gives

$$
p=1+\frac1p\quad\Longrightarrow\quad p^2-p-1=0\quad\Longrightarrow\quad p=\frac{1+\sqrt5}{2}\approx1.618.
$$

This is faster than any linear method and slower than the order $2$ of Newton. Like Newton's result it holds near a simple root of a smooth function. At a multiple root the convergence is only linear.

## Steps or evaluations?

A Newton step needs $f$ and $f'$. A secant step needs one new value of $f$, because the other is left over from before. If both functions cost the same, two secant steps can be had for the price of one Newton step. Two steps raise the error to the power $1.618^2=2.618$, against $2$ for Newton.

![Error against updates, where Newton is ahead, and against evaluations, where the secant method is ahead](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/1_root_and_extrema_finding/resources/plots/secant_vs_newton.svg)

Both panels show the same runs on $x^2-2$. Counted in steps, Newton is ahead. Counted in evaluations, the order is reversed: after six, Newton is at $2\times10^{-6}$ and the secant method at $3\times10^{-10}$. When the derivative is almost free, as it often is for polynomials and exponentials, the left panel is the relevant one.

## When it goes wrong

The secant method keeps the two *latest* points, not two points on opposite sides of the root. So it has no bracket and no guarantee. Guesses may wander, and two kinds of trouble stand out because they look like success: the steps become short, although no root is near.

**Running away.** The function $xe^{-x}$ has a single root at $0$, but it also decays to zero as $x\to\infty$. Start beyond the peak, at $x_0=2$ and $x_1=3$, and every secant line points to the right.

![Secant lines on the decaying tail of x times exp(-x), each landing further from the root at zero](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/1_root_and_extrema_finding/resources/plots/secant_runaway.svg)

The guesses are $4.23,\ 5.09,\ 5.98,\ 6.81,\dots$. In exact arithmetic they would grow forever. In double precision $e^{-x}$ eventually underflows, and at $744.5$ the step shrinks to nothing. Starting from $0.2$ and $0.5$ instead, the method finds the root at $0$.

**Stopping at a point that is not a root.** For $x^{10}-1$ with $x_0=0$ and $x_1=1.3$, the third and fourth guesses are $0.0943$ and $0.1818$. Both have $f\approx-1$, so their line is almost horizontal and throws the next guess out to about $2.2$ million. The line back from there is almost vertical, lands on $0.1818$ again, and the step after that is tiny. A tiny step is what a simple stopping test waits for, and it would report $0.1818$ as the root although $f(0.1818)\approx-1$.

What went wrong is the slope. The last secant joins two points that are two million apart, and it is steep because of the far one. At $0.1818$ itself the curve is flat. So before the code accepts a short step, it measures the slope afresh over a short distance $h$ and asks how far away the root should be:

$$
\lvert x_n-r\rvert\approx\frac{\lvert f(x_n)\rvert}{\lvert\text{slope}\rvert},\qquad
\text{slope}=\frac{f(x_n+h)-f(x_n)}{h}.
$$

At $0.1818$ this gives a distance of about $4.6\times10^5$, so the point is refused. Since the guesses have stopped moving as well, `secant_method` raises a `ValueError` that names the point and its value. The runaway example ends in the same way. After a genuine convergence the estimated distance is tiny, and the check costs one evaluation.

No check can see what the arithmetic hides. If the runaway is started from $2$ and $4$, it reaches $745.2$, where $xe^{-x}$ is stored as exactly zero. As far as the computer is concerned that is a root, and it is returned. Ask whether the answer is where you expected it.

A third failure is easy to detect. If $f(x_n)=f(x_{n-1})$ the secant is horizontal, there is no crossing, and the code raises an error. For $x^2-4$ this happens immediately with the symmetric start $x_0=-1$, $x_1=1$.

A bad first step is not always fatal. For $x^2-4$ started from $0$ and $1$, the second secant step begins at $x_2=4$, further from the root $2$ than before. The sequence then continues $1.6,\ 1.8571,\ 2.0165,\ 1.9994$ and settles down.

## In code

```python
x2 = x1 - f1 * (x1 - x0) / (f1 - f0)
f2 = f(x2)
if np.abs(x2 - x1) < tol + 4 * EPS * np.abs(x2):
    if _root_is_near(f, x2, f2, tol):
        return x2
    if x2 == x1:
        raise ValueError(...)  # stuck at a point that is not a root
x0, f0, x1, f1 = x1, f1, x2, f2
```

The last line carries the function values along with the points, and the economy described above depends on it: each pass evaluates $f$ once. Solving $x^2-2$ from $1$ and $2$ to `tol=1e-10` takes 10 evaluations, namely two at the start, one for each of seven steps, and one for the final check. That check, `_root_is_near`, accepts $x_2$ if the estimated distance to the root is at most $10h$, where $h$ is `tol` or $1.5\times10^{-8}\lvert x_2\rvert$, whichever is larger. The term with `EPS`, the machine precision, matters for large roots, where neighbouring floating-point numbers may be further apart than `tol`.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/1_root_and_extrema_finding/secant_method/implementation/secant_method.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/1_root_and_extrema_finding/secant_method/examples/example.ipynb)

## When to use it

The secant method is the natural choice when $f$ is smooth, the derivative is missing or costly, and you have two reasonable guesses. Pick them close to the root, on a stretch where $f$ is clearly rising or falling; they need not enclose it.

When you do have a bracket, there is no reason to give it up. [Bisection](https://github.com/djeada/Numerical-Methods/blob/master/notes/1_root_and_extrema_finding/bisection_method.md) keeps it at the cost of speed, and Brent's method, compared with the others in the [overview](https://github.com/djeada/Numerical-Methods/blob/master/notes/1_root_and_extrema_finding/root_finding.md), takes secant-like steps while keeping the bracket as insurance.
