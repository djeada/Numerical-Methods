# Picard's Iteration Method

Most ODE solvers build a solution point by point, moving forward in time. Picard iteration works differently. It starts with a guess for the *entire* solution curve, feeds that curve into the differential equation, and gets a better curve back. Then it repeats.

Its main use is not speed. It is the cleanest way to see why a differential equation has a solution at all, why that solution is usually unique, and what goes wrong when it is not. The same idea, applied inside a single time step, also drives the solver in this repository.

## From a differential equation to an integral

Consider

$$
y'(t)=f(t,y(t)),\qquad y(t_0)=y_0.
$$

Integrate both sides from $t_0$ to $t$ and use the initial value:

```math
y(t)=y_0+\int_{t_0}^{t}f(s,y(s))\,ds.
```

This integral equation says exactly the same as the original problem, with the initial condition built in. It does not solve anything yet, because the unknown $y$ appears on both sides. But it suggests a procedure. Put a guess on the right, and read off a new function on the left:

```math
y_{n+1}(t)=y_0+\int_{t_0}^{t}f(s,y_n(s))\,ds.
```

The usual first guess is the constant function $y_0(t)=y_0$. Note that the subscript $n$ counts *iterations*, not time steps. Each $y_n$ is a whole function of $t$.

If we write $T$ for the operation on the right, the iteration is $y_{n+1}=Ty_n$ and a solution is a function with $Ty=y$. Picard iteration is [fixed-point iteration](https://github.com/djeada/Numerical-Methods/blob/master/notes/1_root_and_extrema_finding/relaxation_method.md) in which the unknown is a curve instead of a number.

## The iterates build a Taylor series

Start with the simplest equation, $y'=y$ with $y(0)=1$. From $y_0(t)=1$ we get

```math
y_1=1+\int_0^t1\,ds=1+t,\qquad
y_2=1+\int_0^t(1+s)\,ds=1+t+\frac{t^2}{2},\qquad
y_3=1+t+\frac{t^2}{2}+\frac{t^3}{6}.
```

Every pass adds the next term of the Taylor series of $e^t$. The integral does the work: it raises each power by one and divides by the new exponent.

## Worked example

Now an equation with an extra term,

$$
y'=t+y,\qquad y(0)=1,\qquad\text{with exact solution } y(t)=2e^t-t-1.
$$

**First pass.** Insert $y_0=1$:

```math
y_1(t)=1+\int_0^t(s+1)\,ds=1+t+\frac{t^2}{2}.
```

**Second pass.** Insert $y_1$. The integrand is $s+1+s+\frac{s^2}{2}$, so

$$
y_2(t)=1+t+t^2+\frac{t^3}{6}.
$$

**Third pass.** The integrand is $s+1+s+s^2+\frac{s^3}{6}$, so

$$
y_3(t)=1+t+t^2+\frac{t^3}{3}+\frac{t^4}{24}.
$$

The Taylor series of the exact solution is $1+t+t^2+\frac{t^3}{3}+\frac{t^4}{12}+\cdots$. The iterate $y_n$ agrees with it through $t^n$, and its last term is still wrong; the next pass repairs it. At $t=1$, where the exact value is $2e-2=3.436564$:

| $n$ | $y_n(1)$ | error $y(1)-y_n(1)$ | bound $2.436564/n!$ |
| --: | --: | --: | --: |
| $0$ | $1$ | $2.436564$ | $2.436564$ |
| $1$ | $2.5$ | $0.936564$ | $2.436564$ |
| $2$ | $3.166667$ | $0.269897$ | $1.218282$ |
| $3$ | $3.375$ | $0.061564$ | $0.406094$ |
| $4$ | $3.425$ | $0.011564$ | $0.101523$ |
| $5$ | $3.434722$ | $0.001841$ | $0.020305$ |

The last column comes from the convergence proof below.

![Picard iterates y0 to y5 for y' = t + y peeling away from the exact solution later and later, and their errors falling faster than geometrically](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/7_ordinary_differential_equations/resources/plots/picard_iterates.svg)

In the left panel, look at where each orange curve leaves the blue one. The first iterates are good only near $t=0$, and each pass extends the region of agreement to the right. The right panel shows the error at three fixed times. The lines bend downward, so convergence is faster than geometric. At $t=3$ it is slower to get going but wins in the end.

## Why it converges

Suppose $f$ is **Lipschitz** in $y$: there is a constant $L$ with

```math
|f(t,y)-f(t,z)|\le L\,|y-z|.
```

Take two functions $y$ and $z$ and apply $T$ to both. The initial value cancels, and for $t\ge t_0$

```math
|(Ty)(t)-(Tz)(t)|\le\int_{t_0}^{t}L\,|y(s)-z(s)|\,ds.
```

Let $\Vert y-z\Vert$ be the largest distance between the two curves on $[t_0,t_0+a]$. The integral is at most $La\thinspace\Vert y-z\Vert$, so

```math
\|Ty-Tz\|\le La\,\|y-z\|.
```

If $La<1$, each pass brings any two curves closer together by at least that factor. The contraction mapping theorem then gives two conclusions at once. The iterates converge to a curve satisfying $Ty=y$, so a solution **exists**. Two different solutions would both be left in place by $T$ and yet be pulled closer together, which is impossible, so the solution is **unique**.

### A sharper estimate

At $t=1$ in the example, $L=1$ and $a=1$. Then $La=1$ and the argument just fails, although the table shows excellent convergence. The estimate wasted information: near $t_0$ the integral is short, so the error there is far smaller than the maximum.

Keep the dependence on $t$. Let $E$ be the largest initial error $|y_0-y|$ on the interval. The first pass gives an error of at most $L(t-t_0)E$. Inserting that into the integral, the second gives at most $L^2E\int_{t_0}^{t}(s-t_0)\thinspace ds=\frac{L^2(t-t_0)^2}{2}E$, and after $n$ passes

```math
|y_n(t)-y(t)|\le\frac{\bigl(L(t-t_0)\bigr)^n}{n!}\,E.
```

The factorial eventually beats any power, so the iteration converges on *every* finite interval, provided the same $L$ works for all $y$. For the example at $t=1$ this is the bound $2.436564/n!$ in the table. If $L(t-t_0)$ is large, though, the bound first grows before the factorial takes over, as the dashed line for $t=3$ shows. Long intervals need many iterations.

## When the assumptions fail

For most nonlinear equations a single constant $L$ works only while $y$ stays in a bounded range. We must therefore make sure that the iterates do not wander off. If $|f|\le M$ while $|y-y_0|\le b$, then $|(Ty)(t)-y_0|\le aM$, so choosing $aM\le b$ keeps every iterate inside the band. This gives existence on a *short* interval, which is the **Picard–Lindelöf theorem**.

Take $y'=y^2$, $y(0)=1$. In the band $|y-1|\le b$ the slope is at most $M=(1+b)^2$, so we may use $a=b/(1+b)^2$. This is largest at $b=1$, where $a=\frac14$. The theorem therefore guarantees a solution up to $t=0.25$. The actual solution, $y=1/(1-t)$, lives until $t=1$ and then becomes infinite. The guarantee is cautious, but it is right to be local.

![Left: Picard iterates for y' = y squared following 1/(1-t) and growing without limit beyond t = 1. Right: iterates for y' = sqrt(y) reaching different solutions from two starting guesses](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/7_ordinary_differential_equations/resources/plots/picard_failures.svg)

On the left the iterates follow the solution for $t<1$. Beyond the dashed line they are still ordinary polynomials with finite values, but there is nothing for them to approach. At $t=1.2$ iterates 3 to 6 give $7.97$, $15.95$, $36.7$ and $110.4$. A computation that returns finite numbers is not proof that a solution exists.

The right panel shows a different failure, for

$$
y'=\sqrt y,\qquad y(0)=0.
$$

The square root is continuous, but its slope is infinite at $0$, so no Lipschitz constant exists there. Try the usual starting guess $y_0(t)=0$: the integral is zero and every iterate is zero. That is a legitimate solution. Now start from $y_0(t)=t$ instead. If an iterate is $c\thinspace t^p$, the next is

```math
\int_0^t\sqrt c\,s^{p/2}\,ds=\frac{\sqrt c}{\frac p2+1}\,t^{p/2+1}.
```

The exponents run $1,\ 1.5,\ 1.75,\ 1.875,\dots$ toward $2$, and the coefficients approach the number satisfying $c=\sqrt c/2$, which is $c=\frac14$. The limit $t^2/4$ is a second solution of the same problem. There are infinitely many more, which stay at zero for a while and then take off. The equation does not determine its own future, and the starting guess silently made the choice.

## Computing the integrals numerically

For most equations the integrals cannot be done by hand. We can store each iterate on a grid and use a quadrature rule such as the trapezoidal rule. Two separate errors then appear: the **iteration error** from stopping after $n$ passes, and the **quadrature error** from the grid.

![Left: error of whole-function Picard iteration on three grids, falling and then stalling. Right: relative change per inner iteration of the midpoint step for three values of hL/2](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/7_ordinary_differential_equations/resources/plots/picard_discrete_errors.svg)

In the left panel all grids share the same rapid descent, and then each hits its own floor: $4.5\times10^{-3}$ with 10 intervals, $2.8\times10^{-4}$ with 40 and $1.8\times10^{-5}$ with 160. More passes do not lower the floor; only a finer grid does. (The small dip before the floor is a lucky cancellation of the two errors.)

## What the repository's `picard_method` does

The function in this repository is **not** the whole-function iteration described so far. It is a time-stepping method that uses Picard-style substitution inside each step. The step itself is the **implicit midpoint rule**,

```math
y_{n+1}=y_n+h\,f\!\left(t_n+\frac h2,\;\frac{y_n+y_{n+1}}2\right),
```

where now $n$ counts time steps. The unknown $y_{n+1}$ appears on both sides, and the function finds it by repeated substitution:

```python
y_next = y_prev
for _ in range(max_iterations):
    y_new = y_prev + hi * slope(t[i] + 0.5 * hi, 0.5 * (y_prev + y_next))
    change = np.max(np.abs(y_new - y_next))
    y_next = y_new
    if change <= tol * max(np.max(np.abs(y_next)), np.max(np.abs(y_prev))):
        break
else:
    raise ValueError("Iteration did not converge ...")
```

Here `slope` is $f$ with its result turned into an array. The tolerance is relative to the size of the solution, so changing the units of $y$ does not change the number of iterations. The full code also stops early, with a similar error, if the values overflow.

Try one step of $h=0.5$ on $y'=t+y$ with $y(0)=1$. The substitution is $v\leftarrow1+0.5\bigl(0.25+\tfrac{1+v}2\bigr)$, and from $v=1$ it produces

```math
1.625,\quad 1.78125,\quad 1.820313,\quad 1.830078,\quad\dots\;\to\;1.833333.
```

Each change is a quarter of the one before. In general the substitution contracts by the factor $q=hL/2$, because $v$ enters $f$ halved and is then multiplied by $h$. Once a change is $\Delta$, the remaining error of the inner solve is at most $\frac{q}{1-q}\Delta$. The exact solution at $t=0.5$ is $1.797443$; the remaining difference is the error of the midpoint rule itself, which no amount of inner iteration removes. The rule is second-order accurate.

The right panel above shows what happens when $q$ approaches one, for $y'=-50(y-\cos t)$ with $L=50$. At $q=0.25$ the tolerance is reached in twelve iterations. At $q=0.9$ progress is so slow that a run to $t=1.5$ averages 104 evaluations per step. At $q=1.05$ each value overshoots further than the last, the relative change never becomes small, and the function raises an error.

This is a real limitation. The implicit midpoint rule is stable for every step size on decaying problems, but *solving it by substitution* brings back a limit $h<2/L$, the same as explicit Euler's. For stiff equations the inner equation should be solved by Newton's method. On oscillators, however, the function shines: on $x''=-x$ the midpoint rule preserves the energy $\frac12(x^2+v^2)$ exactly, up to the inner tolerance.

As in the chapter's other solvers, the last step is shortened when necessary so that the grid ends at `t_end`, and results have shape `(n + 1,)` or `(n + 1, d)`.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/7_ordinary_differential_equations/picard/implementation/picard.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/7_ordinary_differential_equations/picard/examples/example.ipynb)

## When to use it

Use whole-function Picard iteration to prove things, to derive the first few terms of a series by hand, or to solve integral equations that have no differential form. Each pass costs an integral over the whole interval, so for ordinary computation [RK4](https://github.com/djeada/Numerical-Methods/blob/master/notes/7_ordinary_differential_equations/runge_kutta.md) reaches the same accuracy with far less work.

Use `picard_method` for non-stiff problems where preserving energy matters over long times. If it reports that the iteration did not converge, shorten the step or switch to a solver built for stiff equations.
