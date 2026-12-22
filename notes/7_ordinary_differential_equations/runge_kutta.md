# Runge–Kutta Methods

To cross one step of a differential equation we need the average slope of the solution during that step. Euler's method guesses it from a single sample at the start. A Runge–Kutta method takes several samples inside the step, each one using the previous ones to decide where to look, and combines them so that their errors cancel.

The most widely used member of the family takes four samples and is called **RK4**. Halving its step divides the error by about sixteen. It needs no derivatives of $f$, only values of $f$ itself, and fits in five lines of code. This note builds RK4 on one example, explains where its weights come from, and shows how to check its error and where it fails.

## Four looks at one step

The problem is $u'=f(t,u)$ with a known current value $u_n$ at time $t_n$. RK4 computes four slopes, called *stages*:

```math
\begin{aligned}
k_1&=f(t_n,\;u_n),\\
k_2&=f\!\left(t_n+\tfrac h2,\;u_n+\tfrac h2k_1\right),\\
k_3&=f\!\left(t_n+\tfrac h2,\;u_n+\tfrac h2k_2\right),\\
k_4&=f(t_n+h,\;u_n+hk_3),
\end{aligned}
```

and moves along their weighted average:

```math
u_{n+1}=u_n+\frac h6\,(k_1+2k_2+2k_3+k_4).
```

Let us do one deliberately huge step, $h=1$, on

```math
u'=t\,u,\qquad u(0)=1,\qquad\text{with exact solution } u(t)=e^{t^2/2}.
```

![The four RK4 stages for u' = tu with h = 1, each drawn as a short slope segment where it is evaluated, and the final step](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/7_ordinary_differential_equations/resources/plots/rk4_stages.svg)

Follow the orange segment from panel to panel.

1. At the start, $k_1=0\cdot1=0$. The curve is flat here, and Euler would conclude that nothing is going to happen.
2. Go half a step along $k_1$. We arrive at $t=0.5$, $u=1$, where $k_2=0.5\cdot1=0.5$.
3. Go back to the start and take half a step along $k_2$. We arrive at $u=1+0.5(0.5)=1.25$, where $k_3=0.5\cdot1.25=0.625$. This is a second opinion about the middle, and a better informed one.
4. Go back again and take the full step along $k_3$. We arrive at $u=1.625$, where $k_4=1\cdot1.625=1.625$.

The weighted average gives

$$
u_1=1+\frac16\bigl(0+2(0.5)+2(0.625)+1.625\bigr)=1+\frac{3.875}{6}=1.645833.
$$

The exact value is $e^{1/2}=1.648721$. The method crossed the whole interval in one stride with an error of $-0.0029$, while Euler's error is $-0.65$.

Here is what refinement does to the error at $t=1$:

| $h$ | RK4 value | error | ratio to previous |
| --: | --: | --: | --: |
| $1$ | $1.6458333333$ | $-2.89\times10^{-3}$ | |
| $0.5$ | $1.6485277017$ | $-1.94\times10^{-4}$ | $14.9$ |
| $0.25$ | $1.6487097361$ | $-1.15\times10^{-5}$ | $16.8$ |
| $0.125$ | $1.6487206103$ | $-6.60\times10^{-7}$ | $17.5$ |
| $0.0625$ | $1.6487212322$ | $-3.85\times10^{-8}$ | $17.2$ |

The ratios hover around $16=2^4$, the mark of a **fourth-order** method: the global error is $O(h^4)$, and the local error of one step is $O(h^5)$.

## Where the weights come from

There is a familiar rule hiding in the formula. If $f$ depends only on $t$, solving the equation is just integration. The two middle stages are then equal, and the update becomes

$$
u_{n+1}=u_n+\frac h6\Bigl[f(t_n)+4f\bigl(t_n+\tfrac h2\bigr)+f(t_n+h)\Bigr],
$$

which is Simpson's rule. RK4 extends Simpson's rule to slopes that depend on the unknown $u$. The middle weight $4$ is split between two estimates because the first of them is not accurate enough on its own.

To justify the claim of fourth order, compare Taylor series, as in the [Heun note](https://github.com/djeada/Numerical-Methods/blob/master/notes/7_ordinary_differential_equations/heuns_method.md). Any explicit Runge–Kutta method with $s$ stages has the form

```math
k_i=f\Bigl(t_n+c_ih,\;u_n+h\sum_{j<i}a_{ij}k_j\Bigr),\qquad
u_{n+1}=u_n+h\sum_{i=1}^sb_ik_i,\qquad c_i=\sum_ja_{ij}.
```

The numbers are usually collected in a **Butcher tableau**, with $c$ on the left, the matrix $A=(a_{ij})$ in the middle and the weights $b$ at the bottom. For RK4:

```math
\begin{array}{c|cccc}
0 & & & & \\
\frac12 & \frac12 & & & \\
\frac12 & 0 & \frac12 & & \\
1 & 0 & 0 & 1 & \\ \hline
 & \frac16 & \frac13 & \frac13 & \frac16
\end{array}
```

Expand the stages. To first order, $k_i=f+hc_i(f_t+f_uf)+O(h^2)$, where everything on the right is evaluated at the start of the step. Inserting this in the update gives

$$
u_{n+1}=u_n+h\Bigl(\sum b_i\Bigr)f+h^2\Bigl(\sum b_ic_i\Bigr)(f_t+f_uf)+O(h^3).
$$

The true solution has coefficients $1$ and $\frac12$ in these places, so we need $\sum b_i=1$ and $\sum b_ic_i=\frac12$. Continuing to higher powers brings in new combinations of derivatives of $f$, and each combination must match separately. Up to order four there are eight **order conditions**:

| order | conditions |
| --- | --- |
| 1 | $\sum b_i=1$ |
| 2 | $\sum b_ic_i=\frac12$ |
| 3 | $\sum b_ic_i^2=\frac13,\quad \sum b_ia_{ij}c_j=\frac16$ |
| 4 | $\sum b_ic_i^3=\frac14,\quad \sum b_ic_ia_{ij}c_j=\frac18,\quad \sum b_ia_{ij}c_j^2=\frac1{12},\quad \sum b_ia_{ij}a_{jk}c_k=\frac1{24}$ |

Checking RK4 is arithmetic. With $c=(0,\frac12,\frac12,1)$ and $b=(\frac16,\frac13,\frac13,\frac16)$, for instance,

$$
\sum b_ic_i^2=\tfrac13\cdot\tfrac14+\tfrac13\cdot\tfrac14+\tfrac16\cdot1=\tfrac13.
$$

For the second condition of order three, first form $\sum_ja_{ij}c_j=(0,0,\frac14,\frac12)$. The weighted sum is then $\frac13\cdot\frac14+\frac16\cdot\frac12=\frac16$. The remaining conditions hold too, so the local error is $O(h^5)$ when $f$ is smooth enough.

The pattern of one more stage for one more order stops here. Order five needs at least six stages, which is one reason four became the popular choice.

## What the order buys

![Error against the number of evaluations of f for Euler, Heun and RK4 on u' = tu](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/7_ordinary_differential_equations/resources/plots/rk4_error_vs_cost.svg)

The horizontal axis counts evaluations of $f$, so the comparison is fair: at each position RK4 uses steps four times as long as Euler's. With 64 evaluations the errors are $1.7\times10^{-2}$ for Euler, $7.2\times10^{-5}$ for Heun and $3.8\times10^{-8}$ for RK4.

At the lower right, RK4 stops improving at about $10^{-14}$. The formula could do better, but the rounding errors of thousands of additions cannot be removed by shortening the step. Beyond that point more work is wasted.

The advantage depends on smoothness. The order conditions came from Taylor series up to $h^4$, so if $f$ has a jump or a kink inside a step, that step loses its high order. The remedy is to make a step end exactly at the kink.

## How large is the error when there is no exact solution?

RK4 with a fixed step says nothing about its own accuracy. **Step doubling** is the simplest way to ask. Cross the same interval twice: once with a full step $h$, giving $u_h$, and once with two steps of $h/2$, giving $u_{h/2}$.

The leading local error of one step has the form $Ch^5$. Each half step contributes $C(h/2)^5$, so two of them contribute $2C(h/2)^5=\frac{1}{16}Ch^5$. Therefore

$$
u-u_h\approx Ch^5,\qquad u-u_{h/2}\approx\tfrac1{16}Ch^5.
$$

Subtracting removes the unknown $u$ and leaves $u_{h/2}-u_h\approx\frac{15}{16}Ch^5$, so

$$
u-u_{h/2}\approx\frac{u_{h/2}-u_h}{15}.
$$

In our example the full step gave $u_h=1.6458333$ and two half steps give $u_{h/2}=1.6485277$. The estimate is

$$
\frac{1.6485277-1.6458333}{15}=1.80\times10^{-4},
$$

against a true error of $1.94\times10^{-4}$. It is right to within 8%, without using the exact solution.

This makes it possible to choose the step automatically. Suppose we want an error of $10^{-6}$ per step. The error scales like $h^5$, so we should multiply $h$ by about $(10^{-6}/1.80\times10^{-4})^{1/5}=0.354$. With a safety factor of $0.9$, the next attempt uses $h=0.319$. If a step fails the test, the solver repeats it with a smaller $h$; if it passes easily, the next step is longer.

Step doubling costs 11 evaluations for each pair of half steps, since the full step can reuse $k_1$. Production solvers use **embedded pairs** instead. They choose the tableau so that the same stages, combined with a second set of weights, give a result of a different order, and the difference is the error estimate. SciPy's default `RK45` works this way with six new evaluations per step. In either case the estimate is not a guarantee: it assumes that the $h^5$ term dominates.

## Stability: where RK4 breaks

For $u'=\lambda u$, write $z=h\lambda$. Working through the stages gives $u_{n+1}=R(z)u_n$ with

$$
R(z)=1+z+\frac{z^2}2+\frac{z^3}6+\frac{z^4}{24},
$$

the Taylor polynomial of $e^z$. The numerical solution stays bounded when $|R(z)|\le1$. For an equation that oscillates or for a system, $\lambda$ may be complex, so the stable values of $z$ form a region of the plane.

![Stability regions of Euler, Heun and RK4 in the complex plane, and RK4 on a stiff equation just inside and just outside its limit](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/7_ordinary_differential_equations/resources/plots/rk4_stability.svg)

On the negative real axis RK4 is stable down to $z\approx-2.785$, compared with $-2$ for Euler and Heun. That is a small gain for four evaluations: per evaluation, Euler covers a longer stable interval.

The right panel shows the consequence for the stiff equation $u'=-50(u-\cos t)$ with $u(0)=0$. The limit is $h=2.785/50=0.0557$. With $h=0.05$ the solution settles onto the true curve. With $h=0.0577$, only 15% longer, each step multiplies the deviation by $1.16$, and at $t=1.5$ the computed value is $-47.9$ instead of $0.09$. The true solution is by then as smooth as a cosine and could be followed with much longer steps. For such problems use an implicit method.

## Long simulations and energy

RK4's region includes a piece of the imaginary axis, up to $|z|=2\sqrt2\approx2.83$, so unlike Euler and Heun it can follow an undamped oscillation without blowing up. It does not follow it perfectly. For $x''=-x$, one step changes the energy by the factor

$$
|R(ih)|^2=1-\frac{h^6}{72}+\frac{h^8}{576},
$$

which is slightly less than one.

![Relative energy error of Euler, Heun and RK4 on a harmonic oscillator over 200 periods with h = 0.1](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/7_ordinary_differential_equations/resources/plots/rk4_energy_drift.svg)

All three lines rise steadily: the error of each step has the same sign, so nothing ever cancels. After 200 periods with $h=0.1$, Heun has gained 37% of the energy, while RK4 has lost only 0.017%. That is excellent for 200 orbits and possibly unacceptable for 200 million. Long simulations in mechanics and astronomy use *symplectic* methods such as leapfrog, whose energy error stays bounded instead of accumulating.

## In code

The loop body of `runge_kutta_4` is a transcription of the formulas:

```python
k1 = slope(ti, yi)
k2 = slope(ti + hi / 2, yi + hi * k1 / 2)
k3 = slope(ti + hi / 2, yi + hi * k2 / 2)
k4 = slope(ti + hi, yi + hi * k3)
y.append(yi + (hi / 6) * (k1 + 2 * k2 + 2 * k3 + k4))
```

The helper `slope` calls your $f$ and turns the result into an array, so $f$ may return a plain list. Each $k$ is a slope and $h$ multiplies the average once. Some books define $k_i$ as increments that already contain $h$; mixing the two conventions is a common bug.

The step is fixed, and there is no error estimate. If the interval is not a whole number of steps, the last one is shortened so the grid ends exactly at `t_end`. A scalar problem returns an array of shape `(n + 1,)`, a system of $d$ equations `(n + 1, d)`.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/7_ordinary_differential_equations/runge_kutta/implementation/runge_kutta.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/7_ordinary_differential_equations/runge_kutta/examples/example.ipynb)

## When to use it

Fixed-step RK4 is a sound default for smooth, non-stiff problems when you know roughly what step is needed: a pendulum, a circuit without extreme time constants, a trajectory. It is also the natural choice when a fixed time grid is imposed from outside.

If the solution has quiet and busy stretches, use an adaptive embedded pair, which puts the short steps where they are needed. If the step has to be tiny although the solution is smooth, the problem is stiff, and no explicit Runge–Kutta method will rescue it. If the right-hand side is rough or only two digits matter, Heun or Euler may be enough.
