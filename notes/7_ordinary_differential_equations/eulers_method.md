# Euler's Method

A differential equation tells you which way a quantity is moving at every instant, but not where it ends up. Euler's method finds out in the most direct way possible: look at the current slope, walk along it for a short time, then stop and look again. Repeating this turns a rule about rates of change into a table of values.

The problem it solves is the **initial value problem**

$$
u'(t)=f(t,u),\qquad u(t_0)=u_0.
$$

Here $f$ is a known function that returns the slope of the solution at time $t$ when its value is $u$, and $u_0$ is the known starting value. Euler's method is seldom the solver you would finally choose, but every idea needed for the better ones (local error, accumulated error, order, stability) appears here in its simplest form.

## One step at a time

Choose a step $h>0$, let $t_n=t_0+nh$, and write $u_n$ for the computed approximation to $u(t_n)$. If the slope stayed constant during the step, the solution would move along a straight line, so

```math
u_{n+1}=u_n+h\,f(t_n,u_n).
```

Everything on the right is already known when the step is taken. For that reason the method is called *explicit* Euler, or *forward* Euler.

We will follow a cup of coffee through the whole note. It starts at $90^\circ\mathrm{C}$ in a room at $20^\circ\mathrm{C}$ and cools at a rate proportional to the difference:

```math
u'=-0.1\,(u-20),\qquad u(0)=90,
```

with $t$ in minutes. The exact solution is $u(t)=20+70e^{-0.1t}$, so we can check every step.

![Euler steps with h = 5 and h = 2 drawn over the slope field of the cooling equation, with the exact curve](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/7_ordinary_differential_equations/resources/plots/euler_steps_on_slope_field.svg)

The short gray strokes are the **slope field**: at each point they show the direction the equation prescribes there. The exact curve is tangent to the strokes everywhere. Euler obeys them only at the orange dots and goes straight in between. Since the true curve is flattening out, a straight step always drops too far. Shorter steps consult the field more often and stay closer.

## Worked example

Take $h=5$ minutes. At the start the slope is $-0.1(90-20)=-7$ degrees per minute, so

$$
u_1=90+5(-7)=55.
$$

Now the coffee, as far as Euler knows, is at $55^\circ$. The slope there is $-0.1(55-20)=-3.5$, and

$$
u_2=55+5(-3.5)=37.5.
$$

Continuing to $t=20$:

| $n$ | $t_n$ | $u_n$ | slope $f(t_n,u_n)$ | exact $u(t_n)$ | error $u_n-u(t_n)$ |
| --: | --: | --: | --: | --: | --: |
| $0$ | $0$ | $90$ | $-7$ | $90$ | $0$ |
| $1$ | $5$ | $55$ | $-3.5$ | $62.46$ | $-7.46$ |
| $2$ | $10$ | $37.5$ | $-1.75$ | $45.75$ | $-8.25$ |
| $3$ | $15$ | $28.75$ | $-0.875$ | $35.62$ | $-6.87$ |
| $4$ | $20$ | $24.375$ | | $29.47$ | $-5.10$ |

The error does not simply pile up. It grows during the first two steps and then shrinks. To understand why, we need to separate the error made *in* a step from the error carried *into* it.

## The error of a single step

Suppose a step starts from the exact value $u(t_n)$. Taylor's theorem says that, if $u''$ is continuous,

```math
u(t_n+h)=u(t_n)+h\,u'(t_n)+\frac{h^2}{2}u''(\xi_n)
```

for some $\xi_n$ between $t_n$ and $t_n+h$. The equation tells us that $u'(t_n)=f(t_n,u(t_n))$, so the first two terms are exactly the Euler step. What is left over,

$$
\frac{h^2}{2}u''(\xi_n),
$$

is the **local error**. It is proportional to $h^2$ and to the curvature of the solution. (Some books divide it by $h$ and call the result the local truncation error. The method is the same; only the bookkeeping differs.)

For the coffee, $u''(0)=0.1^2\cdot 70=0.7$, so the first step should miss by about $\frac{25}{2}(0.7)=8.75$. The actual miss is $7.46$. The estimate is a little high because the curvature falls during the step.

## From local to global error

The second step does not start on the exact curve. It starts at $55^\circ$, on a *different* solution of the same equation: the one describing coffee that really was $55^\circ$ at $t=5$. Euler then makes a fresh local error relative to that curve.

![Euler points at t = 5, 10, 15 with the exact solution curves passing through them and the local error of each step marked](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/7_ordinary_differential_equations/resources/plots/euler_error_accumulation.svg)

Look at the second red bar. It runs from the dashed curve, $41.23^\circ$, down to Euler's $37.5^\circ$, a local error of $-3.73$. Meanwhile the first error of $-7.46$ has been carried forward by the equation itself, which pulls all curves toward room temperature, and has shrunk to $-7.46\thinspace e^{-0.5}=-4.52$. The sum is $-8.25$, the error in the table.

So the global error is a sum of local errors, each stretched or shrunk by the differential equation after it was made. In general we can bound it in three moves.

**Move 1: compare one step.** Let $e_n=|u_n-u(t_n)|$. Subtract the Taylor expansion from the Euler step:

$$
u_{n+1}-u(t_{n+1})=\bigl[u_n-u(t_n)\bigr]+h\bigl[f(t_n,u_n)-f(t_n,u(t_n))\bigr]-\frac{h^2}{2}u''(\xi_n).
$$

**Move 2: limit the slope error.** Suppose $f$ is *Lipschitz* in $u$, meaning $|f(t,u)-f(t,v)|\le L|u-v|$ for a constant $L$, and suppose $|u''|\le M$. Taking absolute values,

```math
e_{n+1}\le(1+hL)\,e_n+\frac{M}{2}h^2.
```

**Move 3: unroll the recurrence.** Starting from $e_0=0$ and summing the geometric series,

$$
e_n\le\frac{M}{2}h^2\sum_{k=0}^{n-1}(1+hL)^k
=\frac{Mh}{2L}\bigl[(1+hL)^n-1\bigr]
\le\frac{Mh}{2L}\bigl[e^{L(t_n-t_0)}-1\bigr].
$$

One power of $h$ has gone. Each local error is $O(h^2)$, but it takes $1/h$ steps to cross each unit of time, and $\frac1h\cdot h^2=h$. On a fixed time interval the **global error is $O(h)$**: Euler's method is first-order accurate.

The bound proves convergence, but it is usually pessimistic. For the coffee at $t=20$ with $h=5$ it allows an error of $112^\circ$, against an actual $5.1^\circ$. The Lipschitz constant $L$ knows how strongly $f$ reacts to $u$ but ignores the direction, so the bound assumes that errors grow. Here they decay: each step multiplies the old error by $1-0.1h$, which lies between $0$ and $1$. Replacing $1+hL$ by $1$ in the recurrence gives the smaller bound $\frac{M}{2}h\thinspace t=35^\circ$.

### A sharper prediction

For this equation we can do better than a bound. Euler multiplies $u-20$ by $1-0.1h$ at every step, so after $n=t/h$ steps the factor is

```math
(1-0.1h)^{t/h}=\exp\!\Bigl[\tfrac th\ln(1-0.1h)\Bigr]\approx\exp\!\Bigl[-0.1t-\tfrac{h}{2}(0.1)^2t\Bigr],
```

using $\ln(1-x)\approx-x-\frac{x^2}{2}$. Expanding the small second part of the exponent, the error should be close to $-\frac h2(0.1)^2\thinspace t\thinspace(70e^{-0.1t})$. At $t=20$:

| $h$ | steps | Euler $u(20)$ | error | predicted error |
| --: | --: | --: | --: | --: |
| $5$ | $4$ | $24.3750$ | $-5.0985$ | $-4.7367$ |
| $2.5$ | $8$ | $27.0079$ | $-2.4656$ | $-2.3684$ |
| $1.25$ | $16$ | $28.2647$ | $-1.2088$ | $-1.1842$ |
| $0.625$ | $32$ | $28.8752$ | $-0.5983$ | $-0.5921$ |

Halving the step halves the error, as first order promises. It also shows why the method is expensive: every extra decimal digit costs ten times as many steps.

## When the step is too long

Accuracy is only half of the story. Watch what happens to the coffee when $h$ grows.

![Euler solutions of the cooling equation with h = 5, 15, 20 and 25, showing smooth decay, damped oscillation, endless oscillation and growth](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/7_ordinary_differential_equations/resources/plots/euler_stability.svg)

With $h=15$ the first step lands at $-15^\circ$. The coffee has frozen, and it then bounces around room temperature before settling. With $h=20$ it alternates between $90^\circ$ and $-50^\circ$ for ever. With $h=25$ the values run $90,\thinspace-85,\thinspace177.5,\thinspace-216.25,\thinspace374.375$ and keep growing (note the different vertical scale).

The reason is the factor in the panel titles. For the test equation

$$
u'=\lambda u
$$

an Euler step is $u_{n+1}=(1+h\lambda)u_n$. When $\lambda<0$ the true solution decays, and the computed one decays only if

$$
|1+h\lambda|<1\quad\Longleftrightarrow\quad 0<h<\frac{2}{|\lambda|}.
$$

For the coffee $\lambda=-0.1$, which puts the limit at $h=20$ minutes. The method is *stable* below it and unstable above it. Avoiding the unphysical overshoot is stricter: it needs $1+h\lambda\ge0$, or $h\le1/|\lambda|=10$ minutes.

Nobody would track a cup of coffee with 25-minute steps, so the limit seems harmless. It bites when a system mixes fast and slow behaviour. If one component decays with $\lambda=-1000$, then $h$ must stay below $0.002$ for the entire simulation, even long after that component has vanished and only slow changes remain. Such problems are called **stiff**, and they are the reason implicit methods exist.

## An oscillation it cannot hold

For some problems no step size is stable. A frictionless unit mass on a unit spring obeys $x'=v$, $v'=-x$, and its energy $\frac12(x^2+v^2)$ is constant. Take one Euler step of the pair,

$$
x_{n+1}=x_n+hv_n,\qquad v_{n+1}=v_n-hx_n,
$$

square and add. The cross terms cancel:

$$
x_{n+1}^2+v_{n+1}^2=(1+h^2)(x_n^2+v_n^2).
$$

The energy grows by the factor $1+h^2$ at every step, whatever $h$ is.

![Euler's method on a harmonic oscillator: the circular orbit spirals outward and the energy grows](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/7_ordinary_differential_equations/resources/plots/euler_oscillator_energy.svg)

After only three periods with $h=0.1$ the energy is $6.5$ times its true value. This follows from the geometry on the left: the velocity is tangent to the circle, and a step along a tangent always ends outside. With $h=0.01$ the energy still rises by about 21% over the same three periods. Euler does converge as $h\to0$ on a fixed interval, but it is a poor choice for anything that should keep oscillating.

## In code

The heart of `euler_method` is one line:

```python
for i in range(len(t) - 1):
    y.append(y[i] + (t[i + 1] - t[i]) * slope(t[i], y[i]))
```

Here `slope` calls your $f$ and turns the result into an array, so $f$ may return a plain list.

The function takes a final time `t_end` and a nominal step `h`. If the interval is not a whole number of steps, only the last step is shortened, so the grid always ends exactly at `t_end`.

The state can be a vector, which is how the spring was computed. Every component of $f$ is evaluated from the same old state before anything is updated. (Using the new $x$ inside the update for $v$ would be a different method, symplectic Euler.) The result has shape `(n + 1,)` for a single equation and `(n + 1, d)` for a system of $d$ equations.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/7_ordinary_differential_equations/euler/implementation/euler.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/7_ordinary_differential_equations/euler/examples/example.ipynb)

## When to use it

Euler's method is a good first draft. It is easy to get right, costs one evaluation of $f$ per step, and quickly shows whether a model behaves sensibly. It is also reasonable when the model or its data are so uncertain that a few percent of numerical error is irrelevant.

If you want accuracy, spend the same number of evaluations on [Heun's method](https://github.com/djeada/Numerical-Methods/blob/master/notes/7_ordinary_differential_equations/heuns_method.md) or [RK4](https://github.com/djeada/Numerical-Methods/blob/master/notes/7_ordinary_differential_equations/runge_kutta.md) instead. For stiff problems use an implicit method. Whatever you use, repeat the run with half the step. If the answer moves by more than you can tolerate, the first step was too long.
