# Ordinary Differential Equations

Many laws of nature do not say what a quantity *is*. They say how it *changes*: hot things cool in proportion to their excess temperature, populations grow in proportion to their size, forces change velocities. An **ordinary differential equation** (ODE) writes such a law down, and solving it means recovering the whole history from the rule for change.

For a few equations this can be done with a formula. For most it cannot, and we compute the history step by step. This note explains what the problem looks like, compares the methods of this chapter on one example, and helps you choose among them. The methods themselves are derived in their own notes.

## What an ODE asks

The standard form is the **initial value problem**

$$
u'(t)=f(t,u),\qquad u(t_0)=u_0.
$$

The function $f$ gives the slope of the solution at every point of the $(t,u)$ plane. The starting value then picks out one curve that follows those slopes.

Take a population that grows but has limited room, with $u$ the fraction of the capacity in use:

$$
u'=u(1-u).
$$

![Slope field of the logistic equation with four solutions converging to u = 1](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/7_ordinary_differential_equations/resources/plots/ode_slope_field.svg)

The gray strokes are the equation, and each blue curve is one solution. A good deal can be read off without solving anything. The slope is zero at $u=0$ and $u=1$, so these are **equilibria**. It is positive between them and negative above $1$, so every population that starts above zero ends at $u=1$. A quick sketch like this is also the best protection against believing a wrong computation later.

If conditions are given at two different places, such as the positions of both ends of a hanging cable, we have a **boundary value problem**. Marching from one end is then not enough, because some of the starting data are missing. Shooting methods and finite differences handle that case.

## Everything becomes a first-order system

Solvers expect the form $u'=f(t,u)$, but Newton's law involves a second derivative. The fix is to give the velocity its own name. For a damped spring,

```math
x''+0.2\,x'+x=0,\qquad x(0)=1,\quad x'(0)=0,
```

let $v=x'$. Then

```math
x'=v,\qquad v'=-x-0.2\,v,
```

which is $\mathbf u'=\mathbf f(t,\mathbf u)$ with $\mathbf u=(x,v)$. An equation of order $n$ becomes $n$ first-order equations in the same way, with $n$ starting values. This works whenever the highest derivative can be isolated.

## One problem, three methods

The damped spring is a fair test, since its exact solution is known:

$$
x(t)=e^{-0.1t}\Bigl(\cos\omega t+\frac{0.1}\omega\sin\omega t\Bigr),\qquad \omega=\sqrt{0.99}.
$$

First, one step of $h=0.5$ from $(x,v)=(1,0)$. The exact position is $x(0.5)=0.88155$.

- [Euler's method](https://github.com/djeada/Numerical-Methods/blob/master/notes/7_ordinary_differential_equations/eulers_method.md) uses the slope at the start. The initial velocity is zero, so the position does not move: $x=1$.
- [Heun's method](https://github.com/djeada/Numerical-Methods/blob/master/notes/7_ordinary_differential_equations/heuns_method.md) averages the slopes at the start and at the predicted end, where $v=-0.5$. That gives $x=1+\frac{0.5}2(0-0.5)=0.875$.
- [RK4](https://github.com/djeada/Numerical-Methods/blob/master/notes/7_ordinary_differential_equations/runge_kutta.md) samples four slopes and arrives at $x=0.88167$.

These need one, two and four evaluations of $f$. Since evaluating $f$ is usually the expensive part, let us give all three the *same budget* for the run from $t=0$ to $t=20$ and compare the largest error in $x$:

| evaluations of $f$ | Euler | Heun | RK4 |
| --: | --: | --: | --: |
| $100$ | $0.85$ | $0.099$ | $0.013$ |
| $200$ | $0.25$ | $0.025$ | $0.00080$ |
| $800$ | $0.049$ | $0.0015$ | $0.0000031$ |
| $3200$ | $0.012$ | $0.000096$ | $0.000000012$ |

![Damped spring computed by Euler, Heun and RK4 with 100 evaluations each, and their errors against cost](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/7_ordinary_differential_equations/resources/plots/ode_method_comparison.svg)

In the left panel RK4 has the fewest points and lies on the exact curve. Heun drifts slightly out of phase. Euler fails in kind, not just in degree: its oscillation does not die out at all. With $h=0.2$, the artificial energy it adds in every step happens to cancel the real damping exactly. A plausible-looking plot can thus describe the wrong physics.

The right panel shows that the ranking comes from slopes, not from a constant head start. Multiplying the work by four divides Euler's error by about $4$, Heun's by $16$ and RK4's by $256$.

## Two questions about every method

**How fast does the error shrink?** Each step makes a small *local* error, and these accumulate into the *global* error at the end. A method whose local error is proportional to $h^{p+1}$ needs about $1/h$ steps per unit of time, so its global error is proportional to $h^p$. We call $p$ the **order**: one for Euler, two for Heun, four for RK4. The Euler note carries out the argument in detail.

**When does it blow up?** On the test equation $u'=\lambda u$, each method multiplies the solution by a factor $R(h\lambda)$ per step. If the true solution decays but $|R(h\lambda)|>1$, the computed one grows without limit. For real negative $\lambda$, Euler and Heun need $h\le2/|\lambda|$ and RK4 needs $h\le2.785/|\lambda|$. The method can be of high order and still explode.

The second question leads to **stiffness**. In

```math
u'=-1000\,(u-\cos t),\qquad u(0)=0,
```

the solution reaches $\cos t$ within a few thousandths of a time unit and then varies slowly. An explicit method must keep $h$ near $0.003$ all the way, just to stay stable. *Implicit* methods put the unknown new value inside $f$ and solve an equation in each step. Backward Euler, for example, has $R(z)=1/(1-z)$, which is less than one in size for every decaying mode. SciPy makes the difference easy to see. For $0\le t\le10$ with a relative tolerance of $10^{-4}$, the explicit `RK45` takes about 3000 steps and 21,000 evaluations. The implicit `Radau` needs only a few dozen steps and one or two hundred evaluations; the exact counts depend on the SciPy version.

If a solver needs tiny steps although the solution looks smooth, suspect stiffness.

## Letting the solver choose the step

Solutions often have quiet and busy stretches, and one step size cannot suit both. **Adaptive** solvers compute each step in two ways, treat the difference as an estimate of the local error, and adjust $h$.

The rule follows from the order. If the estimate behaves like $E\approx Ch^q$ and has been scaled so that $E=1$ is just acceptable, then the best new step satisfies $1=E\thinspace(h_{\text{new}}/h)^q$, so

```math
h_{\text{new}}=0.9\,h\,E^{-1/q},
```

with $0.9$ as a safety margin. For a pair of orders four and five, $q=5$. Suppose a trial step has $E=32$. It is rejected and repeated with $h_{\text{new}}=0.9\cdot32^{-1/5}h=0.45h$. A step with $E<1$ is accepted, and the next one may be longer.

![Van der Pol oscillator solved by an adaptive method: small steps at the sudden jumps, long ones between them](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/7_ordinary_differential_equations/resources/plots/ode_adaptive_steps.svg)

This is the Van der Pol oscillator $x''=5(1-x^2)x'-x$, solved by SciPy's `RK45`. The lower panel is the interesting one: the step falls by a factor of about ten at each jump and recovers afterwards. The very small steps at the left edge are the solver feeling its way at the start.

The tolerance you set controls the error *per step*, not the error at the end. Repeat an important run with a tighter tolerance and compare.

## Does a solution exist?

A solver will return numbers whether or not there is anything to compute, so it helps to know the theory. If $f$ is continuous and reacts to $u$ at a limited rate,

```math
|f(t,u)-f(t,w)|\le L\,|u-w|,
```

then exactly one solution exists *near* the starting point. This is the Picard–Lindelöf theorem, proved in the [note on Picard's method](https://github.com/djeada/Numerical-Methods/blob/master/notes/7_ordinary_differential_equations/picards_method.md) by an iteration that improves a whole curve at a time. Two examples show what the conditions are for.

- **The solution can end.** The problem $u'=u^2$, $u(0)=1$ has the solution $1/(1-t)$, which becomes infinite at $t=1$. Euler with $h=0.1$ knows nothing of this: it reports $6.13$ at $t=1$ and $19.7$ at $t=1.2$, where no solution exists.
- **The solution can be ambiguous.** The problem $u'=2\sqrt{|u|}$, $u(0)=0$ is solved by $u=0$ and also by $u=t^2$ for $t\ge0$. Every explicit method in this chapter returns the first and never mentions the second.

A cheap test catches the first problem. Halve the step: at $t=1.2$ Euler's value jumps from $19.7$ to $194$. Answers that do not settle under refinement should not be trusted.

## Which method should I use?

| situation | choice |
| --- | --- |
| learning, first draft, very rough data | [Euler](https://github.com/djeada/Numerical-Methods/blob/master/notes/7_ordinary_differential_equations/eulers_method.md) |
| moderate accuracy with a very simple code | [Heun](https://github.com/djeada/Numerical-Methods/blob/master/notes/7_ordinary_differential_equations/heuns_method.md) |
| smooth, non-stiff problem on a fixed time grid | [RK4](https://github.com/djeada/Numerical-Methods/blob/master/notes/7_ordinary_differential_equations/runge_kutta.md) |
| smooth, non-stiff problem in general | an adaptive pair, such as SciPy's `RK45` or `DOP853` |
| stiff problem | an implicit solver, such as `Radau` or `BDF` |
| long simulation where energy must be kept | a symplectic method, or the implicit midpoint rule behind this chapter's [`picard_method`](https://github.com/djeada/Numerical-Methods/blob/master/notes/7_ordinary_differential_equations/picards_method.md) |
| unknown depending on space as well as time | [partial differential equations](https://github.com/djeada/Numerical-Methods/blob/master/notes/7_ordinary_differential_equations/partial_differential_equations.md) |

The four step-by-step solvers in this repository share one interface, `method(f, t0, y0, t_end, h)`, so replacing one by another is a one-word change. They all use a fixed step, shorten only the last one to land on `t_end`, and give no error estimate. The [chapter's source folder](https://github.com/djeada/Numerical-Methods/tree/master/src/7_ordinary_differential_equations) has a notebook for each.

In practice, a sound routine is short. Sketch what the solution should do, write the problem as a first-order system, and run a method suited to its smoothness and stiffness. Then halve the step or tighten the tolerance, and check anything you know independently, such as a conserved energy, a known limit or an equilibrium.
