# Heun's Method

Euler's method decides the whole step from the slope at its start. If the solution bends, that slope is out of date by the time the step ends. Heun's method corrects this with one extra look: take a trial Euler step, read the slope at the place it lands, go back, and take the real step with the average of the two slopes.

The cost doubles, from one evaluation of $f$ per step to two. The error falls from proportional to $h$ to proportional to $h^2$. That is almost always a good bargain, and this note shows where it comes from.

## The two moves

We want to follow the solution of

$$
u'(t)=f(t,u),\qquad u(t_0)=u_0,
$$

from the current value $u_n$ at time $t_n$ to a time $h$ later. First **predict** with Euler:

$$
k_1=f(t_n,u_n),\qquad \tilde u_{n+1}=u_n+hk_1.
$$

Then evaluate the slope at the predicted end and **correct**:

$$
k_2=f(t_n+h,\tilde u_{n+1}),\qquad u_{n+1}=u_n+\frac h2(k_1+k_2).
$$

The predicted value $\tilde u_{n+1}$ is used only to find $k_2$ and is then thrown away.

![One Heun step on the logistic equation: the Euler prediction, the slope at its end and the corrected step, beside the trapezoid under the slope curve](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/7_ordinary_differential_equations/resources/plots/heun_one_step.svg)

The left panel shows one step of length $1$ on a growing population. The dashed Euler prediction lands too low because growth speeds up along the way. The violet segment shows the steeper slope found there. The orange step starts again from the beginning with the average slope and ends much closer to the blue curve.

The right panel shows why averaging is the natural thing to do. Integrating the differential equation over the step gives

```math
u(t_n+h)-u(t_n)=\int_{t_n}^{t_n+h}f(t,u(t))\,dt,
```

so the change in $u$ is the *area under the slope curve*. Euler approximates it by a rectangle of height $k_1$. The trapezoidal rule uses both ends:

$$
u(t_n+h)\approx u(t_n)+\frac h2\bigl[f(t_n,u(t_n))+f(t_n+h,u(t_n+h))\bigr].
$$

There is one catch. The unknown $u(t_n+h)$ sits on both sides. Heun replaces it on the right by the Euler prediction, which turns an equation to be solved into a formula to be evaluated. This is why the method is also called the *explicit trapezoidal method*. The name *improved Euler* is common too, but it is sometimes used for other formulas, so check the stages.

## Worked example

Let a population, measured as a fraction of what its habitat can carry, follow the logistic equation

$$
u'=u(1-u),\qquad u(0)=0.1,\qquad\text{with exact solution } u(t)=\frac{1}{1+9e^{-t}}.
$$

Take one step with $h=1$.

**Predict.** The initial slope is $k_1=0.1(0.9)=0.09$, so $\tilde u_1=0.1+0.09=0.19$.

**Look.** At the predicted end the slope is $k_2=0.19(0.81)=0.1539$.

**Correct.**

$$
u_1=0.1+\frac12(0.09+0.1539)=0.22195.
$$

The exact value is $u(1)=0.23197$. Euler, which would have stopped at $0.19$, misses by $0.0420$; Heun misses by $0.0100$. A second step goes the same way:

| $n$ | $u_n$ | $k_1$ | prediction | $k_2$ | $u_{n+1}$ | exact $u(t_{n+1})$ |
| --: | --: | --: | --: | --: | --: | --: |
| $0$ | $0.10000$ | $0.09000$ | $0.19000$ | $0.15390$ | $0.22195$ | $0.23197$ |
| $1$ | $0.22195$ | $0.17269$ | $0.39464$ | $0.23890$ | $0.42774$ | $0.45085$ |

Now shrink the step and compare both methods at $t=2$:

| $h$ | Euler error | ratio | Heun error | ratio |
| --: | --: | --: | --: | --: |
| $1$ | $-0.10695$ | | $-0.023110$ | |
| $0.5$ | $-0.05904$ | $1.8$ | $-0.007474$ | $3.1$ |
| $0.25$ | $-0.03062$ | $1.9$ | $-0.002133$ | $3.5$ |
| $0.125$ | $-0.01551$ | $2.0$ | $-0.000571$ | $3.7$ |
| $0.0625$ | $-0.00780$ | $2.0$ | $-0.000148$ | $3.9$ |

Each ratio compares an error with the one above it. Euler's settle at $2$ and Heun's approach $4$, which is what errors proportional to $h$ and $h^2$ do when $h$ is halved. The first few ratios fall short because the higher powers of $h$ still matter when the step is long.

## Why the error is second order

The pictures suggest that averaging helps. To see exactly how much, compare the Taylor series of the true solution with that of the computed step and check how far they agree. Start both from the same value $u$ at time $t$, and write $f$, $f_t$ and $f_u$ for the function and its partial derivatives at that point.

**The true solution.** We know $u'=f$. Differentiating $f(t,u(t))$ by the chain rule gives $u''=f_t+f_u\thinspace u'=f_t+f_uf$. Hence

$$
u(t+h)=u+hf+\frac{h^2}{2}(f_t+f_uf)+O(h^3).
$$

**The computed step.** To see what freedom there is, allow a general second stage: take a trial step a fraction $c$ of the way and use weights $b_1,b_2$,

```math
k_1=f,\qquad k_2=f(t+ch,\;u+chf),\qquad u_{\text{new}}=u+h(b_1k_1+b_2k_2).
```

Expanding $k_2$ in both arguments,

```math
k_2=f+ch\,(f_t+f_uf)+O(h^2),
```

and inserting it,

```math
u_{\text{new}}=u+h(b_1+b_2)f+h^2\,b_2c\,(f_t+f_uf)+O(h^3).
```

**Matching.** The two series agree through $h^2$ for every smooth $f$ exactly when

$$
b_1+b_2=1,\qquad b_2c=\tfrac12.
$$

Heun's choice is $c=1$ and $b_1=b_2=\frac12$, which satisfies both. The first discrepancy is at $h^3$, so the local error is $O(h^3)$. Errors accumulate over about $1/h$ steps per unit time, as shown in the [Euler note](https://github.com/djeada/Numerical-Methods/blob/master/notes/7_ordinary_differential_equations/eulers_method.md), and the **global error is $O(h^2)$**.

In the example, a single step from the exact starting value has error $-0.01002$ for $h=1$, $-0.00133$ for $h=0.5$ and $-0.00017$ for $h=0.25$. Each halving divides it by nearly $8$, as a local error of order three should.

It may seem suspicious that a crude Euler prediction is good enough inside a second-order method. The prediction is wrong by $O(h^2)$, so the slope $k_2$ is wrong by $O(h^2)$ too. But $k_2$ is multiplied by $h$ before it touches the answer, and an $O(h^3)$ disturbance is the size of the local error we already have.

### Other solutions of the same equations

Two conditions with three unknowns leave a whole family of second-order methods. Choosing $c=\frac12$ forces $b_2=1$ and $b_1=0$, the **explicit midpoint method**: go half a step, read the slope there, and use only that slope. On our example it gives $u_1=0.22398$ instead of $0.22195$. The order is the same, but the methods are different.

No choice gives order three. For $u'=u$ the true solution over one step is multiplied by $e^h=1+h+\frac{h^2}{2}+\frac{h^3}{6}+\cdots$, whereas two stages can produce only $1+h+\frac{h^2}2$. More accuracy needs more stages, which is the subject of the [Runge–Kutta note](https://github.com/djeada/Numerical-Methods/blob/master/notes/7_ordinary_differential_equations/runge_kutta.md).

## Is it worth two evaluations?

A fair comparison counts evaluations of $f$, not steps.

![Error at t = 2 against the number of evaluations of f for Euler and Heun, with slopes -1 and -2](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/7_ordinary_differential_equations/resources/plots/heun_error_vs_cost.svg)

Compare the two curves vertically: at equal cost Heun is more accurate, and the gap widens to the right because its line is steeper. With 64 evaluations Heun takes half as many steps as Euler, yet its error is 26 times smaller. Now compare them horizontally. To get within $10^{-4}$, Euler needs about 2500 evaluations and Heun needs 78.

## Where it breaks

Heun is still an explicit method, so its step is limited by stability as well as accuracy. On the test equation $u'=\lambda u$, with $z=h\lambda$, the stages are $k_1=\lambda u_n$ and $k_2=\lambda(1+z)u_n$, so

```math
u_{n+1}=R(z)\,u_n,\qquad R(z)=1+z+\frac{z^2}{2}.
```

For real negative $z$ we need $|R(z)|\le1$. Since $R(z)-1=z\left(1+\frac z2\right)$, this holds exactly for $-2\le z\le0$. The limit $h\le 2/|\lambda|$ is no better than Euler's. The second evaluation buys accuracy, not longer stable steps.

Here is the limit in action on a stiff equation, whose solution jumps quickly from $0$ to the curve $\cos t$ and then follows it lazily:

```math
u'=-50\,(u-\cos t),\qquad u(0)=0.
```

![Heun on a stiff equation: with h = 0.036 it reaches the solution, with h = 0.042 it runs away](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/7_ordinary_differential_equations/resources/plots/heun_stiff.svg)

The limit is $h=2/50=0.04$. Just below it, at $h=0.036$, the numerical solution misses the initial rise but eventually joins the true one. Just above it, at $h=0.042$, every step multiplies the deviation by $R(-2.1)=1.105$. By $t\approx1.5$ the computed value is $-36.6$, while the true one is $0.079$.

Notice that the failure is a smooth runaway, not the wild zigzag that Euler produces. The reason is that $R(z)=\frac12\bigl[(1+z)^2+1\bigr]$ is never negative. A smooth curve is therefore no evidence that the result is right. Only repeating the run with a smaller step reveals the problem.

On an undamped oscillation, $z=iy$ is imaginary and $|R(iy)|^2=1+\frac{y^4}{4}$. This exceeds one, so energy still creeps up, but far more slowly than Euler's $1+y^2$. For $x''=-x$ with $h=0.1$, three periods raise the energy by 0.47%, where Euler multiplies it by $6.5$.

One tempting repair does not work. Applying the corrector again and again moves the result toward the solution of the *implicit* trapezoidal equation, which has much better stability, but the repetition itself converges only if $h$ is small compared with $1/|\lambda|$. For stiff problems that equation has to be solved by Newton's method instead.

## In code

The loop body of `heun_method` is the method, line by line:

```python
hi = t[i + 1] - ti
k1 = slope(ti, yi)
y_predict = yi + hi * k1
k2 = slope(ti + hi, y_predict)
y.append(yi + (hi / 2) * (k1 + k2))
```

Here `slope` is $f$ with its result turned into an array, so $f$ may return a plain list.

The interface matches the other solvers in this chapter. You pass a final time `t_end` and a nominal step `h`, and only the last step is shortened when needed so that the grid ends exactly at `t_end`. A single equation gives an array of shape `(n + 1,)` and a system of $d$ equations gives `(n + 1, d)`. For systems the derivation above still holds, with $f_u$ read as the Jacobian matrix and $f_uf$ as a matrix-vector product.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/7_ordinary_differential_equations/heun/implementation/heun.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/7_ordinary_differential_equations/heun/examples/example.ipynb)

## When to use it

Heun is a good choice when moderate accuracy is enough, say two to four digits, and when a simple method you can write from memory is an advantage. It also suits right-hand sides that are only mildly smooth, where the extra order of RK4 would be wasted. The difference between the prediction and the corrected value is a free estimate of the error of the *Euler* step, which gives the simplest adaptive scheme there is.

For smooth problems and more digits, RK4 needs less work. For stiff problems choose an implicit method. Euler remains preferable only when simplicity matters more than accuracy.
