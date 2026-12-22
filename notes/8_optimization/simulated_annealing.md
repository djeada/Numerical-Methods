# Simulated Annealing

A method that only ever moves downhill is trapped by the first valley it enters. Simulated annealing escapes by sometimes going uphill on purpose. Early in the run it accepts bad moves freely and wanders over the whole landscape. As time passes it becomes pickier, until at the end it accepts only improvements. The name comes from metallurgy, where a metal is heated and then cooled slowly so that its atoms can leave poor arrangements before they freeze.

It needs nothing but function values, so it works where there are no derivatives and even where $x$ is not a number but a route or a timetable.

## The rule

From the current point $x$, propose a random nearby point $y$ and compute the change $\Delta f=f(y)-f(x)$. With $T>0$ the current *temperature*,

```math
P(\text{accept }y)=\begin{cases}1&\text{if }\Delta f\le0,\\e^{-\Delta f/T}&\text{if }\Delta f>0.\end{cases}
```

What counts is the size of the climb relative to the temperature. A climb of $\Delta f=1$ is accepted with probability $0.905$ at $T=10$, $0.368$ at $T=1$ and $0.000045$ at $T=0.1$. So $T$ is measured in the units of $f$: if you multiply $f$ by $100$, multiply the temperatures by $100$ too.

## A few steps by hand

Consider a bowl with ripples,

$$
f(x)=\tfrac14(x-1.7)^2+\tfrac32\big[1-\cos\big(2\pi(x-1.7)\big)\big].
$$

Its minimum is $f(1.7)=0$, and it has a valley near every integer distance from there. We start in the valley at $x=-1.3$, three valleys away, with $T=2$ and cooling by the factor $0.7$ after every proposal. This is an actual run; $U$ is the uniform random number that decides an uphill move.

| $T$ | $x$ | $f(x)$ | proposal $y$ | $\Delta f$ | $e^{-\Delta f/T}$ | $U$ | decision |
| --: | --: | --: | --: | --: | --: | --: | --- |
| $2.000$ | $-1.300$ | $2.250$ | $-1.303$ | $0.005$ | $0.997$ | $0.947$ | climb |
| $1.400$ | $-1.303$ | $2.255$ | $-0.933$ | $1.986$ | $0.242$ | $0.179$ | climb |
| $0.980$ | $-0.933$ | $4.241$ | $-0.123$ | $-2.576$ | | | descend |
| $0.686$ | $-0.123$ | $1.665$ | $-0.726$ | $2.647$ | $0.021$ | $0.670$ | refuse |
| $0.480$ | $-0.123$ | $1.665$ | $-0.784$ | $2.869$ | $0.003$ | $0.896$ | refuse |
| $0.336$ | $-0.123$ | $1.665$ | $0.376$ | $0.944$ | $0.060$ | $0.003$ | climb |
| $0.235$ | $0.376$ | $2.609$ | $0.624$ | $-2.153$ | | | descend |

In the second row a climb of nearly $2$ is accepted with a chance of about one in four, which carries the walk almost to the top of the ridge. The next proposal falls into a better valley. Once it is colder, attempts to go back over the ridge fail. The sixth row is a stroke of luck, a six-percent event. After seven proposals $f$ has dropped from $2.25$ to $0.457$, and no purely downhill method with small steps would have left the first valley.

## Why this exponential?

Many rules would accept some bad moves. This one has a special property: at a fixed temperature we know exactly where the walk spends its time.

Suppose we want the long-run density of visits to be proportional to

$$
\pi_T(x)=e^{-f(x)/T},
$$

which gives low points more weight. A sufficient condition is **detailed balance**: for every pair of points, traffic from $x$ to $y$ equals traffic from $y$ to $x$. If proposals are symmetric, so that $y$ is proposed from $x$ as often as $x$ from $y$, this requires

```math
\pi_T(x)\,P(x\to y)=\pi_T(y)\,P(y\to x).
```

Let $y$ be the higher point. The way down is always accepted, $P(y\to x)=1$. Then the way up must have

$$
P(x\to y)=\frac{\pi_T(y)}{\pi_T(x)}=\frac{e^{-f(y)/T}}{e^{-f(x)/T}}=e^{-\Delta f/T},
$$

which is the rule. It is called the Metropolis rule, and it needs only a ratio, so the normalizing constant of $\pi_T$, which would be hard to compute, never appears.

![Histogram of visited points at three temperatures matches the Boltzmann density](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/annealing_boltzmann.svg)

The histograms show where walks at three fixed temperatures actually went, on the rippled bowl. At $T=10$ the ripples hardly matter. At $T=2$ the walk prefers the valleys but still visits most of them. At $T=0.4$ nearly all the time is spent in the best three. As $T\to0$ the density concentrates on the global minimum.

That suggests simply using a tiny $T$ from the start. The catch is time. At low temperature the walk needs forever to cross a ridge, so it does not reach the distribution it is entitled to. Cooling gradually lets the walk move between valleys while it still can.

## Cooling

The repository uses geometric cooling, $T_{k+1}=\alpha T_k$, applied after every proposal, so $T_k=\alpha^kT_0$. Choose $\alpha$ from the budget. To go from $T_0$ to $T_{\text{end}}$ in $N$ proposals,

$$
\alpha=\left(\frac{T_{\text{end}}}{T_0}\right)^{1/N}.
$$

For $10\to0.01$ in $2000$ proposals this gives $\alpha=0.99655$. A factor chosen without looking at the budget can waste most of it. With $T_0=10$ and $\alpha=0.95$, a value that looks harmless, the temperature is below $0.01$ after only $135$ proposals. In a run of $10{,}000$, the remaining $9{,}865$ are a random search that accepts almost no climbs.

The defaults of `simulated_annealing` therefore follow the problem. If you give no $T_0$, it tries 20 random proposals across the box and takes the average size of $\Delta f$, so that a typical climb starts with a fair chance. On the two-variable Rastrigin function of the [comparison note](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/global_optimization.md), this gives between $8$ and $17$, depending on the seed. If you give no cooling rate, $\alpha=0.001^{1/N}$ takes the temperature down by a factor of $1000$ over the $N$ proposals you allow. Multiply $f$ by $1000$ and a run with the same seed visits exactly the same points.

![An annealed run crosses many valleys while a cold run stays near its start](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/annealing_run.svg)

The left panel is the landscape turned on its side, so that heights match the right panel. Both runs start at $-4$ with proposal size $\sigma=0.2$. The cold one gets across a single ridge in 2,000 proposals. The annealed one roams for about 600 proposals and then freezes.

Look where it freezes, though: at $x=2.70$, the valley *next to* the best one, with $f=0.252$. It had been within $0.005$ of the true minimum at proposal 508, with $f=0.0006$, and then walked away. That is why every implementation keeps a separate record of the best point seen. The final state is not the answer; the best state is.

There is a theorem that promises convergence to the global minimum with probability one, but it requires much slower, logarithmic cooling, $T_k=c/\ln(k+2)$ with $c$ at least as large as the deepest barrier (Hajek, [Cooling Schedules for Optimal Annealing](https://experts.illinois.edu/en/publications/cooling-schedules-for-optimal-annealing/), 1988, for finite state spaces). With $c=3$, reaching $T=0.1$ would take about $e^{30}\approx10^{13}$ steps. Practical schedules give up the guarantee.

## The step size matters as much as the temperature

Proposals here are Gaussian, $y=x+\sigma z$ with $z\sim\mathcal N(0,I)$. How does $\sigma$ interact with the temperature? One run proves nothing with a random method, so the next figure uses 200 runs for every point. All start at $-4$, make 2,000 proposals and cool to $0.01$. A run succeeds if it finds a value below $0.1$.

![Success rate against starting temperature for three proposal sizes](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/annealing_success.svg)

With $\sigma=0.2$ the walk has to climb over the ridges, and heat decides everything: no run succeeds for $T_0\le0.3$, and about 70% succeed from $T_0=10$ on. With $\sigma=0.5$ a proposal can jump from one valley straight into the next, and every run succeeds, *whatever the temperature*. In that case a greedy random search would have done as well. Before crediting annealing with a success, compare it with the same code at a tiny $T_0$.

Steps can also be too long, because at the end most proposals from a good point land somewhere worse. As a starting point, choose $\sigma$ near the distance between valleys if you can guess it, and $T_0$ of the order of the ridge heights, so that a typical climb is accepted fairly often at first.

## In code

```python
candidate = x + sigma * rng.standard_normal(n)
candidate = np.clip(candidate, lowers, uppers)
fc = _value(f, candidate)
if fc <= fx or rng.random() < np.exp(-(fc - fx) / max(T, 1e-300)):
    x = candidate
    fx = fc
if fx < best_f:
    best_f = fx
    best_x = x.copy()
T *= cooling_rate
```

The helper `_value` returns $f$, with NaN replaced by infinity. Three more details are worth knowing. Proposals outside the box are clipped to its edge, which makes proposals near the edge slightly asymmetric, so the visiting density above is only approximate there. By default $\sigma$ is 5% of the width of the box in each coordinate; if you pass a single number it is used for all of them, so scale the variables to similar ranges or pass one value per coordinate. And if you give no `x0`, the search starts at a *random point* of the box, which depends on the seed. The centre would be a tempting choice, but many textbook test functions have their minimum exactly there, and the method would "find" it before making a single move.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/8_optimization/global_optimization/implementation/global_optimization.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/8_optimization/global_optimization/examples/example.ipynb)

## When to use it

Simulated annealing is attractive when derivatives are missing, the landscape is rough, evaluations are cheap, and a good answer is enough. It is at its best on discrete problems such as routing or scheduling, where "swap two cities" is a natural proposal and gradients make no sense. Each run is sequential, but independent runs with different seeds use parallel hardware well, and the spread of their results tells you how far to trust the best one.

It is slow at the end, because random steps are a poor way to polish a solution. For a smooth $f$, pass the best point to [BFGS](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/newton_and_quasi_newton.md). For a comparison with its rivals under equal budgets, see [global optimization](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/global_optimization.md).
