# Global Optimization

A local method stops at the bottom of the valley it starts in. If the landscape has many valleys, the bottom of the first is probably not the lowest point, and the method cannot know. Global optimization is the search for the best valley.

It is a fundamentally harder task. A local minimum can be recognized on the spot, from the gradient and the curvature. A global minimum cannot: whatever you know about the points you have visited, a deeper hole may lie between them. So global methods work with sampling, patience and luck, and an honest one reports "the best I found". This note compares the main strategies on one problem and explains when a guarantee is possible after all.

## The test problem

The Rastrigin function is a bowl with ripples in every coordinate:

$$
f(x)=\sum_{i=1}^n\Big[(x_i-c_i)^2+10-10\cos\big(2\pi(x_i-c_i)\big)\Big].
$$

Every term is at least zero, and the sum is zero only at $x=c$. So here, unusually, we know the global minimum.

![The Rastrigin function in one and two variables with many regular valleys](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/global_landscape.png)

We search the box $[-5.12,5.12]^n$. The shift $c$ deserves attention. The textbook version has $c=0$, the centre of the box, and that gives several methods an unfair advantage. An annealing run that starts at the centre is finished before its first move. A grid with an odd number of points per axis contains the centre exactly. We use $c=(1.7,-2.3)$ instead. The best valley has values from $0$ up, and the bottoms of its neighbours are at $0.995$, so a result below $0.5$ means that the right valley was found.

## Strategies

**Grid search** evaluates $f$ on a regular grid. It is systematic, simple and hopeless beyond a few variables: $N$ points per axis make $N^n$ in total.

**Random search** draws points uniformly. It is the baseline every cleverer method should beat.

**Multi-start** runs a local method from many random starting points and keeps the best result. If a random start leads to the right valley with probability $q$, then $m$ independent starts all miss it with probability $(1-q)^m$. For $q=0.05$, forty starts fail with probability $0.129$. The trouble is that $q$ is unknown.

**[Simulated annealing](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/simulated_annealing.md)** follows a single random walk that accepts uphill moves often at first and rarely later.

**[Genetic algorithms](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/genetic_algorithms.md)** evolve a population by selection, blending and mutation.

Behind all of them is the same tension. *Exploration* spends evaluations where little is known, and *exploitation* spends them near the best points so far. Random search only explores and a local method only exploits. The others are ways of moving from one to the other.

## A fair comparison

Each method gets 2,000 evaluations per run, counting gradients as evaluations. Random methods are run 200 times with different seeds, because a single run says little.

![Results of 200 runs for six strategies on the two-variable problem](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/global_comparison.svg)

Each dot is the outcome of one run, and lower is better. The rows of dots at $1$ are runs that ended in a neighbouring valley.

| method | right valley found | median best value |
| --- | --: | --: |
| grid, $44\times44$ | no | $1.65$ |
| random search | 11.5% | $1.28$ |
| multi-start BFGS, about 40 starts | 47% | $0.995$ |
| simulated annealing | 90% | $0.074$ |
| genetic algorithm | 86% | $0.014$ |
| annealing, then BFGS | 95.5% | below $10^{-14}$ |

Several lessons are visible. The grid happens to straddle the narrow valley and misses it, and no repetition will change that. Multi-start is all or nothing: a run in the right valley gives full precision, but more than half never get there, because a hundred valleys compete. Annealing and the genetic algorithm use the large-scale bowl shape to find the right region most of the time, but polish poorly.

The last column shows the remedy. Stop annealing 100 evaluations early and hand its best point to BFGS. The random method finds the valley, and the local method finds its bottom. This division of labour is the most useful recipe in the subject.

The ranking belongs to this problem and these settings. Annealing here started at $T_0=10$, cooled to $0.01$ and used $\sigma=0.5$; other choices would move it up or down.

## The curse of dimensionality

Give every method 5,000 evaluations and add variables one at a time:

![Median best value grows with the number of variables for all methods](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/global_dimension.svg)

With one or two variables everything works. With six, the grid can afford only $4$ points per axis, since $4^6=4096$, and its best value is $42$. The adaptive methods degrade more slowly, but they degrade too: the median of the genetic algorithm at $n=6$ is $4.5$, several valleys away from the optimum. The number of valleys grows like $10^n$, and a fixed budget covers a vanishing share of them.

No method escapes this in general. In high dimensions, success comes from structure: from variables that hardly interact, from a good starting guess, or from the overall trend of the function pointing the right way, as it does here.

## When a guarantee is possible

Sampling can certify a result if we know how fast $f$ can change. Suppose $\lvert f(x)-f(y)\rvert\le L\Vert x-y\Vert$ for all points of the box, and a grid with spacing $h$ includes the endpoints. Then every point is within $\delta=\tfrac12h\sqrt n$ of a grid point, so $f$ cannot dip more than $L\delta$ below the best grid value:

```math
f_{\text{grid}}-L\delta\;\le\;f^*\;\le\;f_{\text{grid}} .
```

Try it on the one-variable function $f(x)=\tfrac14(x-1.7)^2+\tfrac32[1-\cos(2\pi(x-1.7))]$ on $[-5,5]$. Its derivative is at most $L=\tfrac12\cdot6.7+3\pi=12.8$ in size. A grid of 41 points has $h=0.25$, and its best value is $0.074$, at $x=1.75$. The bound says $f^\ast\ge0.074-12.8\cdot0.125=-1.52$. The answer is nearly right, but the proof is weak. To certify it to within $0.01$, about 6,400 points are needed. For the sum of two such functions on a square it would take about 160 million, because the slopes add up and the grid cells have longer diagonals.

Branch-and-bound methods improve on this by computing bounds region by region and discarding regions that cannot contain the minimum. The strongest guarantee of all comes from [convexity](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/convex_optimization.md), where any local minimum is global. If you can reformulate the problem to be convex, you do not need this note.

## In code

All three routines take the objective and a list of bounds, and return the best point and its value:

```python
bounds = [(-5.12, 5.12), (-5.12, 5.12)]
x, fx = grid_search(f, bounds, n_points=44)
x, fx = simulated_annealing(f, bounds, max_iterations=2000, seed=0)
x, fx = genetic_algorithm(f, bounds, pop_size=50, n_generations=39, seed=0)
```

Pass a `seed` to make a run reproducible; without one, every call gives a different answer. Annealing starts at a random point and chooses its temperatures and step from the problem unless you set them, as the comparison above did. The grid search visits its points one at a time, so it needs no memory, but `n_points=100` in five dimensions means $10^{10}$ evaluations. At five microseconds each, that is 14 hours.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/8_optimization/global_optimization/implementation/global_optimization.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/8_optimization/global_optimization/examples/example.ipynb)

## Practical advice

For one or two variables, use a grid and then polish: it is reproducible, and the plot of the values teaches you more than any optimizer. If $f$ is smooth and you expect only a handful of minima, multi-start with BFGS is hard to beat. For a rough landscape or no gradient, use annealing or a genetic algorithm, followed by a local method if possible.

Report the budget in function evaluations, the number of runs and the spread of the results, not only the best one. If most runs agree, that is encouraging. If every run ends somewhere else, the best of them is probably not the global minimum either.
