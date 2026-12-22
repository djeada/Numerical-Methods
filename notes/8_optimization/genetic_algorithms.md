# Genetic Algorithms

A genetic algorithm searches with a whole population of candidate solutions at once. In every generation the better candidates are more likely to become parents, parents are blended into children, and a few children are altered at random. The population drifts toward good regions, a bit like breeding for a trait. No derivatives are needed, and the many evaluations in a generation can run in parallel.

The biological language is only a metaphor. What matters are three simple operations and the balance between them: selection narrows the search, blending explores between good points, and mutation keeps the search from closing down.

## The three operations

**Selection.** The repository uses *tournaments*: draw two different individuals at random, and the one with the lower $f$ enters the mating pool. Repeat until the pool is full. Only comparisons matter, so it makes no difference whether $f$ is measured in cents or in millions.

It is easy to say how strong this pressure is. In a population of $P$ distinct values the best individual wins every tournament it enters. It is in a given tournament with probability $2/P$, and there are $P$ tournaments, so on average it gets $2$ copies in the pool. The median individual gets about $1$, and the worst gets none.

**Crossover.** With probability $p_c$, two parents $a,b$ are replaced by two blends,

$$
\alpha a+(1-\alpha)b\quad\text{and}\quad(1-\alpha)a+\alpha b,
$$

where $\alpha$ is drawn uniformly from $[0,1]$, separately for each coordinate. Each child coordinate lies between those of its parents.

**Mutation.** With probability $p_m$, a coordinate receives a Gaussian push with standard deviation equal to one tenth of its allowed range. Results outside the box are clipped to the edge.

## One generation by hand

Minimize $f(x)=(x-3)^2$ on $[-10,10]$ with six individuals. The mutation size is $0.1\cdot20=2$. The random choices below are picked for easy arithmetic.

| step | values | $f$ | mean $f$ |
| --- | --- | --- | --: |
| population | $-4,\;-1,\;1,\;5,\;7,\;9$ | $49,\;16,\;4,\;4,\;16,\;36$ | $20.83$ |
| after selection | $1,\;5,\;-1,\;7,\;1,\;5$ | $4,\;4,\;16,\;16,\;4,\;4$ | $8.00$ |
| after crossover | $3.8,\;2.2,\;-0.2,\;6.2,\;1,\;5$ | $0.64,\;0.64,\;10.24,\;10.24,\;4,\;4$ | $4.96$ |
| after mutation | $3.8,\;2.2,\;-0.2,\;6.2,\;1,\;3.2$ | $0.64,\;0.64,\;10.24,\;10.24,\;4,\;0.04$ | $4.30$ |

*Selection.* The tournaments were $(-4,1)$, $(5,9)$, $(-1,-4)$, $(7,9)$, $(1,7)$ and $(5,-1)$. The extremes $-4$ and $9$ lost every time and are gone. Nothing new has appeared.

*Crossover.* The pool is paired in order. For $(1,5)$ with $\alpha=0.3$ the children are $0.3\cdot1+0.7\cdot5=3.8$ and $0.7\cdot1+0.3\cdot5=2.2$. They sit on either side of the optimum, closer than any parent. For $(-1,7)$ with $\alpha=0.9$ we get $-0.2$ and $6.2$. The third pair was not crossed.

*Mutation.* Only the last individual was hit, by a push of $-0.9$ standard deviations: $5-0.9\cdot2=3.2$.

The mean value fell from $20.83$ to $4.30$, and the best from $4$ to $0.04$.

## Watching a population

The next example is the two-dimensional Rastrigin function, a bowl covered with a regular pattern of about a hundred valleys, shifted so that its minimum lies at $(1.7,-2.3)$ (see [global optimization](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/global_optimization.md)). There are 50 individuals, with $p_c=0.7$ and $p_m=0.1$.

![A population scattered over the box concentrates around the global minimum](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/genetic_population.png)

After three generations the outer regions are abandoned. After ten the population is centred on the right valley (the star). The straight arms of the final cross are mutants: usually only one coordinate is changed, so they lie directly beside or above the cluster.

## Why mutation is needed

Blending pulls children toward the middle, and that shrinks the population. We can compute how fast. Let two independent parents have variance $V$. The variance of a child, averaged over $\alpha$, is

$$
\mathbb E\big[\alpha^2+(1-\alpha)^2\big]\,V=\left(\tfrac13+\tfrac13\right)V=\tfrac23V .
$$

With crossover probability $p_c=0.7$, one generation multiplies the variance by $1-0.7/3\approx0.77$, even without any selection. Selection shrinks it further.

![Spread of the population over the generations for three mutation rates](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/genetic_diversity.svg)

This plot averages 30 runs. Without mutation the spread falls exponentially, from $2.9$ to $10^{-5}$ in 39 generations. From then on all individuals are practically the same point, and blending identical parents gives nothing new. If the population has collapsed into the wrong valley, it will stay there. This is called premature convergence. Mutation adds fresh variance in every generation and holds the spread at a level where adding and shrinking balance: about $0.35$ for $p_m=0.1$, and about $1.5$ if every gene is mutated.

How much is right? One lucky run cannot tell, so here are 200 runs for each setting, all with 2,000 evaluations. A run counts as successful if its best value is below $0.5$, which only the valley of the global minimum allows.

![Final values of 200 runs for each of five mutation rates](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/genetic_mutation_rates.svg)

Without mutation, fewer than half of the runs find the right valley. At $p_m=0.3$ the success rate is about 96%, but the median value, $0.064$, is worse than the $0.014$ reached with $p_m=0.1$, because constant disturbance prevents fine tuning. At $p_m=1$ the algorithm approaches a random search around the current cluster. More exploration makes it more reliable but less precise.

## A built-in preference for the middle

Since blended children always lie between their parents, a population spread over a box tends to contract toward the interior. This flatters the algorithm on test functions with their minimum at the centre. Move the Rastrigin minimum to $(c,-c)$ and count successes over 200 runs with the settings above:

| position $c$ | $0$ | $2$ | $4$ | $5$ |
| --- | --: | --: | --: | --: |
| success rate | $91.5\%$ | $87\%$ | $45\%$ | $36.5\%$ |

The function has the same shape in all four cases, and only its position in the box $[-5.12,5.12]^2$ has changed. A benchmark centred at the origin would have shown only the first column. Use a generous box, with the plausible solutions well inside it.

## In code

Tournament and blending, as implemented:

```python
for i in range(pop_size):
    a, b = rng.choice(pop_size, size=2, replace=False)
    winner = a if fitness[a] < fitness[b] else b
    new_population[i] = population[winner]

for i in range(0, pop_size - 1, 2):
    if rng.random() < crossover_rate:
        alpha = rng.uniform(0, 1, size=n)
        child1 = alpha * new_population[i] + (1 - alpha) * new_population[i + 1]
        child2 = (1 - alpha) * new_population[i] + alpha * new_population[i + 1]
```

The best individual ever seen is stored separately and returned, but it is not put back into the population. Many implementations do so (*elitism*), which prevents a good solution from being blended away. A run costs exactly $P(G+1)$ evaluations for population size $P$ and $G$ generations, so the defaults, $P=50$ and $G=200$, mean $10{,}050$.

The function handles real variables in a box. Other constraints need more care: a penalty added to $f$, or a repair step. Blending with a different $\alpha$ per coordinate can leave even a convex feasible set that is not a box.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/8_optimization/global_optimization/implementation/global_optimization.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/8_optimization/global_optimization/examples/example.ipynb)

## When to use one

Genetic algorithms suit problems that offer no gradient, have many local minima, and allow many evaluations, ideally in parallel. They are especially useful when solutions are structured objects such as schedules, designs or layouts, and combining halves of two good solutions makes sense. That calls for custom crossover and mutation, which this implementation does not include.

Among population methods, look at differential evolution too, available as `scipy.optimize.differential_evolution`. It scales each mutation by the difference between two current individuals, so its steps shrink as the population contracts. On the shifted problem above, with the same 2,000 evaluations, it found the right valley in all of 100 runs.

For a smooth function with few minima, population methods are a waste: [BFGS](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/newton_and_quasi_newton.md) from several starting points needs far fewer evaluations and delivers more digits. Whatever the problem, run several seeds, report the distribution, and compare with random search at the same budget. The result is the best point found, without any certificate that it is the best there is.
