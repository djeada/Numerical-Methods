# Linear Programming

A linear program is the problem of making the best use of limited resources when everything is proportional: twice the production means twice the profit and twice the materials. Objective and constraints are all linear,

```math
\min_x\;c^\top x\quad\text{subject to}\quad Ax\le b,\quad x\ge0 .
```

Such problems can have thousands of variables, and yet they have a very simple geometry. A linear function has no valleys, so the best point is never in the interior. It is pushed against the boundary and slides into a corner. The simplex method takes this literally and walks from corner to corner.

## An example in two variables

A workshop makes two products with profits $5$ and $4$ per unit. The first needs $2$ hours of machine time and $1$ of labour, the second $1$ and $2$. There are $8$ machine hours and $7$ labour hours:

```math
\max\;5x_1+4x_2\quad\text{subject to}\quad2x_1+x_2\le8,\quad x_1+2x_2\le7,\quad x_1,x_2\ge0 .
```

![Feasible polygon, profit lines, and the simplex path along its edges](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/linear_programming_simplex_path.svg)

The shaded polygon contains all possible production plans. The dashed lines join plans of equal profit. Slide such a line outward as far as it still touches the polygon: the last contact is the corner $(3,2)$, with profit $23$. The other corners $(0,0)$, $(4,0)$ and $(0,3.5)$ give $0$, $20$ and $14$.

### Why a corner is always enough

Suppose the optimum is at a point that is not a corner. Then we can move a little in some direction $d$ and also in direction $-d$ without leaving the region. The objective changes by $c^\top d$ one way and $-c^\top d$ the other, so if $c^\top d\ne0$ one of them improves, contradicting optimality. Hence $c^\top d=0$, and we can slide along $d$ for free until a new constraint stops us. Repeat until no free direction is left, and we stand at a corner with the same value. The condition $x\ge0$ guarantees that the slide does stop, at least in one of the two directions.

So one could list all corners and compare them. That works in two dimensions and nowhere else: with 20 constraints and 20 nonnegative variables there can be up to $\binom{40}{20}\approx1.4\times10^{11}$ candidate intersections. We need a way to visit only a few.

## Corners in algebra

Give each constraint a **slack variable** that measures the unused resource:

$$
2x_1+x_2+s_1=8,\qquad x_1+2x_2+s_2=7,\qquad x_1,x_2,s_1,s_2\ge0 .
$$

Each edge of the polygon is now a place where one of the four variables is zero. A corner is where two of them are zero. The two zero variables are called *nonbasic*, and the other two, the **basis**, follow from the two equations. Moving to a neighbouring corner swaps one variable in the basis for one outside it. That swap is called a pivot.

## The simplex method by hand

Start from the corner $x_1=x_2=0$, where the basis is $s_1=8$, $s_2=7$. To match the code we minimize $z=-5x_1-4x_2$. The tableau lists the equations, and its last row the *reduced costs*, that is, how much $z$ changes per unit increase of each nonbasic variable:

| basis | $x_1$ | $x_2$ | $s_1$ | $s_2$ | value |
| --- | --: | --: | --: | --: | --: |
| $s_1$ | $\mathbf{2}$ | $1$ | $1$ | $0$ | $8$ |
| $s_2$ | $1$ | $2$ | $0$ | $1$ | $7$ |
| $z$ | $-5$ | $-4$ | $0$ | $0$ | $0$ |

**Which variable enters?** Increasing $x_1$ improves $z$ by $5$ per unit, the best rate. So $x_1$ enters.

**Which one leaves?** As $x_1$ grows, $s_1=8-2x_1$ reaches zero at $x_1=4$ and $s_2=7-x_1$ at $x_1=7$. We must stop at the first, so $s_1$ leaves. This is the *ratio test*: the smallest of $8/2$ and $7/1$.

**Pivot.** Divide the first row by $2$, then subtract multiples of it to clear the rest of the $x_1$ column:

| basis | $x_1$ | $x_2$ | $s_1$ | $s_2$ | value |
| --- | --: | --: | --: | --: | --: |
| $x_1$ | $1$ | $0.5$ | $0.5$ | $0$ | $4$ |
| $s_2$ | $0$ | $\mathbf{1.5}$ | $-0.5$ | $1$ | $3$ |
| $z$ | $0$ | $-1.5$ | $2.5$ | $0$ | $20$ |

We are at $(4,0)$ with profit $20$, which appears in the lower right corner. Only $x_2$ still has a negative reduced cost. The ratios are $4/0.5=8$ and $3/1.5=2$, so $s_2$ leaves:

| basis | $x_1$ | $x_2$ | $s_1$ | $s_2$ | value |
| --- | --: | --: | --: | --: | --: |
| $x_1$ | $1$ | $0$ | $0.667$ | $-0.333$ | $3$ |
| $x_2$ | $0$ | $1$ | $-0.333$ | $0.667$ | $2$ |
| $z$ | $0$ | $0$ | $2$ | $1$ | $23$ |

No reduced cost is negative, so no neighbouring corner is better. Because the problem is convex, no other corner is either. The solution is $(3,2)$ with profit $23$.

In matrix form, with $B$ the columns of the basic variables, the basic values are $B^{-1}b$, the column of an entering variable $j$ is $B^{-1}A_j$, and its reduced cost is $\bar c_j=c_j-c_B^\top B^{-1}A_j$: its own cost minus the cost of the basic variables it displaces.

## Duality: the prices in the last row

The final row contains two more numbers, $2$ and $1$, under the slack variables. Multiply the first constraint by $2$ and the second by $1$, and add:

$$
2(2x_1+x_2)+1(x_1+2x_2)=5x_1+4x_2\le2\cdot8+1\cdot7=23 .
$$

Without mentioning corners at all, this proves that *no* plan can earn more than $23$. Any nonnegative weights $y_1,y_2$ that reproduce at least the profits on the left give such an upper bound. Finding the best bound is itself a linear program, the **dual**:

```math
\min\;8y_1+7y_2\quad\text{subject to}\quad2y_1+y_2\ge5,\quad y_1+2y_2\ge4,\quad y\ge0 .
```

Its solution is $(2,1)$, with the same value $23$. Equality of the two optimal values is the strong duality theorem, and it holds whenever either problem has a finite optimum.

The weights are prices. One more machine hour raises the profit by $2$: with $b_1=9$ the solution moves to $(11/3,\thinspace5/3)$ and earns $25$. One more labour hour is worth only $1$. These are the multipliers of the [KKT conditions](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/lagrange_multipliers_and_kkt.md).

![Best profit as a function of the available machine time, piecewise linear with slopes 4, 2 and 0](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/linear_programming_shadow_price.svg)

A price holds only while the same constraints stay active. The profit curve is made of straight pieces: below $3.5$ machine hours, time is so scarce that an extra hour is worth $4$; above $14$ the labour runs out first and more machine time is worthless.

## Getting started: Phase I

The walk needs a corner to start from. With $b\ge0$ the origin will do. Otherwise it may not be feasible, as in

```math
\min\;2x_1+3x_2\quad\text{subject to}\quad x_1+x_2\ge4,\quad x_1+2x_2\ge6,\quad x\ge0 .
```

The two-phase method first adds an **artificial variable** to each violated row, which makes the origin acceptable by cheating: $x_1+x_2-s_1+t_1=4$ with $t_1=4$, and $x_1+2x_2-s_2+t_2=6$ with $t_2=6$. Phase I then runs the simplex method on the objective $t_1+t_2$. If it reaches zero, the cheating is over and we stand at a true corner. If it cannot, no feasible point exists. Phase II continues with the original cost. In this example two pivots bring us to $(2,2)$ with cost $10$, which is also optimal.

## When things go wrong

A solver can end in three ways, and should say which.

- **Infeasible.** $x_1+x_2\le1$ and $x_1+x_2\ge2$ contradict each other. Phase I ends with a positive value.
- **Unbounded.** For $\max x_1$ subject to $x_1-x_2\le1$ we can increase both variables forever. The simplex method notices when an entering column has no positive entry, so that no variable ever limits the step. In practice it usually means that a constraint was forgotten.
- **Optimal,** possibly after *degenerate* pivots. If more constraints than necessary meet at a corner, a pivot can change the basis without moving. In rare cases a sequence of such pivots returns to where it began and cycles forever. Bland's rule, which always picks the eligible variable with the smallest index, prevents this.

The number of pivots is another matter. On the specially built Klee-Minty problems, the usual entering rule visits every corner of a distorted cube, $2^n-1$ pivots for $n$ variables.

![Pivot counts double with each variable on Klee-Minty cubes but grow slowly on random problems](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/linear_programming_pivots.svg)

At $n=8$ the repository's solver needs 255 pivots on the cube, against an average of 3.8 on random problems of the same size. The gap explains why the method remained the standard for decades despite its exponential worst case.

## In code

`linear_programming(c, A_ub, b_ub, A_eq=..., b_eq=...)` minimizes, and always assumes $x\ge0$. Negate $c$ to maximize, and pass $a^\top x\ge\beta$ as $-a^\top x\le-\beta$. Infeasible and unbounded problems raise a `ValueError` that says which. The core of one iteration is:

```python
improving = np.flatnonzero(reduced_costs * unit < -tol * cost_size)
if improving.size == 0:
    return True  # optimal
pivot_col = int(improving[np.argmin(reduced_costs[improving])])
column = tableau[:-1, pivot_col]
rows = np.flatnonzero(column * unit[pivot_col] > tol * unit[basis])
if rows.size == 0:
    return False  # unbounded
ratios = tableau[rows, -1] / column[rows]
```

The array `unit` holds the natural size of each variable: $1$ for the unknowns, and the largest coefficient of its row for a slack. With it, "is this entry zero up to rounding?" gets the same answer whether a constraint is written in grams or in tonnes. For the same reason Phase I divides each artificial variable by the size of its row before adding them up.

The code chooses the most negative reduced cost and switches to Bland's rule after ten degenerate pivots in a row. After Phase I it pivots leftover artificial variables out of the basis and drops redundant equations.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/8_optimization/constrained_optimization/implementation/constrained_optimization.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/8_optimization/constrained_optimization/examples/example.ipynb)

## In practice

A dense tableau is right for learning and for small problems. Production solvers store the matrix in sparse form, factorize the basis instead of updating a full table, and scale and simplify the problem first. For very large problems they often use interior-point methods, which travel through the inside of the polygon and need a few dozen expensive iterations almost regardless of size. The simplex method stays attractive when a sequence of similar problems must be solved, because each solution provides an excellent starting corner for the next.

If the variables must be whole numbers, rounding the solution is not safe: the rounded point may be infeasible or far from the best. That is integer programming, a much harder problem that uses linear programs as building blocks. If the objective has curvature, see [quadratic programming](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/quadratic_programming.md).
