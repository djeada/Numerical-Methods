# Jacobi Method

The Jacobi method solves a linear system by guessing and repeatedly correcting the guess. Each equation is put in charge of one unknown. In every round, or **sweep**, each equation looks at the current values of the other unknowns and works out what its own unknown would have to be. Then all the unknowns are replaced at once, and the next sweep begins.

If the corrections settle down, they settle on the exact solution. The question that occupies most of this note is when they do, and how fast.

The attraction is that the matrix $A$ in $A\mathbf{x}=\mathbf{b}$ is only read, never changed. When $A$ is huge but consists mostly of zeros, [elimination](https://github.com/djeada/Numerical-Methods/blob/master/notes/2_systems_of_equations/gaussian_elimination.md) may fill those zeros with new numbers. A Jacobi sweep simply skips them. And since every unknown is computed from the *old* values only, all of them can be computed in parallel.

## The update

Equation $i$ of the system is $\sum_j a_{ij}x_j=b_i$. Keep the term with $x_i$ on the left, move everything else to the right, and divide by the diagonal entry:

$$
x_i=\frac{1}{a_{ii}}\Bigl(b_i-\sum_{j\ne i}a_{ij}x_j\Bigr).
$$

Nothing has been solved yet, because the right-hand side contains the other unknowns. Jacobi's idea is to insert the values from sweep $k$ there and call the result sweep $k+1$:

$$
x_i^{(k+1)}=\frac{1}{a_{ii}}\Bigl(b_i-\sum_{j\ne i}a_{ij}x_j^{(k)}\Bigr),\qquad i=1,\ldots,n.
$$

The diagonal entries must be nonzero; reorder the equations if one is not.

## Worked example

Take

```math
\begin{aligned}2x-y&=5,\\x+3y&=7.\end{aligned}
```

The first equation is in charge of $x$ and the second of $y$:

$$
x^{(k+1)}=\frac{5+y^{(k)}}{2},\qquad y^{(k+1)}=\frac{7-x^{(k)}}{3}.
$$

Start from $(0,0)$. The first sweep gives $x=5/2=2.5$ and $y=7/3=2.3333$. The second gives $x=(5+2.3333)/2=3.6667$ and $y=(7-2.5)/3=1.5$. Notice that $y$ was computed from the old $x=2.5$, not from the new $3.6667$.

The exact solution is $x=\frac{22}{7}\approx3.142857$, $y=\frac97\approx1.285714$, so we can measure the error of each sweep. The last column is the larger of the two component errors.

| sweep $k$ | $x^{(k)}$ | $y^{(k)}$ | largest error |
| --: | --: | --: | --: |
| 0 | 0.0000 | 0.0000 | 3.142857 |
| 1 | 2.5000 | 2.3333 | 1.047619 |
| 2 | 3.6667 | 1.5000 | 0.523810 |
| 3 | 3.2500 | 1.1111 | 0.174603 |
| 4 | 3.0556 | 1.2500 | 0.087302 |
| 5 | 3.1250 | 1.3148 | 0.029101 |
| 6 | 3.1574 | 1.2917 | 0.014550 |

The factor from one row to the next alternates between $3$ and $2$, but over any *two* sweeps the error shrinks by exactly $6$. That regularity is worth explaining.

![Jacobi iterates spiral into the solution, or away from it when the equations are swapped](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/2_systems_of_equations/resources/plots/jacobi_method_paths.svg)

The left panel shows the sweeps as points in the plane, spiralling into the crossing of the two lines. The right panel uses the same two equations and the same starting point, but puts $x+3y=7$ in charge of $x$ and $2x-y=5$ in charge of $y$. The solution has not moved, yet the iterates fly away from it: $(0,0)$, $(7,-5)$, $(22,9)$, $(-20,39)$. The method depends on which equation is assigned to which unknown.

## How the error evolves

Write $A=D+R$, where $D$ holds the diagonal of $A$ and $R$ everything else. The sweep is

```math
\mathbf{x}^{(k+1)}=D^{-1}\bigl(\mathbf{b}-R\,\mathbf{x}^{(k)}\bigr).
```

The exact solution $\mathbf{x}^\ast$ satisfies the same relation with $\mathbf{x}^\ast$ on both sides, since that is just $A\mathbf{x}^\ast=\mathbf{b}$ rearranged. Subtract the two. The vector $\mathbf{b}$ cancels, and the error $\mathbf{e}^{(k)}=\mathbf{x}^{(k)}-\mathbf{x}^\ast$ obeys

```math
\mathbf{e}^{(k+1)}=T\,\mathbf{e}^{(k)},\qquad T=-D^{-1}R .
```

Every sweep multiplies the error by the same matrix $T$, so $\mathbf{e}^{(k)}=T^k\mathbf{e}^{(0)}$. In the example,

```math
T=\begin{bmatrix}0&\frac12\\-\frac13&0\end{bmatrix},\qquad
T^2=\begin{bmatrix}-\frac16&0\\0&-\frac16\end{bmatrix}.
```

Two sweeps multiply the error by $-\frac16$. It shrinks sixfold and changes sign, which is half a turn of the spiral.

For a general matrix, look at the eigenvectors of $T$. Along an eigenvector with eigenvalue $\lambda$, each sweep multiplies the error by $\lambda$. Assume first that the eigenvectors $\mathbf{v}_1,\ldots,\mathbf{v}_n$ form a basis and expand the initial error in it:

```math
\mathbf{e}^{(0)}=\sum_i c_i\mathbf{v}_i\quad\Longrightarrow\quad \mathbf{e}^{(k)}=\sum_i c_i\lambda_i^k\,\mathbf{v}_i.
```

After many sweeps the largest $\lvert\lambda_i\rvert$ dominates. It is called the **spectral radius** $\rho(T)$. The iteration converges from every starting vector exactly when

$$
\rho(T)<1,
$$

and it gains about $-\log_{10}\rho(T)$ decimal digits per sweep. (Without a full basis of eigenvectors the condition is the same, but powers of $k$ may multiply $\lambda^k$ and delay the decay.) In the example $\rho=1/\sqrt6\approx0.408$. With the equations swapped it is $\sqrt6\approx2.449$.

![Error against sweep number for three systems, each following its spectral radius](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/2_systems_of_equations/resources/plots/jacobi_method_error_decay.svg)

The dots are measured errors and the gray dashed lines are $\rho^k$ times the initial error. On a logarithmic axis each is a straight line whose slope is set by $\rho$. The orange dots are our example. The other two systems are discussed below.

## A test you can do by eye

Computing eigenvalues is harder than solving the system, so we want a simpler guarantee. A matrix is **strictly diagonally dominant** if in every row the diagonal entry outweighs all the others together:

$$
\lvert a_{ii}\rvert>\sum_{j\ne i}\lvert a_{ij}\rvert\quad\text{for every } i.
$$

Then Jacobi converges. To prove it, let $E$ be the largest component of the error in magnitude, $E=\max_j\lvert e_j^{(k)}\rvert$. Component $i$ of the next error is

```math
\lvert e_i^{(k+1)}\rvert
=\Bigl\lvert\sum_{j\ne i}\frac{a_{ij}}{a_{ii}}\,e_j^{(k)}\Bigr\rvert
\le\frac{\sum_{j\ne i}\lvert a_{ij}\rvert}{\lvert a_{ii}\rvert}\,E
\le q\,E,
\qquad
q=\max_i\frac{\sum_{j\ne i}\lvert a_{ij}\rvert}{\lvert a_{ii}\rvert}<1.
```

This holds for every $i$, so the largest error shrinks at least by the factor $q$ in each sweep, whatever the starting point. The example has row ratios $\frac12$ and $\frac13$, hence $q=\frac12$. The table respects this bound and usually beats it.

The condition is sufficient, not necessary. It is also a statement about the order of the equations: when a system looks hopeless, check whether swapping rows brings the large entries onto the diagonal.

## Knowing when to stop

We cannot see the error, only the size of the last step $\mathbf{s}=\mathbf{x}^{(k+1)}-\mathbf{x}^{(k)}$. The two are related. The old error is the new error minus the step, $\mathbf{e}^{(k)}=\mathbf{e}^{(k+1)}-\mathbf{s}$, so $\mathbf{e}^{(k+1)}=T(\mathbf{e}^{(k+1)}-\mathbf{s})$. Write $\lVert\cdot\rVert_\infty$ for the largest component. Since $T$ shrinks it at least by $q$,

$$
\lVert\mathbf{e}^{(k+1)}\rVert_\infty\le q\lVert\mathbf{e}^{(k+1)}\rVert_\infty+q\lVert\mathbf{s}\rVert_\infty
\quad\Longrightarrow\quad
\lVert\mathbf{e}^{(k+1)}\rVert_\infty\le\frac{q}{1-q}\lVert\mathbf{s}\rVert_\infty .
$$

For the example $q/(1-q)=1$: the remaining error is never larger than the last step. When $q$ is close to one the factor explodes, and small steps may merely mean slow progress. Looking at the residual $\mathbf{b}-A\mathbf{x}^{(k)}$ instead does not help, because it is the same information in other units: row by row, the next step is the residual divided by $a_{ii}$.

A program can still find out how slow the progress is, by watching the steps. Let $s_k$ be the size of step $k$, and suppose that two sweeps multiply it by about $q_2=s_k/s_{k-2}$. The steps still to come then come in pairs, each pair $q_2$ times the one before, and together they add up to

```math
(s_{k-1}+s_k)\,(q_2+q_2^2+\cdots)=(s_{k-1}+s_k)\,\frac{q_2}{1-q_2}.
```

This is an estimate of the remaining error, and the implementation stops when it falls below the tolerance. Two sweeps are compared rather than one because, as in our table, single factors often alternate. The estimate is not a guarantee. It can be fooled if a slowly fading part of the error is still hidden behind a quickly fading one.

The tolerance is relative: `epsilon=1e-8` asks for an error of $10^{-8}$ times the largest component of $\mathbf{x}$, so the result is equally good whether $\mathbf{x}$ is measured in metres or in nanometres. The example stops after $21$ sweeps with an error of $1.7\times10^{-8}$, which is $5.5\times10^{-9}$ of $x\approx3.14$.

## A slow case: heat in a rod

Hold the left end of a rod at $100$ degrees and the right end at $0$, and mark $n$ points in between. In the steady state each point has the average temperature of its two neighbours,

$$
-T_{i-1}+2T_i-T_{i+1}=0 ,
$$

and one Jacobi sweep replaces every temperature by exactly that average.

![Jacobi iterates for a rod with 20 interior points after 5, 20, 100 and 500 sweeps](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/2_systems_of_equations/resources/plots/jacobi_method_rod.svg)

The exact answer is a straight line. Starting from zero, information from the hot end travels one point per sweep: after $5$ sweeps, everything beyond the fifth point is still exactly $0$. Even after $100$ sweeps the curve sags.

The spectral radius can be found by hand. Here $T$ averages neighbours, and applied to the vector with entries $\sin(i\theta)$ it gives

```math
\tfrac12\bigl(\sin((i-1)\theta)+\sin((i+1)\theta)\bigr)=\cos\theta\,\sin(i\theta).
```

So these vectors are eigenvectors with eigenvalue $\cos\theta$, provided they vanish at both ends, which requires $\theta=m\pi/(n+1)$ for $m=1,\ldots,n$. The largest magnitude is

$$
\rho=\cos\frac{\pi}{n+1}\approx1-\frac{\pi^2}{2(n+1)^2}.
$$

For $n=20$ this is $0.98883$, or $205$ sweeps per decimal digit. For $n=100$ it is $0.99952$, or $4759$ sweeps per digit. Refining the grid by two makes the method about four times slower, on top of the larger cost of each sweep.

This is also where a naive stopping test goes wrong. For $n=100$ the steps drop below $10^{-8}$ after $32{,}313$ sweeps, and at that moment the error is $1.0\times10^{-5}$, a thousand times larger. The implementation measures the slow progress and continues to sweep $38{,}557$. There the last step is $4.9\times10^{-10}$ and the error is $5.0\times10^{-7}$, which is $5.1\times10^{-9}$ of the highest temperature, as requested. You have to allow it that many sweeps, though: with the default limit of $1000$ it raises an error.

## A case that diverges

Symmetric positive definite matrices are usually the friendly ones, but they do not guarantee convergence here. Take

```math
A=\begin{bmatrix}1&0.9&0.9\\0.9&1&0.9\\0.9&0.9&1\end{bmatrix}.
```

Its eigenvalues are $2.8$, $0.1$ and $0.1$, all positive. Since $D=I$, the iteration matrix is $T=I-A$, with eigenvalues $-1.8$, $0.9$ and $0.9$. The spectral radius is $1.8$, and the red dots in the error plot grow by that factor in every sweep. [Gauss-Seidel](https://github.com/djeada/Numerical-Methods/blob/master/notes/2_systems_of_equations/gauss_seidel.md) converges for this matrix, and for every symmetric positive definite one.

## In code

```python
R = A - np.diagflat(D)
for _ in range(max_iterations):
    x_new = (b - R @ x) / D
    steps.append(np.abs(x_new - x).max())
    x = x_new
    scale = np.abs(x).max() + steps[-1]
    if steps[-1] == 0 or _estimated_error(steps) <= epsilon * scale:
        return x
```

Here `D` is the vector of diagonal entries, and `_estimated_error` evaluates the formula derived above. (The added step in `scale` only matters in the first sweeps; it keeps the scale from being zero. With $\mathbf{b}=\mathbf{0}$, where the solution has no size of its own, the code uses the size of the starting guess.) The old and new vectors are kept apart; overwriting `x` component by component would turn this into Gauss-Seidel.

The function never returns an unfinished answer. It raises an error after `max_iterations=1000` sweeps, and earlier if the steps have grown so much that the iteration is clearly diverging. This version stores $A$ as a dense array; for a truly sparse problem use a sparse format, so that the zeros really are skipped.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/2_systems_of_equations/jacobi_method/implementation/jacobi_method.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/2_systems_of_equations/jacobi_method/examples/example.ipynb)

## When to use it

For a small or dense system, use elimination or [LU decomposition](https://github.com/djeada/Numerical-Methods/blob/master/notes/2_systems_of_equations/lu_decomposition.md). Jacobi makes sense when the matrix is large, sparse and strongly diagonally dominant, and particularly when many processors can share a sweep. A good starting guess, such as the solution from the previous time step, saves sweeps but cannot repair divergence.

On one processor Gauss-Seidel usually needs about half as many sweeps for the same work per sweep. For demanding problems both are more often found as components inside faster methods, namely multigrid and preconditioned conjugate gradients, where a few cheap sweeps remove the jagged part of the error. (Jacobi has to be damped for that job, moving only part of the way in each sweep.)
