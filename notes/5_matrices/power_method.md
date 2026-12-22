# Power Method

Take almost any vector, multiply it by a matrix over and over, and watch its direction. It swings toward the eigenvector whose eigenvalue is largest in absolute value and stays there. The power method is this observation turned into an algorithm: multiply, rescale, repeat.

It finds only one eigenvalue, but it needs nothing from the matrix except the ability to multiply it by a vector. That makes it practical for matrices far too large to factorize. The original PageRank computation, which ranks web pages by the dominant eigenvector of an enormous sparse matrix, is a power iteration.

If the words eigenvalue and eigenvector are new, start with the [note on eigenvalues](https://github.com/djeada/Numerical-Methods/blob/master/notes/5_matrices/eigenvalues_and_eigenvectors.md).

## The iteration

Start from a nonzero vector $x_0$ of length one. At each step,

$$
y=Ax_k,\qquad x_{k+1}=\frac{y}{\lVert y\rVert}.
$$

The division keeps the numbers from overflowing or shrinking to zero. It changes only the length, never the direction.

To turn a direction $x$ into an eigenvalue estimate, ask which number $\lambda$ makes $\lambda x$ the best match for $Ax$. This is a least-squares problem in one unknown, and its solution is the *Rayleigh quotient*

$$
\rho(x)=\frac{x^\top Ax}{x^\top x}.
$$

If $x$ is an eigenvector, $\rho(x)$ is exactly its eigenvalue.

## A worked example

Take

```math
A=\begin{bmatrix}2&1\\1&3\end{bmatrix},\qquad x_0=\begin{bmatrix}1\\0\end{bmatrix}.
```

Since rescaling does not affect direction, we can postpone it and work with whole numbers:

```math
\begin{bmatrix}1\\0\end{bmatrix}\to\begin{bmatrix}2\\1\end{bmatrix}\to\begin{bmatrix}5\\5\end{bmatrix}\to\begin{bmatrix}15\\20\end{bmatrix}\to\begin{bmatrix}50\\75\end{bmatrix}\to\cdots
```

After three steps the direction is $(15,20)$, or $x_3=(0.6,0.8)$ at unit length. Its Rayleigh quotient is

$$
\rho(x_3)=2(0.6)^2+2(0.6)(0.8)+3(0.8)^2=0.72+0.96+1.92=3.6.
$$

The exact eigenvalues solve $\lambda^2-5\lambda+5=0$, so $\lambda_1=(5+\sqrt5)/2=3.618034$ and $\lambda_2=1.381966$. Three multiplications already give $\lambda_1$ to within half a percent.

| $k$ | $x_k$ | angle to $v_1$ | $\rho(x_k)$ | $\lambda_1-\rho(x_k)$ |
| --: | --- | --: | --: | --: |
| $0$ | $(1.0000,\thinspace0.0000)$ | $58.283^\circ$ | $2.000000$ | $1.618034$ |
| $1$ | $(0.8944,\thinspace0.4472)$ | $31.717^\circ$ | $3.000000$ | $0.618034$ |
| $2$ | $(0.7071,\thinspace0.7071)$ | $13.283^\circ$ | $3.500000$ | $0.118034$ |
| $3$ | $(0.6000,\thinspace0.8000)$ | $5.152^\circ$ | $3.600000$ | $0.018034$ |
| $4$ | $(0.5547,\thinspace0.8321)$ | $1.973^\circ$ | $3.615385$ | $0.002649$ |
| $5$ | $(0.5369,\thinspace0.8437)$ | $0.754^\circ$ | $3.617647$ | $0.000387$ |
| $6$ | $(0.5300,\thinspace0.8480)$ | $0.288^\circ$ | $3.617978$ | $0.000056$ |

Toward the end the angle shrinks by a factor of about $0.38$ per step, and the eigenvalue error by about $0.15$. Both numbers can be predicted.

## Why it converges, and how fast

Suppose $A$ has independent eigenvectors $v_1,\dots,v_n$ and its eigenvalues satisfy

$$
\lvert\lambda_1\rvert>\lvert\lambda_2\rvert\ge\cdots\ge\lvert\lambda_n\rvert.
$$

Write the starting vector in terms of the eigenvectors, $x_0=c_1v_1+c_2v_2+\cdots+c_nv_n$. Multiplying by $A$ multiplies each term by its own eigenvalue, so after $k$ steps

$$
A^kx_0=c_1\lambda_1^kv_1+c_2\lambda_2^kv_2+\cdots+c_n\lambda_n^kv_n.
$$

Everything grows or shrinks at once, which makes the outcome hard to see. Pull out the fastest-growing factor:

$$
A^kx_0=\lambda_1^k\left[c_1v_1+c_2\left(\frac{\lambda_2}{\lambda_1}\right)^kv_2+\cdots+c_n\left(\frac{\lambda_n}{\lambda_1}\right)^kv_n\right].
$$

Every ratio in the brackets is smaller than one in absolute value, so its powers go to zero and only $c_1v_1$ survives. The factor in front affects the length, which we discard anyway. The slowest term to disappear is the one with $\lambda_2$, and therefore

```math
\text{direction error after }k\text{ steps}\;\approx\;\text{constant}\cdot\left\lvert\frac{\lambda_2}{\lambda_1}\right\rvert^k.
```

In the example the ratio is $1.381966/3.618034=0.381966$, which is the factor seen in the angle column.

The eigenvalue does better when $A$ is symmetric. Take the $2\times2$ case and let $\theta$ be the angle between the unit vector $x$ and $v_1$. The unit eigenvectors are perpendicular, so $x=\cos\theta\thinspace v_1+\sin\theta\thinspace v_2$ and

$$
\rho(x)=\lambda_1\cos^2\theta+\lambda_2\sin^2\theta
\quad\Longrightarrow\quad
\lambda_1-\rho(x)=(\lambda_1-\lambda_2)\sin^2\theta.
$$

The angle enters *squared*. Halving the angle quarters the eigenvalue error, and the convergence factor becomes $(\lambda_2/\lambda_1)^2=0.1459$. The same squaring happens in $n$ dimensions. For a nonsymmetric matrix the eigenvectors are not perpendicular, the cross terms remain, and the eigenvalue generally converges only as fast as the vector.

![Iterates swinging toward the dominant eigenvector, and both errors falling along straight lines on a log scale](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/5_matrices/resources/plots/power_method_turning.svg)

On the left, each arrow covers a fixed fraction of the remaining gap to the dashed line. On the right the direction error, measured as $\tan\theta$, follows its predicted line exactly. The eigenvalue error needs a couple of steps to settle and then falls twice as steeply.

## When it is slow, and when it fails

The ratio decides everything. To gain one decimal digit in the direction takes $1/\log_{10}\lvert\lambda_1/\lambda_2\rvert$ steps: about 3.3 steps for a ratio of $0.5$, about 22 for $0.9$, and about 229 for $0.99$.

![Slow convergence for eigenvalue ratios near one, and iterates that never settle for tied eigenvalues](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/5_matrices/resources/plots/power_method_gap_and_failure.svg)

If two eigenvalues tie for the largest absolute value, the unwanted term never fades. The right panel shows two such cases. With eigenvalues $1$ and $-1$, the iterate jumps back and forth between two directions. With a complex pair, as in a rotation by $50^\circ$, it keeps turning forever. In both cases the program must detect that $Ax\approx\lambda x$ never becomes true.

A more treacherous failure comes from the starting vector. The argument needs $c_1\ne0$. Take

```math
B=\begin{bmatrix}2&-1\\-1&2\end{bmatrix},\qquad x_0=\begin{bmatrix}1\\1\end{bmatrix}.
```

The eigenvalues are $3$ and $1$. But $Bx_0=(1,1)=x_0$, so the iteration starts on the eigenvector for $1$ and reports $1$, with a perfect residual. This is not contrived: a vector of ones looks like a natural start, and symmetric problems often make it perpendicular to the dominant eigenvector. In long iterations, rounding errors usually plant a small component along $v_1$ that eventually grows, but a program that stops early never sees it.

A vector of random numbers avoids the trap, because hitting an exactly perpendicular direction by chance is practically impossible. The repository's default start is such a vector, drawn once from a fixed seed so that every run gives the same result. For $B$ it finds $3$.

Ties can be broken as well, if they are of the kind $\lambda$ and $-\lambda$. Adding $s$ to every diagonal entry adds $s$ to every eigenvalue. The pair $1,-1$ becomes $1+s$ and $-1+s$, which no longer tie. Run the method on $A+sI$ and subtract $s$ from the result. A complex pair of a real matrix cannot be separated by a real shift, since both members always move together.

## Knowing when to stop

It is tempting to stop when $\lVert x_{k+1}-x_k\rVert$ is small. If $\lambda_1$ is negative, however, the iterate flips sign at every step, and this difference never becomes small even though the direction has converged.

The reliable test is the residual $\lVert Ax-\hat\lambda x\rVert$ for a unit vector $x$, because it measures directly how well the pair satisfies the definition. A small residual does not prove that the pair is the *dominant* one, as the matrix $B$ just showed.

Watching only the eigenvalue estimate is not enough. For a diagonal matrix with entries $1$ and $0.9999$ and the start $(1,1)$, the estimate begins at $0.99995$ and changes by only $5\times10^{-9}$ in the first step. It looks settled, but it is a blend of the two eigenvalues. The residual, $5\times10^{-5}$, gives it away.

## Inverse iteration: choosing which eigenvalue to find

The power method always finds the largest eigenvalue. To reach the others, change the matrix so that the one you want becomes the largest.

If $Av=\lambda v$, then subtracting $\sigma v$ from both sides gives $(A-\sigma I)v=(\lambda-\sigma)v$. Provided $\sigma$ is not itself an eigenvalue, we can invert:

```math
(A-\sigma I)^{-1}v=\frac{1}{\lambda-\sigma}\,v.
```

The eigenvectors are unchanged, while the eigenvalue closest to the *shift* $\sigma$ becomes the largest, because its denominator is the smallest. Running the power method on this inverse is called shifted inverse iteration. With $\sigma=0$ it finds the eigenvalue of smallest absolute value.

The inverse is never formed. Each step solves a linear system instead:

```math
(A-\sigma I)\,y=x_k,\qquad x_{k+1}=\frac{y}{\lVert y\rVert}.
```

The convergence factor follows from the earlier result, applied to the new eigenvalues:

$$
\frac{\lvert\lambda_{\text{closest}}-\sigma\rvert}{\lvert\lambda_{\text{next}}-\sigma\rvert},
$$

where $\lambda_{\text{next}}$ is the second closest to the shift.

**By hand.** Return to

```math
A=\begin{bmatrix}2&1\\1&3\end{bmatrix}
```

and choose $\sigma=1$ to look for the smaller eigenvalue. Then

```math
A-I=\begin{bmatrix}1&1\\1&2\end{bmatrix},\qquad (A-I)^{-1}=\begin{bmatrix}2&-1\\-1&1\end{bmatrix}.
```

From $(1,0)$ the iterates, before rescaling, are $(2,-1)$, $(5,-3)$ and $(13,-8)$. Their Rayleigh quotients are

$$
\frac{7}{5}=1.4,\qquad \frac{47}{34}=1.382353,\qquad \frac{322}{233}=1.381974,
$$

against the exact $1.381966$. The convergence factor is $0.381966/2.618034=0.1459$, and squared, for the eigenvalue of this symmetric matrix, it is $0.0213$: more than a digit and a half per step.

![Iterations needed by inverse iteration as a function of the shift, with spikes halfway between eigenvalues](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/5_matrices/resources/plots/power_method_shifts.svg)

This figure uses the $3\times3$ matrix with $2$ on the diagonal and $-1$ beside it, whose eigenvalues are $0.586$, $2$ and $3.414$ (dashed lines). The color shows which eigenvalue was found, and it is always the nearest. Close to an eigenvalue a handful of iterations is enough. Halfway between two of them there is a tie, and the count shoots up.

A shift very near an eigenvalue makes $A-\sigma I$ nearly singular, which sounds dangerous. It is harmless here: the large error in the solution $y$ points almost entirely along the eigenvector we are looking for. Only an exact hit is a problem, because the system then has no unique solution. This is why inverse iteration is the standard way to get an eigenvector once its eigenvalue is known approximately.

## In code

The heart of the repository's power method is

```python
for _ in range(max_iterations):
    y = A @ x
    y_norm = np.linalg.norm(y)
    eigenvalue = x @ y  # Rayleigh quotient, since x has length one
    if np.linalg.norm(y - eigenvalue * x) <= tol * y_norm:
        return float(eigenvalue), x
    x = y / np.copysign(y_norm, eigenvalue)
```

One multiplication by $A$ per step provides everything: the next direction, the Rayleigh quotient and the residual. Giving the length the sign of the eigenvalue keeps `x` from flipping when $\lambda_1$ is negative. The residual is compared with $\lVert Ax\rVert\approx\lvert\lambda\rvert$, so the test means the same for matrices with large and small entries. Rotations and ties never pass it and end in a `ValueError`.

`inverse_power_method` takes a `shift` and runs the same loop, with a linear solve in place of the multiplication:

```python
factors = lu_factor(A - shift * np.eye(n))
for _ in range(max_iterations):
    y = lu_solve(factors, x)
    y /= np.linalg.norm(y)
    turned = np.linalg.norm(y - (x @ y) * x)
    x = y
    if turned <= tol:
        return x @ A @ x, x
```

The matrix is the same in every step, so it is factored once, at a cost of about $\frac23n^3$ operations, and each step then needs only two triangular solves with $2n^2$ operations. The quantity `turned` is the sine of the angle between two successive iterates. It is the residual of the power method for $(A-\sigma I)^{-1}$, and it guarantees that $\lVert Ax-\lambda x\rVert\le\texttt{tol}\cdot\lvert\lambda-\sigma\rvert$, up to rounding. If the nearest eigenvalues are a complex pair, they are equally far from any real shift, and the function raises an error.

- [Power method implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/5_matrices/power_method/implementation/power_method.py) and [notebook](https://github.com/djeada/Numerical-Methods/blob/master/src/5_matrices/power_method/examples/example.ipynb)
- [Inverse power method implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/5_matrices/inverse_power_method/implementation/inverse_power_method.py) and [notebook](https://github.com/djeada/Numerical-Methods/blob/master/src/5_matrices/inverse_power_method/examples/example.ipynb)

## When to use it

Use the power method when the matrix is large and sparse, only the dominant eigenpair matters, and the gap to the next eigenvalue is reasonable. Each step costs one matrix-vector product and the storage of a few vectors.

Use inverse iteration when you know roughly where the eigenvalue lies, or want the smallest one, and can afford to factorize $A-\sigma I$.

A second eigenpair of a symmetric matrix can be found by *deflation*: subtract $\lambda_1v_1v_1^\top$ from $A$, which replaces $\lambda_1$ by zero and leaves the rest alone. Errors accumulate with every eigenpair removed, so this suits two or three of them. For several eigenvalues of a large matrix, Lanczos or Arnoldi methods (`scipy.sparse.linalg.eigsh` and `eigs`) use the same multiplications far more efficiently. For all eigenvalues of a moderate dense matrix, use the [QR method](https://github.com/djeada/Numerical-Methods/blob/master/notes/5_matrices/qr_method.md).
