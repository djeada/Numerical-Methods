# Eigenvalue Decomposition (EVD)

An [eigenvector](https://github.com/djeada/Numerical-Methods/blob/master/notes/5_matrices/eigenvalues_and_eigenvectors.md) is a direction that a matrix stretches without turning. If a matrix has enough of them to build a full coordinate system, we can describe every vector in those coordinates, and the matrix becomes nothing more than a list of stretch factors. The eigenvalue decomposition writes this change of viewpoint as a product of three matrices.

The reward is that hard questions become easy ones. "What does this process look like after 50 steps?" normally takes 50 matrix multiplications. In eigenvector coordinates it takes one power of each eigenvalue.

## Building the factorization

Let $A$ be an $n\times n$ matrix with eigenvectors $v_1,\dots,v_n$ and eigenvalues $\lambda_1,\dots,\lambda_n$, so that $Av_i=\lambda_iv_i$. Put the eigenvectors side by side as the columns of a matrix $P$. Multiplying a matrix by $A$ multiplies each column separately:

$$
AP=\begin{bmatrix}Av_1&\cdots&Av_n\end{bmatrix}
=\begin{bmatrix}\lambda_1v_1&\cdots&\lambda_nv_n\end{bmatrix}.
$$

Scaling the columns of $P$ is the same as multiplying $P$ from the right by a diagonal matrix $D$ with the eigenvalues on its diagonal. So

$$
AP=PD.
$$

Nothing has been assumed so far; this is just $n$ eigenvector equations written at once. If the eigenvectors are linearly independent, $P$ has an inverse, and we may multiply by it from the right:

$$
A=PDP^{-1}.
$$

A matrix that can be written this way is called *diagonalizable*.

## Reading it from right to left

For the matrix

```math
A=\begin{bmatrix}4&1\\2&3\end{bmatrix}
```

with eigenvalues $5$ and $2$ and eigenvectors $(1,1)$ and $(-1,2)$,

```math
P=\begin{bmatrix}1&-1\\1&2\end{bmatrix},\qquad
D=\begin{bmatrix}5&0\\0&2\end{bmatrix},\qquad
P^{-1}=\frac13\begin{bmatrix}2&1\\-1&1\end{bmatrix}.
```

Follow the vector $x=(1,0)$ through the three factors:

```math
\begin{bmatrix}1\\0\end{bmatrix}
\;\xrightarrow{P^{-1}}\;
\begin{bmatrix}0.667\\-0.333\end{bmatrix}
\;\xrightarrow{D}\;
\begin{bmatrix}3.333\\-0.667\end{bmatrix}
\;\xrightarrow{P}\;
\begin{bmatrix}4\\2\end{bmatrix}.
```

The first step finds the recipe $x=\tfrac23v_1-\tfrac13v_2$. The second scales each ingredient by its own eigenvalue. The third mixes them back together. The result is the first column of $A$, as it should be.

![A circle passing through the three stages: change to eigenvector coordinates, stretch along the axes, change back](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/5_matrices/resources/plots/evd_three_steps.svg)

The colored lines are the two eigenvector directions, and the black dot is $x$. Applying $P^{-1}$ makes the slanted lines horizontal and vertical. In those coordinates $D$ is a plain stretch along the axes. Applying $P$ tilts the lines back.

## Powers for free

Squaring the factorization makes the inner factors cancel:

$$
A^2=PD\underbrace{P^{-1}P}_{I}DP^{-1}=PD^2P^{-1},
\qquad\text{and in general}\qquad
A^k=PD^kP^{-1}.
$$

A diagonal matrix is raised to a power entry by entry, so only the numbers $\lambda_i^k$ are needed.

As an example, take a toy model of the weather. After a sunny day, the next day is sunny with probability $0.9$. After a rainy day, it is sunny with probability $0.5$. Writing the state as (probability of sun, probability of rain), one day corresponds to multiplying by

```math
T=\begin{bmatrix}0.9&0.5\\0.1&0.5\end{bmatrix}.
```

**Eigenvalues.** The trace is $1.4$ and the determinant is $0.45-0.05=0.4$, so $\lambda^2-1.4\lambda+0.4=(\lambda-1)(\lambda-0.4)$. The eigenvalues are $1$ and $0.4$.

**Eigenvectors.** For $\lambda=1$ the first row says $-0.1a+0.5b=0$, or $a=5b$. Scaled so that the probabilities add up to one, this is $(\tfrac56,\tfrac16)$. For $\lambda=0.4$ the first row says $0.5a+0.5b=0$, which gives $(1,-1)$.

**Start with rain.** The state $(0,1)$ splits as

```math
\begin{bmatrix}0\\1\end{bmatrix}
=\begin{bmatrix}5/6\\1/6\end{bmatrix}-\frac56\begin{bmatrix}1\\-1\end{bmatrix}.
```

After $k$ days the first part is multiplied by $1^k$ and the second by $0.4^k$, so

```math
\text{probability of sun after }k\text{ days}=\frac56-\frac56\,(0.4)^k.
```

| day $k$ | sun, by repeated multiplication | $\frac56-\frac56(0.4)^k$ | distance from $\frac56$ |
| --: | --: | --: | --: |
| $0$ | $0$ | $0$ | $0.8333$ |
| $1$ | $0.5$ | $0.5$ | $0.3333$ |
| $2$ | $0.7$ | $0.7$ | $0.1333$ |
| $3$ | $0.78$ | $0.78$ | $0.0533$ |
| $4$ | $0.812$ | $0.812$ | $0.0213$ |
| $5$ | $0.8248$ | $0.8248$ | $0.0085$ |

![Forecasts from a sunny and a rainy start approach 5/6, and the distance falls along straight lines on a log scale](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/5_matrices/resources/plots/evd_markov_chain.svg)

The two eigenvalues tell the whole story. The eigenvalue $1$ belongs to the long-run climate, five sunny days in six, which every start approaches. The eigenvalue $0.4$ says how fast today's weather is forgotten. In the right panel the points fall on straight lines whose slope is set by $0.4$, whatever the starting state.

The same reasoning applies whenever a matrix is used repeatedly. Components with $\lvert\lambda\rvert<1$ die out, components with $\lvert\lambda\rvert>1$ grow, and the largest $\lvert\lambda\rvert$ eventually dominates. Differential equations $x'=Ax$ work alike, with $e^{\lambda t}$ in place of $\lambda^k$.

## When there are not enough eigenvectors

Different eigenvalues always have independent eigenvectors, so a matrix with $n$ distinct eigenvalues is diagonalizable. Repeated eigenvalues need a closer look. The *algebraic multiplicity* of $\lambda$ counts how often it appears as a root of the characteristic polynomial; the *geometric multiplicity* counts its independent eigenvectors. The decomposition exists exactly when the two agree for every eigenvalue.

The identity matrix passes: 1 is a double eigenvalue and every direction is an eigenvector. The shear

```math
J=\begin{bmatrix}1&1\\0&1\end{bmatrix}
```

fails. It has the same double eigenvalue, but $(J-I)v=0$ forces the second component of $v$ to zero, so $(1,0)$ is the only direction. There is no second column for $P$.

A program may not tell you this. Given $J$, `np.linalg.eig` returns two eigenvectors that differ only by a rounding error of $2\times10^{-16}$, so $P$ is technically invertible. Multiplying the factors gives

```math
PDP^{-1}=\begin{bmatrix}1&0\\0&1\end{bmatrix}\ne J.
```

The answer is wrong by a full unit, with no warning. Testing $AP-PD$ does not reveal it either, since that difference is of size $10^{-16}$: both columns really are eigenvectors. What gives the game away is the *condition number* $\kappa(P)$, the ratio of the largest to the smallest stretch produced by $P$. Here it is about $9\times10^{15}$. Whenever you rely on $PDP^{-1}$, look at $\kappa(P)$.

How large is too large? Usually $J$ is hidden by a change of coordinates, and rounding errors of size $\varepsilon\approx2.2\times10^{-16}$ have disturbed it. Put $\varepsilon$ into the lower-left corner of $J$, and the characteristic equation becomes $(\lambda-1)^2=\varepsilon$. The double eigenvalue splits into $1\pm\sqrt\varepsilon$, with eigenvectors $(1,\pm\sqrt\varepsilon)$ and $\kappa(P)=1/\sqrt\varepsilon\approx7\times10^7$. For an $m$-fold eigenvalue with one eigenvector the same reasoning gives a splitting of $\varepsilon^{1/m}$ and an even larger $\kappa(P)$, near $\varepsilon^{-(m-1)/m}$. So a condition number of about $10^7$ or more means that the matrix cannot be told apart from a defective one. The repository's function raises an error at that point, a factor of ten below $1/\sqrt\varepsilon$ to be on the safe side.

## Nearly defective matrices

Exactly defective matrices are rare, but matrices close to them are not, and their eigenvalues are fragile. The condition number of $P$ measures how fragile.

Suppose $A$ is changed to $A+E$, and let $\mu$ be an eigenvalue of the changed matrix that is not an eigenvalue of $A$, with eigenvector $x$. In eigenvector coordinates $y=P^{-1}x$, the equation $(A+E)x=\mu x$ becomes

```math
(\mu I-D)\,y=P^{-1}EP\,y
\quad\Longrightarrow\quad
y=(\mu I-D)^{-1}P^{-1}EP\,y.
```

Take norms and cancel $\lVert y\rVert$. The norm of the diagonal matrix $(\mu I-D)^{-1}$ is one over the distance from $\mu$ to the nearest $\lambda_i$, so

```math
\min_i\lvert\mu-\lambda_i\rvert\;\le\;\lVert P^{-1}\rVert\,\lVert P\rVert\,\lVert E\rVert=\kappa(P)\,\lVert E\rVert.
```

This is the *Bauer-Fike theorem*. An error in the matrix can be magnified by up to $\kappa(P)$ on its way to the eigenvalues. For a symmetric matrix the eigenvectors can be chosen orthonormal, $\kappa(P)=1$, and nothing is magnified.

Now compare two matrices, both with eigenvalues $1$ and $2$:

```math
S=\begin{bmatrix}1.5&0.5\\0.5&1.5\end{bmatrix},\qquad
N=\begin{bmatrix}1&100\\0&2\end{bmatrix}.
```

The eigenvectors of $N$ are $(1,0)$ and $(100,1)$, less than one degree apart, and $\kappa(P)\approx200$.

![Perturbed eigenvalues stay put for orthogonal eigenvectors and scatter widely for nearly parallel ones](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/5_matrices/resources/plots/evd_sensitivity.svg)

Each orange dot is an eigenvalue after adding a random matrix of norm $0.01$. On the left the dots are hidden behind the blue markers, because no eigenvalue moved by more than $0.01$. On the right they are scattered over a region more than two units wide, and many have become complex.

You can check this by hand. Change the lower-left zero of $N$ to $0.01$, and the characteristic polynomial becomes $\lambda^2-3\lambda+1$ with roots $0.382$ and $2.618$. An error of $0.01$ in one entry has moved both eigenvalues by $0.618$. With $-0.01$ instead, the roots are $1.5\pm0.866i$.

## Symmetric matrices

For a real symmetric matrix the *spectral theorem* says that everything works out: the eigenvalues are real and there is a full set of orthonormal eigenvectors. Collected in an orthogonal matrix $Q$, they satisfy $Q^{-1}=Q^\top$, so

$$
A=QDQ^\top.
$$

No inverse is needed, and the change of coordinates magnifies no errors. This is the version used for covariance matrices in principal component analysis and for vibration modes. When eigenvalues are very close together their individual eigenvectors can still be sensitive, although the plane they span is not. Complex matrices with $AA^\ast=A^\ast A$, called *normal*, enjoy the same benefits with $Q^\ast$ (conjugate transpose) in place of $Q^\top$.

## In code

```python
def eigen_decomposition_full(A):
    eigenvalues, P = np.linalg.eig(A)
    ...                       # drop imaginary parts if all of them are zero
    if np.linalg.cond(P) > 0.1 / np.sqrt(np.finfo(float).eps):
        raise ValueError("Matrix is defective, or too close to defective: ...")
    return P, np.diag(eigenvalues), np.linalg.inv(P)
```

The companion `eigen_decomposition_real_full` first checks that the matrix is symmetric, compared with the size of its entries, and raises a `ValueError` if not. It then uses `np.linalg.eigh`, which guarantees real eigenvalues in ascending order and orthonormal eigenvectors, so that the transpose serves as $P^{-1}$. No check for defective matrices is needed there.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/5_matrices/eigen_value_decomposition/implementation/eigen_value_decomposition.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/5_matrices/eigen_value_decomposition/examples/example.ipynb)

## When to use it

Use the eigendecomposition when the question involves repeated application of a matrix, a linear differential equation, or independent modes, and especially when the matrix is symmetric.

For a nonsymmetric matrix with a large $\kappa(P)$, prefer the *Schur form* $A=QTQ^\ast$, where $T$ is triangular and $Q$ is unitary. It exists for every square matrix, and the [QR method](https://github.com/djeada/Numerical-Methods/blob/master/notes/5_matrices/qr_method.md) computes it. The Jordan form, which textbooks use to describe defective matrices, is of little numerical use because an arbitrarily small perturbation changes it completely.

For rectangular matrices, or questions about rank and approximation, use the [singular value decomposition](https://github.com/djeada/Numerical-Methods/blob/master/notes/5_matrices/singular_value_decomposition.md). A full dense eigendecomposition takes on the order of $n^3$ operations and $n^2$ memory, so for a large sparse matrix the [power method](https://github.com/djeada/Numerical-Methods/blob/master/notes/5_matrices/power_method.md) and its relatives compute only the eigenpairs you ask for.
