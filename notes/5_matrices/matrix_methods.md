# Matrix Methods

A matrix is a table of numbers, but it is more useful to think of it as an action: it takes a vector in and gives a vector out. Solving a linear system asks which input produced a given output. Eigenvalue methods ask which inputs come out pointing the same way. The singular value decomposition asks which inputs are stretched the most.

This note is a map of the chapter. It recalls the operations you need, introduces the idea of factorizing a matrix, and then runs the chapter's methods on one common problem so that you can see how they differ.

## A matrix as an action

The product of a matrix and a vector is a combination of the matrix's columns, with the vector's entries as weights:

```math
\begin{bmatrix}4&1\\2&3\end{bmatrix}\begin{bmatrix}x_1\\x_2\end{bmatrix}
=x_1\begin{bmatrix}4\\2\end{bmatrix}+x_2\begin{bmatrix}1\\3\end{bmatrix}.
```

So the columns are simply where the two coordinate vectors $(1,0)$ and $(0,1)$ end up. Knowing them, you know what happens to everything else.

![The unit square is carried to a parallelogram whose sides are the columns of the matrix](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/5_matrices/resources/plots/matrix_columns.svg)

The unit square becomes a parallelogram with the columns as its sides. The *determinant* is the factor by which area changes, with a minus sign if the shape is flipped over. Here it is $4\cdot3-1\cdot2=10$. A determinant of zero means that the square has been flattened onto a line. Different inputs then share the same output, and the action cannot be undone.

Doing one action after another corresponds to multiplying the matrices. If $A$ is $m\times n$ and $B$ is $n\times p$, then $C=AB$ is $m\times p$ with

$$
c_{ij}=\sum_{k=1}^{n}a_{ik}b_{kj}.
$$

The inner sizes must match, because the output of $B$ is the input of $A$. Order matters, just as it does for putting on socks and shoes:

```math
\begin{bmatrix}4&1\\2&3\end{bmatrix}\begin{bmatrix}0&1\\1&0\end{bmatrix}=\begin{bmatrix}1&4\\3&2\end{bmatrix},
\qquad
\begin{bmatrix}0&1\\1&0\end{bmatrix}\begin{bmatrix}4&1\\2&3\end{bmatrix}=\begin{bmatrix}2&3\\4&1\end{bmatrix}.
```

The first product swaps the columns and the second swaps the rows. Addition and multiplication by a number, in contrast, work entry by entry and hold no surprises.

The *inverse* $A^{-1}$ undoes the action, so $A^{-1}A=I$. It exists for a square matrix with nonzero determinant. It is a useful idea and a poor computational habit: to solve $Ax=b$, solving the system directly is cheaper and more accurate than forming $A^{-1}$ first.

## The size of the determinant is not a warning light

A nonzero determinant guarantees an inverse in exact arithmetic. It says nothing about whether the computed answer can be trusted. The matrix $0.1\thinspace I$ of size $20\times20$ has determinant $10^{-20}$, yet solving a system with it is trivial.

What matters is how unevenly the matrix stretches. The *condition number*

$$
\kappa(A)=\frac{\sigma_{\max}}{\sigma_{\min}}=\frac{\text{largest stretch}}{\text{smallest stretch}}
$$

bounds how much a relative error in $b$ can grow on its way to $x$. For $0.1\thinspace I$ it is $1$, the best possible. For

```math
\begin{bmatrix}1&1\\1&1.0001\end{bmatrix}
```

it is about $40000$, so up to four or five digits can be lost. No algorithm can restore accuracy that the data never had.

## Factorizations

Nearly every matrix algorithm works by writing the matrix as a product of simpler ones. Triangular factors make systems easy to solve one unknown at a time. Orthogonal factors preserve lengths, so they do not magnify errors. Diagonal factors separate a problem into independent pieces.

| Goal | Factorization | Why it fits |
| --- | --- | --- |
| Solve a square system | $PA=LU$ | triangular solves; factors can be reused for new right-hand sides |
| Same, symmetric positive definite | $A=LL^\top$ (Cholesky) | half the work of LU |
| Least squares, full rank | $A=QR$ | avoids forming $A^\top A$ |
| Rank, compression, near-ambiguous least squares | $A=U\Sigma V^\top$ (SVD) | exposes every stretch factor |
| Repeated application, vibration modes | $A=PDP^{-1}$ (eigendecomposition) | each mode evolves on its own |
| Eigenvalues of any square matrix | $A=ZTZ^\ast$ (Schur) | always exists, with a unitary $Z$ |

In the first row $L$ is lower triangular, $U$ is upper triangular, and $P$ records row swaps. Without swaps, $A=LU$ breaks down whenever a zero turns up in a pivot position. In the matrix with rows $(0,1)$ and $(1,0)$ this happens at once. The factorizations for linear systems are covered in the chapter on [systems of equations](https://github.com/djeada/Numerical-Methods/blob/master/notes/2_systems_of_equations/systems_of_equations.md). This chapter is about the last three rows.

## One problem, all the methods

Imagine ten equal masses in a row between two walls, with identical springs joining neighbours. Pull the masses out of place and let go. The motion is a mixture of ten basic vibrations, each with its own shape and frequency.

If $u_i$ is the displacement of mass $i$, the springs pull it back with a force proportional to $2u_i-u_{i-1}-u_{i+1}$. In matrix form this is $Ku$, where $K$ is the $10\times10$ matrix with $2$ on the diagonal and $-1$ beside it. A basic vibration keeps its shape while its size oscillates, which means $Ku=\lambda u$. The shapes are the eigenvectors of $K$, and in units where mass and spring stiffness equal one, the frequency is $\sqrt\lambda$.

This matrix has a known answer against which we can check everything:

```math
\lambda_j=4\sin^2\!\left(\frac{j\pi}{22}\right),\qquad j=1,\dots,10.
```

The smallest eigenvalue is $0.081014$ and the largest is $3.918986$.

![Shapes of the slowest and fastest vibration, and error curves for power and inverse iteration](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/5_matrices/resources/plots/matrix_methods_chain.svg)

On the left, in the slowest vibration all the masses swing together. In the fastest, neighbours move in opposite directions and strain every spring. On the right are four attempts at finding a single eigenvalue. The table adds the methods that find them all.

| Method | What it finds here | Work | Largest eigenvalue error |
| --- | --- | --- | --: |
| Power method | $\lambda_{\max}$ | 111 multiplications | below $10^{-6}$ |
| Inverse iteration, shift $0$ | $\lambda_{\min}$ | 5 solves | below $10^{-6}$ |
| Inverse iteration, shift $0.1$ | $\lambda_{\min}$ | 3 solves | below $10^{-6}$ |
| Characteristic polynomial | all | roots of a degree-10 polynomial | $4\times10^{-11}$ |
| QR without shifts | all | 158 QR steps | about $10^{-14}$ |
| QR with shifts | all | 19 QR steps | about $10^{-15}$ |
| `numpy.linalg.eigh` | all, with eigenvectors | library routine | about $10^{-15}$ |

The iterations in the first three rows started from $(1,2,\dots,10)$ and were stopped when the eigenvalue was correct to $10^{-6}$.

**The gap sets the speed.** The two largest eigenvalues, $3.9190$ and $3.6825$, have a ratio of $0.94$, so the power method crawls. The two smallest have a ratio of $0.26$, so inverse iteration flies, and a shift near the target makes it faster still. For the chain, the slowest vibration is usually the interesting one, which is fortunate.

**The starting vector can fool you.** The red curve is the power method started from $(1,1,\dots,1)$, an innocent-looking choice. It levels off at an error of $0.236$ and converges to $3.6825$, the *second* largest eigenvalue. The start is symmetric about the middle of the chain, the fastest vibration is antisymmetric, and multiplication by $K$ never mixes the two. The residual is small, so nothing looks wrong. This is why the repository starts from random numbers unless told otherwise, and finds $3.9190$.

**Shifts are what make QR practical.** They cut the number of steps from 158 to 19, about two per eigenvalue.

**The polynomial is already behind.** At size ten it has lost about five digits compared with the others. At size twenty it can be useless.

The SVD of $K$ gives the same ten numbers as the eigenvalue methods. That is special to symmetric matrices with positive eigenvalues. In general, singular values and eigenvalues are different things.

## Which method should I use?

Start from the question you are asking.

- *I want to understand what an eigenvalue is, or solve a small problem by hand.* Read [Eigenvalues and eigenvectors](https://github.com/djeada/Numerical-Methods/blob/master/notes/5_matrices/eigenvalues_and_eigenvectors.md).
- *I will apply the same matrix many times, or want independent modes.* Use the [eigenvalue decomposition](https://github.com/djeada/Numerical-Methods/blob/master/notes/5_matrices/eigen_value_decomposition.md), and check that the eigenvectors are not nearly parallel.
- *I need one eigenvalue of a very large matrix.* Use the [power method](https://github.com/djeada/Numerical-Methods/blob/master/notes/5_matrices/power_method.md) for the largest. The same note covers inverse iteration, for the smallest or the one nearest a given value.
- *I need all the eigenvalues of a dense matrix.* Use the [QR method](https://github.com/djeada/Numerical-Methods/blob/master/notes/5_matrices/qr_method.md), in practice through a library.
- *My matrix is rectangular, or I care about rank, compression or sensitivity.* Use the [singular value decomposition](https://github.com/djeada/Numerical-Methods/blob/master/notes/5_matrices/singular_value_decomposition.md).

Two habits help with all of them. Exploit structure: a symmetric matrix has real eigenvalues, perpendicular eigenvectors and faster, more reliable routines (`eigh` instead of `eig`), and a sparse matrix should be multiplied, not transformed. And check the result: computing $\lVert Av-\lambda v\rVert$, or comparing the product of the factors with $A$, costs almost nothing next to the decomposition itself.
