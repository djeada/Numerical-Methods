# Eigenvalues and Eigenvectors

Multiply a vector by a matrix and you usually get a vector pointing somewhere else. A few special directions escape this: the matrix stretches, shrinks or flips a vector lying along them, but does not turn it. Such a direction is an *eigenvector*, and the stretch factor is its *eigenvalue*.

These directions matter because along them a matrix behaves like an ordinary number. Applying it a hundred times just multiplies by the stretch factor a hundred times. That is why eigenvalues tell us whether a population grows or dies out, at which frequencies a bridge vibrates, and along which directions a cloud of data spreads the most.

## The picture first

We will use one matrix throughout this note:

```math
A=\begin{bmatrix}4&1\\2&3\end{bmatrix}.
```

![A unit circle and its image under A, with two directions that stay on their own lines and one that does not](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/5_matrices/resources/plots/eigenvectors_before_after.svg)

On the left are three vectors of length one. On the right are the same vectors after multiplication by $A$, which turns the circle into an ellipse. Each dotted line marks the direction in which a vector started. The gray vector $x$ leaves its line. The orange and green vectors stay on theirs; $v_1$ comes out 5 times longer and $v_2$ comes out twice as long.

Notice that the eigenvectors are not the axes of the ellipse, and are not perpendicular to each other. The axes of the ellipse answer a different question, which belongs to the [singular value decomposition](https://github.com/djeada/Numerical-Methods/blob/master/notes/5_matrices/singular_value_decomposition.md).

We can find these directions by brute force. Point $x$ in every direction from $0^\circ$ to $180^\circ$ and measure how far $A$ turns it:

![Turning angle against input direction, crossing zero at 45 and 116.6 degrees](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/5_matrices/resources/plots/eigenvectors_turning_angle.svg)

The curve crosses zero exactly twice. Every other direction is turned, by up to about $35^\circ$. Scanning works in the plane but is hopeless in ten dimensions, so we need algebra.

## From the picture to an equation

"The output lies along the input" is written

$$
Av=\lambda v,\qquad v\ne 0,
$$

where the number $\lambda$ is the eigenvalue. We exclude $v=0$ because it satisfies the equation for every $\lambda$ and so tells us nothing.

There are two unknowns here, $\lambda$ and $v$, multiplied together. The trick is to separate them. Move everything to one side, writing $\lambda v$ as $\lambda I v$ so that the matrices can be subtracted:

$$
(A-\lambda I)v=0.
$$

For a fixed $\lambda$ this is a linear system with zero on the right. If $A-\lambda I$ is invertible, the only solution is $v=0$. A nonzero $v$ therefore exists exactly when $A-\lambda I$ is singular, and a square matrix is singular exactly when its determinant is zero:

$$
\det(A-\lambda I)=0.
$$

The vector has disappeared, leaving one equation for $\lambda$ alone. Expanded, its left side is a polynomial of degree $n$ for an $n\times n$ matrix, called the *characteristic polynomial*. So the plan has two steps: find the roots $\lambda$, then solve $(A-\lambda I)v=0$ for each of them.

## Worked example

**The eigenvalues.** For our matrix,

```math
\det\begin{bmatrix}4-\lambda&1\\2&3-\lambda\end{bmatrix}
=(4-\lambda)(3-\lambda)-2
=\lambda^2-7\lambda+10
=(\lambda-5)(\lambda-2).
```

The roots are $\lambda_1=5$ and $\lambda_2=2$.

**The eigenvector for $\lambda_1=5$.** Subtract 5 from the diagonal:

```math
\begin{bmatrix}-1&1\\2&-2\end{bmatrix}\begin{bmatrix}a\\b\end{bmatrix}=\begin{bmatrix}0\\0\end{bmatrix}.
```

Both rows say $a=b$. They must repeat each other, because we chose $\lambda$ to make the matrix singular. Take $v_1=(1,1)$.

**The eigenvector for $\lambda_2=2$.** Now both rows read $2a+b=0$, so $v_2=(1,-2)$.

**Check.** Multiplying back is easy and catches most slips:

```math
A\begin{bmatrix}1\\1\end{bmatrix}=\begin{bmatrix}5\\5\end{bmatrix}=5\begin{bmatrix}1\\1\end{bmatrix},\qquad
A\begin{bmatrix}1\\-2\end{bmatrix}=\begin{bmatrix}2\\-4\end{bmatrix}=2\begin{bmatrix}1\\-2\end{bmatrix}.
```

Two more checks come for free. The eigenvalues always add up to the trace (the sum of the diagonal), and multiply to the determinant. Here $5+2=4+3=7$ and $5\cdot2=4\cdot3-1\cdot2=10$.

An eigenvector is really a direction: $(1,1)$, $(3,3)$ and $(-1,-1)$ all describe the same one. Software usually returns length one, here $(0.7071,0.7071)$, but the sign remains arbitrary. Two programs that return opposite signs do not disagree.

## Three things that can happen

**All is well.** Our matrix has two different real eigenvalues, and two independent directions to go with them. A real symmetric matrix is better still: its eigenvalues are always real, and its eigenvectors can be chosen perpendicular.

**No real direction survives.** The matrix

```math
R=\begin{bmatrix}0&-1\\1&0\end{bmatrix}
```

rotates the plane by $90^\circ$, so it turns every real vector. Its characteristic polynomial $\lambda^2+1$ agrees: the roots are $\pm i$. Complex eigenvalues of a real matrix always come in such conjugate pairs, and they are the signature of rotation.

**There are too few directions.** The shear

```math
J=\begin{bmatrix}3&1\\0&3\end{bmatrix}
```

has the polynomial $(\lambda-3)^2$, so 3 counts twice. But $(J-3I)v=0$ only demands that the second component be zero, which leaves the single direction $(1,0)$. Such a matrix is called *defective*. What this breaks, and why matrices close to defective are delicate as well, is explained in the note on [eigendecomposition](https://github.com/djeada/Numerical-Methods/blob/master/notes/5_matrices/eigen_value_decomposition.md).

## Why software does not use the polynomial

The two-step plan is perfect for a $2\times2$ matrix by hand. It is a poor recipe for a computer, because the roots of a polynomial can be extraordinarily sensitive to its coefficients.

To see this, take symmetric matrices whose eigenvalues are exactly $1,2,\dots,n$. A symmetric matrix is the easiest kind of eigenvalue problem, so any trouble must come from the method.

![Error of polynomial roots growing with matrix size, and computed roots leaving the real axis for n = 25](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/5_matrices/resources/plots/eigenvalues_polynomial_trouble.svg)

On the left, a good eigenvalue routine (green) stays near $10^{-14}$ for every size. The polynomial route (orange) loses almost one digit each time $n$ grows by one, until nothing is left. For the diagonal matrix with entries $1,\dots,n$, the largest error is about $2\times10^{-9}$ at $n=10$, about $2\times10^{-5}$ at $n=15$, and about $0.1$ at $n=20$.

The right panel shows $n=25$. The true eigenvalues sit on the real axis, but many computed roots have wandered off as complex pairs. The coefficients are huge (the last one is $25!\approx1.6\times10^{25}$) and must be rounded to about sixteen digits. That tiny relative change is enough to move the roots this far.

Practical algorithms therefore never form the polynomial. They work on the matrix itself: the [power method](https://github.com/djeada/Numerical-Methods/blob/master/notes/5_matrices/power_method.md) when one eigenvalue is enough, and the [QR method](https://github.com/djeada/Numerical-Methods/blob/master/notes/5_matrices/qr_method.md) when all are needed. The latter costs on the order of $n^3$ operations for a dense matrix.

## Checking a computed answer

Suppose a program returns $\hat\lambda$ and $\hat v$ with $\lVert\hat v\rVert=1$. The natural test is the *residual*

$$
r=A\hat v-\hat\lambda\hat v,
$$

which would be zero for an exact eigenpair. For example, someone reports $\hat\lambda=4.9$ and $\hat v=(0.7071,0.7071)$ for our matrix. Then $A\hat v=(3.5355,3.5355)$, $\hat\lambda\hat v=(3.4648,3.4648)$, and $\lVert r\rVert=0.1$.

For a symmetric matrix, some true eigenvalue is guaranteed to lie within $\lVert r\rVert$ of $\hat\lambda$. For a general matrix a small residual still says that the pair is exact for a slightly different matrix, but the eigenvalue itself may be further away.

## In code

The repository follows the textbook plan on purpose, so that you can watch it work and fail:

```python
def find_eigenvalues(matrix):
    size = ...                  # a power of two near the largest entry
    return size * np.roots(characteristic_polynomial(matrix / size))
```

The interesting part is getting the coefficients of $\det(\lambda I-A)$ without knowing the eigenvalues. Expanding a full determinant takes $n!$ products, so `characteristic_polynomial` first changes coordinates to make the matrix almost triangular, with nonzeros only on, above and directly below the diagonal. (This *Hessenberg form* also starts the QR method. A change of coordinates leaves the determinant alone.) Then it builds the polynomial from the top left corner outwards. If $p_k$ belongs to the leading $k\times k$ block, expanding the determinant along its last column expresses $p_k$ through the polynomials of the smaller blocks. For a $3\times3$ matrix with entries $h_{ij}$ and $h_{31}=0$:

```math
\begin{aligned}
p_1&=\lambda-h_{11},\\
p_2&=(\lambda-h_{22})\,p_1-h_{12}h_{21},\\
p_3&=(\lambda-h_{33})\,p_2-h_{23}h_{32}\,p_1-h_{13}h_{21}h_{32}.
\end{aligned}
```

For our matrix, $p_1=\lambda-4$ and $p_2=(\lambda-3)(\lambda-4)-1\cdot2=\lambda^2-7\lambda+10$, as before. Dividing by `size` first keeps the products of many entries from overflowing or vanishing.

`find_eigenvectors` finds the solutions of $(A-\lambda I)v=0$ from a singular value decomposition of $A-\lambda I$. A computed $\lambda$ is never exact, so $A-\lambda I$ is only *nearly* singular, and the function must decide which singular values count as zero. It also groups roots that are so close that they probably represent one repeated eigenvalue. For a defective matrix it repeats the available eigenvectors, so the returned matrix is singular.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/5_matrices/eigenvalues_and_eigenvectors/implementation/eigenvalues_and_eigenvectors.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/5_matrices/eigenvalues_and_eigenvectors/examples/example.ipynb)

## Which tool to use

By hand, for $2\times2$ and friendly $3\times3$ matrices, use the characteristic polynomial. In a program, call `numpy.linalg.eigh` if the matrix is symmetric and `numpy.linalg.eig` otherwise. For a very large sparse matrix, compute only the few eigenvalues you need with an iterative method.

Eigenvalues exist only for square matrices, because "the same direction" makes no sense when input and output have different sizes. For a rectangular matrix, use singular values.
