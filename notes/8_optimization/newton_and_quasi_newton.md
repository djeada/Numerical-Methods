# Newton and Quasi-Newton Methods

The gradient tells you which way is downhill, but not how far the hill goes. Curvature fills that gap: where a function bends sharply the minimum is near, and where it is nearly flat the minimum may be far away. Newton's method measures the curvature exactly and jumps straight to where a quadratic function with that slope and curvature would have its minimum. Quasi-Newton methods do nearly the same without ever computing a second derivative, by watching how the gradient changes from one step to the next.

## The Newton step

Near the current point $x_k$, replace $f$ by its second-order Taylor polynomial, with $p$ the step we might take:

$$
m_k(p)=f(x_k)+g_k^\top p+\tfrac12p^\top B_kp,\qquad g_k=\nabla f(x_k),\quad B_k=\nabla^2f(x_k).
$$

This model is a quadratic, and quadratics are easy to minimize. Its gradient is $g_k+B_kp$. Setting that to zero gives a linear system for the step:

$$
B_kp_k=-g_k,\qquad x_{k+1}=x_k+p_k.
$$

In one dimension this reads $p=-f'(x)/f''(x)$, which is Newton's root-finding method applied to $f'$. In several dimensions, solve the system by factorization; forming $B_k^{-1}$ costs more and is less accurate.

## Worked example in one variable

Minimize $f(x)=x-\ln x$ for $x>0$. Since $f'=1-1/x$ and $f''=1/x^2$, the minimum is at $x=1$ and the Newton iteration is

$$
x_{k+1}=x_k-\frac{1-1/x_k}{1/x_k^2}=2x_k-x_k^2 .
$$

Start at $x_0=0.5$. The slope is $-1$ and the curvature is $4$, so the step is $+\tfrac14$ and $x_1=0.75$. Continuing:

| $k$ | $x_k$ | error $1-x_k$ |
| --: | --: | --: |
| $0$ | $0.5$ | $0.5$ |
| $1$ | $0.75$ | $0.25$ |
| $2$ | $0.9375$ | $0.0625$ |
| $3$ | $0.99609375$ | $0.0039$ |
| $4$ | $0.99998474$ | $1.5\times10^{-5}$ |
| $5$ | $0.9999999998$ | $2.3\times10^{-10}$ |

Each error is exactly the square of the one before. The algebra confirms it: $1-x_{k+1}=1-2x_k+x_k^2=(1-x_k)^2$. The number of correct digits doubles at every step, which is what *quadratic convergence* means.

![Quadratic models of x minus ln x at two successive Newton iterates](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/newton_quadratic_models.svg)

The dashed parabola has the same value, slope and curvature as the function at the black point. The next iterate is the bottom of the parabola. At $0.5$ the parabola and the function part company quickly, so its minimum is only a fair guess. At $0.75$ they nearly coincide all the way to the minimum, and the guess is much better.

The same formula shows the danger. From $x_0=2.5$ the step gives $x_1=5-6.25=-1.25$, where $\ln x$ does not exist. Newton trusts its model completely, even where the model is worthless.

## Why the error gets squared

The example is special in being exact, but the pattern is general. Let $x^\ast$ be the minimizer, $e=x-x^\ast$ the error, and $B(x)$ the Hessian. Because $\nabla f(x^\ast)=0$, the gradient at $x$ is the accumulated change along the segment from $x^\ast$ to $x$:

```math
\nabla f(x)=\int_0^1B(x^*+te)\,e\,dt .
```

Subtract the Newton step from the error and collect the terms:

```math
e_{\text{new}}=e-B(x)^{-1}\nabla f(x)=B(x)^{-1}\int_0^1\left[B(x)-B(x^*+te)\right]e\,dt .
```

If the Hessian were constant, the bracket would vanish and one step would be exact. In general the bracket is small because the two points are close. Suppose the Hessian changes at a rate of at most $M$, so that $\Vert B(x)-B(x^\ast+te)\Vert\le M(1-t)\Vert e\Vert$, and suppose $\Vert B(x)^{-1}\Vert\le K$ nearby. Then

```math
\|e_{\text{new}}\|\le KM\|e\|^2\int_0^1(1-t)\,dt=\frac{KM}{2}\|e\|^2 .
```

One factor $\Vert e\Vert$ comes from the gradient and the other from the change in curvature. The conclusion holds only close to a minimizer whose Hessian is invertible. If the Hessian is singular there, the speed is lost: on $f(x)=x^4$ the step is $-x/3$ and the error shrinks merely by a factor $2/3$ per iteration.

## When Newton goes the wrong way

Setting the gradient of the model to zero finds the bottom of a bowl, but also the top of a dome or the centre of a saddle. If $B_k$ is not positive definite, the Newton step may head for one of those.

Take $f(x,y)=\tfrac14x^4-\tfrac12x^2+\tfrac12y^2$, with minima at $(\pm1,0)$ and a saddle at the origin. At $(0.3,0.5)$ the gradient is $(-0.273,\thinspace0.5)$ and the Hessian is $\mathrm{diag}(-0.73,\thinspace1)$. The negative entry flips the first component of the step:

```math
p=\left(-\frac{-0.273}{-0.73},\,-\frac{0.5}{1}\right)=(-0.374,\,-0.5).
```

The function decreases as $x$ grows toward $1$, yet Newton moves left, to $x=-0.074$, and then converges rapidly to the saddle.

![Newton converges to a saddle while BFGS from the same start finds a minimum](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/newton_saddle.svg)

Three standard repairs exist. A [line search](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/line_search.md) limits the step but needs a descent direction to work with. Adding a multiple of the identity, $B_k+\tau I$ with $\tau$ large enough, makes the matrix positive definite and bends the step toward the negative gradient. A trust region minimizes the model only within a radius where it is believed. The repository's `newtons_method_optimize` uses none of these: its steps are the bare method, so from $(0.3,0.5)$ it walks to the saddle just as shown. What it adds is a check at the end. If the Hessian has a negative eigenvalue where the gradient vanishes, the routine raises an error that names the point instead of returning it as a minimum.

## Learning curvature from gradients

Second derivatives can be tedious to derive and expensive to evaluate. But every step we take reveals something about them. Moving by $s_k=x_{k+1}-x_k$ changes the gradient by $y_k=g_{k+1}-g_k$, and for small steps $y_k\approx\nabla^2f\thinspace s_k$. So we require the next approximate Hessian to reproduce what was just observed:

$$
B_{k+1}s_k=y_k .
$$

This is the **secant equation**, the many-variable version of replacing $f''$ by a difference quotient of $f'$. It is more convenient to maintain an approximation $H$ of the *inverse* Hessian, since the step is then a plain multiplication $p=-Hg$. The secant equation becomes

$$
H_{k+1}y_k=s_k .
$$

These are $n$ equations for a symmetric matrix with $n(n+1)/2$ entries, so many matrices qualify. The BFGS method keeps as much of the old $H_k$ as possible:

```math
H_{k+1}=V^\top H_kV+\rho\,s_ks_k^\top,\qquad V=I-\rho\,y_ks_k^\top,\qquad \rho=\frac{1}{y_k^\top s_k}.
```

Each part has a job. Since $\rho\thinspace s_k^\top y_k=1$, we get $Vy_k=y_k-y_k=0$: the first term erases what $H_k$ believed about the direction $y_k$. The second term writes in the new fact, because $\rho\thinspace s_ks_k^\top y_k=s_k$. Together $H_{k+1}y_k=s_k$, exactly as required.

The update also stays positive definite. For any vector $z\ne0$,

$$
z^\top H_{k+1}z=(Vz)^\top H_k(Vz)+\rho(s_k^\top z)^2 .
$$

If $y_k^\top s_k>0$, neither term is negative. Both can vanish only if $Vz=0$ and $s_k^\top z=0$, and then $z=Vz+\rho\thinspace y_k(s_k^\top z)=0$. So $p=-Hg$ is always a descent direction, provided the line search delivers $y_k^\top s_k>0$. The Wolfe conditions do.

## One BFGS update by hand

Let $f(x,y)=\tfrac12(x^2+10y^2)$, whose true inverse Hessian is $\mathrm{diag}(1,\thinspace0.1)$. BFGS starts knowing nothing, with $H_0=I$, so its first step is steepest descent. From $x_0=(10,1)$ the gradient is $(10,10)$ and the line search accepts $\alpha=\tfrac14$, which leads to $x_1=(7.5,-1.5)$ with gradient $(7.5,-15)$. Hence

```math
s=\begin{bmatrix}-2.5\\-2.5\end{bmatrix},\quad
y=\begin{bmatrix}-2.5\\-25\end{bmatrix},\quad
y^\top s=6.25+62.5=68.75,\quad \rho=0.014545 .
```

Already $y$ says that the gradient reacts ten times more strongly to a move in the second coordinate. The projection matrix is

```math
V=I-\rho\,ys^\top=\begin{bmatrix}0.9091&-0.0909\\-0.9091&0.0909\end{bmatrix},
```

and the update, with $H_0=I$, gives

```math
H_1=V^\top V+\rho\,ss^\top=\begin{bmatrix}1.7438&-0.0744\\-0.0744&0.1074\end{bmatrix}.
```

Check the secant equation in the first row: $1.7438(-2.5)-0.0744(-25)=-4.360+1.860=-2.50$, as it should be. The entry for the second coordinate has jumped from $1$ to $0.1074$, close to the true $0.1$, after a single observation.

![Curvature ellipses learned by BFGS approach the true Hessian ellipse](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/8_optimization/resources/plots/bfgs_learned_curvature.svg)

Each ellipse is a level curve of the quadratic model: the set of steps $p$ with $p^\top Bp=1$. BFGS starts from a circle, meaning equal curvature in every direction. One update flattens it to nearly the right height, though it is still too wide. After two updates it is hard to tell from the truth: $H_2$ has diagonal entries $1.0032$ and $0.1014$.

## Speed and cost

On the Rosenbrock function from $(-1.2,1)$, Newton needs 6 iterations and BFGS 34, while gradient descent with a fixed step needs 32,076. The [local optimization note](https://github.com/djeada/Numerical-Methods/blob/master/notes/8_optimization/local_optimization.md) follows these runs in detail. BFGS converges *superlinearly*: the ratio of successive errors tends to zero, though not as fast as squaring.

Fewer iterations are not the whole story, because each one costs differently for $n$ variables:

| method | needs | memory | linear algebra per step |
| --- | --- | --- | --- |
| Newton | gradient and Hessian | $O(n^2)$ | $O(n^3)$ solve |
| BFGS | gradient | $O(n^2)$ | $O(n^2)$ update |
| L-BFGS, $m$ stored pairs | gradient | $O(mn)$ | $O(mn)$ |

L-BFGS never stores a matrix. It keeps the last $m$ pairs $(s,y)$, typically 5 to 20, and rebuilds the product $Hg$ from them.

## In code

```python
s = alpha * d
y = g_new - g
x = x + s

ys = y @ s
if ys > 1e-14 * np.linalg.norm(y) * np.linalg.norm(s):
    rho = 1.0 / ys
    V1 = I - rho * np.outer(s, y)
    V2 = I - rho * np.outer(y, s)
    H = V1 @ H @ V2 + rho * np.outer(s, s)
```

The guard on `ys` skips the update when the curvature information is lost in rounding, since dividing by a tiny number would wreck $H$. The code also restarts from the identity if $-Hg$ ever stops being a descent direction. The two matrix products make this version $O(n^3)$ per iteration; multiplying out the formula reduces it to $O(n^2)$, which matters for large $n$.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/8_optimization/local_optimization/implementation/local_optimization.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/8_optimization/local_optimization/examples/example.ipynb)

## Which one to use

BFGS is the sensible default for a smooth problem with up to a few hundred variables when you have a gradient. Newton pays off when the Hessian is cheap, or sparse so that the linear solve is fast, or when you need the last digits. For thousands of variables or more, use L-BFGS, or a Newton method that solves its system iteratively from Hessian-vector products.

None of them suits a noisy or kinked objective. Differences of noisy gradients produce meaningless curvature, and at a corner there is no curvature to learn.
