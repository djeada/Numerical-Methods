# Root-Finding in Numerical Methods

At what depth does a floating ball come to rest? Which interest rate makes an investment break even? When does a planet reach a given point of its orbit? Each question leads to an equation $f(x)=0$, and hardly ever to one that can be solved by rearranging symbols. A number $r$ with $f(r)=0$ is called a **root** of $f$, and this chapter is about computing roots by successive improvement.

This page is the map. It puts the four root-finding methods side by side on one problem, shows a second problem on which their ranking is turned upside down, and explains how the two minimization methods in the chapter fit in. The derivations are in the individual notes.

## Four ways to choose the next guess

Our common problem is

$$
x=\cos x,\qquad\text{or}\qquad f(x)=x-\cos x=0 .
$$

No formula gives the solution, but $f(0)=-1$ and $f(1)=0.4597$, so there is a root between $0$ and $1$. To ten digits it is $r=0.7390851332$.

![First step of bisection, Newton, secant and relaxation on x minus cos x](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/1_root_and_extrema_finding/resources/plots/root_finding_ideas.svg)

Every method turns what it knows into one new guess, the orange dot. They differ in what they use:

- [Bisection](https://github.com/djeada/Numerical-Methods/blob/master/notes/1_root_and_extrema_finding/bisection_method.md) uses only the signs at two ends of an interval, and tries the middle.
- [Newton's method](https://github.com/djeada/Numerical-Methods/blob/master/notes/1_root_and_extrema_finding/newtons_method.md) uses the value and the slope at one point, and follows the tangent line.
- The [secant method](https://github.com/djeada/Numerical-Methods/blob/master/notes/1_root_and_extrema_finding/secant_method.md) uses the values at the last two points, and follows the line through them.
- [Relaxation](https://github.com/djeada/Numerical-Methods/blob/master/notes/1_root_and_extrema_finding/relaxation_method.md) uses the equation in the form $x=g(x)$, here with $g=\cos$, and feeds each output back in.

Here are the errors $\lvert x_k-r\rvert$ of the first five guesses that each method computes. Newton and relaxation start from $0$, the other two from $0$ and $1$.

| guess | bisection | relaxation | secant | Newton |
| --: | --: | --: | --: | --: |
| 1 | $2.4\times10^{-1}$ | $2.6\times10^{-1}$ | $5.4\times10^{-2}$ | $2.6\times10^{-1}$ |
| 2 | $1.1\times10^{-2}$ | $2.0\times10^{-1}$ | $2.8\times10^{-3}$ | $1.1\times10^{-2}$ |
| 3 | $1.1\times10^{-1}$ | $1.2\times10^{-1}$ | $3.4\times10^{-5}$ | $2.8\times10^{-5}$ |
| 4 | $5.2\times10^{-2}$ | $8.5\times10^{-2}$ | $2.1\times10^{-8}$ | $1.7\times10^{-10}$ |
| 5 | $2.0\times10^{-2}$ | $5.4\times10^{-2}$ | $1.6\times10^{-13}$ | below $10^{-15}$ |

Two kinds of progress are visible. In the first two columns the error is multiplied by a roughly constant factor per step, on average $\frac12$ for bisection and $0.67$ for relaxation. That is **linear convergence**, and it delivers a fixed number of new digits per step. In the last two columns the factor itself keeps shrinking. For Newton the new error is proportional to the *square* of the old one, which is **quadratic convergence**, and the number of correct digits roughly doubles each time. The secant method lies in between, with order $1.618$.

![Error against evaluations for the four methods; secant and Newton plunge while bisection and relaxation descend in straight lines](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/1_root_and_extrema_finding/resources/plots/root_finding_race.svg)

The plot counts evaluations rather than steps, because evaluations are what you pay for. Newton spends two per step, one for $f$ and one for $f'$, and on this count the secant method overtakes it. Bisection and relaxation follow straight lines with a gentle slope. For ten decimals plain relaxation needs 56 evaluations.

That figure can be changed. Relaxation has an adjustable factor $\omega$, and with $\omega=0.6$ it reaches ten decimals here in 6 evaluations, because that value nearly cancels the leading error. The rate of a method belongs to the method and the problem together.

## The same methods on a harder problem

The first problem was kind: a nearly straight curve and starting points close to the root. Now solve $x^{10}-1=0$ on $[0,1.3]$, where the root is $1$. The function is almost perfectly flat on the left and shoots upward on the right. All methods are asked for a tolerance of $10^{-10}$.

| method | start | outcome |
| :-- | :-- | :-- |
| bisection | $[0,\thinspace1.3]$ | correct after 36 evaluations |
| Newton | $0.5$ | jumps to $51.65$, then creeps back; correct after 44 steps, 88 evaluations |
| secant | $0,\ 1.3$ | gets stuck at $0.1818$, which is not a root, and raises an error |
| Brent | $[0,\thinspace1.3]$ | correct after 10 evaluations |

Bisection did not notice that the problem was harder. It needs the same number of steps for any function with the same bracket. Newton, thrown far to the right by a nearly flat tangent, had to work its way back with each step removing only about a tenth of the distance. The secant method drew an almost horizontal line, went astray, and came to a halt at a point where $f\approx-1$. Only an extra check tells that point from a root, because the last step was as short as in a successful run.

So there are two families. **Bracketing methods** hold on to an interval in which $f$ changes sign and cannot lose the root. **Open methods** give up that safety for speed, and need a good start.

## Having both

The last row of the table shows that the choice is not forced.

**False position** is the obvious first attempt. Use the secant line, but keep the two points that enclose the root rather than the two latest. On $x-\cos x$ it does well. On $x^{10}-1$ it disappoints: the right end stays at $1.3$ forever while the left end creeps along, and after 40 steps the guess is still only $0.99976$. Since one end never moves, the width of the bracket says nothing about the error either.

**Brent's method** does it properly. It keeps a bracket at all times and tries a fast step first, by the secant formula or by an interpolating parabola through three points. If the step would leave the bracket or shrinks it too slowly, the method falls back on bisection. It is as safe as bisection and on smooth functions nearly as quick as the secant method. On the easy problem it needs 8 evaluations, on the hard one 10. In SciPy it is `scipy.optimize.brentq`, and for a single equation with a known bracket it is the sensible default. This repository does not implement it.

## Before you iterate

**Look at the function.** A plot or a coarse scan tells you how many roots to expect and supplies brackets. A sign change proves a root only if $f$ is continuous. The function $1/x$ changes sign at $0$ without having a root there. And a root where the curve merely touches the axis, such as that of $(x-1)^2$, produces no sign change and slips through a scan.

**Mind the domain.** Newton's method for $\ln x=0$ from $x_0=3$ steps to $3-3\ln3=-0.296$, where the logarithm is undefined. A bracket inside the domain prevents this.

**Decide what "accurate" means.** The *error* $\lvert\hat r-r\rvert$ measures the distance to the root, and the *residual* $\lvert f(\hat r)\rvert$ measures how nearly the equation is satisfied. Near a simple root they are linked by the slope,

$$
\hat r-r\approx\frac{f(\hat r)}{f'(r)} .
$$

If the slope is small, a tiny residual can hide a large error. For $f(x)=10^{-12}(x-1)$ the point $x=2$ has residual $10^{-12}$ and error $1$. A small last step is not proof either, as the secant method just demonstrated. A practical stopping rule mixes an absolute and a relative tolerance,

$$
\lvert x_{k+1}-x_k\rvert\le\varepsilon_{\text{abs}}+\varepsilon_{\text{rel}}\lvert x_{k+1}\rvert ,
$$

and then checks the residual as well. The functions in this repository take a single absolute tolerance on $x$ and add a relative part of a few rounding units, so choose `tol` to suit the size of the root you expect.

## From roots to minima

At a minimum of a smooth function $F$ the slope is zero, so minimization is root finding for $F'$. Our example is a minimization problem in disguise: $x-\cos x$ is the derivative of

$$
F(x)=\frac{x^2}{2}-\sin x ,
$$

whose lowest point is therefore at the same $r$. The two remaining notes attack such problems directly.

- [Golden ratio search](https://github.com/djeada/Numerical-Methods/blob/master/notes/1_root_and_extrema_finding/golden_ratio_search.md) is to minimization what bisection is to root finding. It compares values of $F$, needs no derivative, and shrinks an interval by the factor $0.618$ per evaluation.
- [Gradient descent](https://github.com/djeada/Numerical-Methods/blob/master/notes/1_root_and_extrema_finding/gradient_descent.md) steps downhill along $-F'$, and works for any number of variables.

The relation to relaxation is exact. A gradient step on this $F$ with step size $\alpha$ is

$$
x-\alpha(x-\cos x)=(1-\alpha)x+\alpha\cos x ,
$$

which is a relaxation step with $\omega=\alpha$. The step size limit of one method is the convergence condition of the other.

Going through $F'$ has a benefit and a danger. A sign change can be located to nearly full precision, while the bottom of a bowl is so flat that comparing heights yields only about half the digits. But $F'$ is also zero at maxima and saddle points, so the result has to be checked.

## Choosing a method

| situation | method |
| :-- | :-- |
| one equation, a bracket is known | Brent, or bisection if simplicity counts |
| only the sign of $f$ is available, or $f$ is noisy | bisection |
| derivative cheap, good starting point | Newton |
| smooth $f$, no derivative, good starting points | secant |
| problem already reads $x=g(x)$, with $\lvert g'\rvert$ well below one | relaxation |
| several equations in several unknowns | Newton with a Jacobian |
| minimum of a function of one variable, no derivative | golden ratio search |
| minimum of a function of many variables | gradient descent |

If you are unsure, spend the first few evaluations on finding a bracket. Whichever method you use, substitute the answer back into the equation before you rely on it.
