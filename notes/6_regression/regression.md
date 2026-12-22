# Regression

Measure the same thing twice and you get two different numbers. Data from the real world are a pattern plus noise, and a curve forced through every point would describe the noise as faithfully as the pattern. Regression looks for the pattern alone. It chooses a model with a few adjustable parameters and sets them so that the model comes close to the data, without having to touch any of it.

This raises a question that [interpolation](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/interpolation.md) never has to answer: how close is close enough? The central theme of this note is that a fit can be *too good*. We follow one small data set from the first straight line to an over-ambitious polynomial and see how to notice when to stop.

## The model and its parameters

We assume that each observation is a true value plus an error,

$$
y_i=f(x_i)+\text{noise}_i,
$$

and approximate the unknown $f$ by a model $\hat f(x)$ with parameters $\beta_0,\beta_1,\ldots$. The difference between an observation and its prediction, $r_i=y_i-\hat f(x_i)$, is the *residual*. Ordinary least squares picks the parameters that make $\sum_ir_i^2$ as small as possible.

If the parameters enter linearly, this is *linear regression*, and the best parameters come from one small linear system. The [least squares note](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/least_squares.md) derives it. "Linear" refers to the parameters and not to the curve. A polynomial

$$
\hat f(x)=\beta_0+\beta_1x+\beta_2x^2+\cdots+\beta_dx^d
$$

is linear regression with the columns $1,x,x^2,\ldots,x^d$. A model such as $\beta_0e^{-\beta_1x}$ is not, and needs an iterative method.

## One data set, three models

Our data are 30 points drawn from $\sin2\pi x$ on $[0,1]$, with random errors of standard deviation $0.25$ added. In real life we would not know the sine.

![Polynomials of degree 1, 3 and 12 fitted to the same noisy sine data](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/6_regression/resources/plots/regression_three_models.svg)

The straight line cannot bend, so it misses the wave altogether. This is *underfitting*. The cubic follows the wave closely. The polynomial of degree 12 comes nearer to the data points than either, but look at what it does between and beside them. At the left edge, where the first measurement is at $x=0.081$, it dives to $-50$ at $x=0$. It has used its freedom to chase the noise. This is *overfitting*.

To put numbers on this, use the root-mean-square error $\mathrm{RMSE}=\sqrt{\frac1N\sum r_i^2}$, which has the same units as $y$:

| degree | on the 30 training points | on 1000 new points |
| --: | --: | --: |
| $1$ | $0.450$ | $0.515$ |
| $3$ | $0.211$ | $0.257$ |
| $5$ | $0.204$ | $0.258$ |
| $12$ | $0.188$ | $5.851$ |

Judged by the training data, degree 12 is the winner. On new data from the same source it is by far the worst. No model could get much below $0.25$ on new points, because that is the size of the noise itself, and the cubic comes very close.

## Why training error is a bad judge

Raising the degree can never increase the training error, since a polynomial of degree 12 includes every cubic as a special case. So the training error falls whether the extra terms describe something real or not.

The left panel below shows training error as the gray line, sinking gently all the way. The red line, the error on new points, turns upward.

![Training, cross-validation and new-data error against degree, and the bias and variance behind them](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/6_regression/resources/plots/regression_error_vs_degree.svg)

### Bias and variance

The right panel explains the turn. Imagine repeating the whole experiment many times with fresh noise. At a fixed $x$ the fitted value $\hat f(x)$ changes from one repetition to the next. Let $m$ be its average. A new observation there is $f(x)+e$, where $e$ is noise with variance $\sigma^2$ that is independent of the fit. Split the prediction error into three parts,

$$
f(x)+e-\hat f(x)=e+\bigl(f(x)-m\bigr)+\bigl(m-\hat f(x)\bigr),
$$

then square and average. The first and last parts average to zero and are independent, so the cross terms drop out:

```math
\text{expected squared error}=\sigma^2+\underbrace{\bigl(f(x)-m\bigr)^2}_{\text{squared bias}}+\underbrace{\mathrm{Var}\,\hat f(x)}_{\text{variance}} .
```

*Bias* is what the model gets wrong even on average because it is too rigid. *Variance* is how much the fit jitters with the noise. For least squares with $p$ parameters, the variance averaged over the $N$ data points has a simple value:

$$
\frac{\sigma^2p}{N}.
$$

The reason is that the fitted vector is a projection of the data onto a $p$-dimensional space. Noise is spread evenly over all $N$ dimensions, and the projection keeps $p$ of them. Every extra parameter costs $\sigma^2/N$ in variance, useful or not.

The figure shows 2000 simulated repetitions with 30 equally spaced points. For the cubic the formula gives $0.0625\cdot4/30=0.0083$, and the simulation gives $0.0082$. The squared bias drops from $0.22$ for a line to $0.0056$ for a cubic and to almost nothing at degree 5, after which there is nothing left to gain and only variance to pay.

These averages are taken at the data points. Between and beyond them a high-degree fit can be far worse, as the dive to $-50$ showed.

## Judging a model without the truth

In practice there are no 1000 fresh points. *Cross-validation* makes do with the data at hand. Split them into, say, ten groups. Leave one group out, fit on the other nine, and predict the group that was left out. Repeat for each group, so that every point is predicted by a model that has never seen it.

For our data ten-fold cross-validation gives $0.473$ for degree 1, $0.239$ for degree 3, $0.255$ for degree 5 and $10.9$ for degree 12. The smallest value is at degree 3. The violet line in the figure follows the red one closely enough to make the right choice, without using anything but the 30 points.

Two cautions. If the points are related, for example consecutive in time or taken from the same patient, a random split lets information leak between groups. Leave out whole blocks instead. And if you try many models and report the best cross-validation score, that score is a little too optimistic, so keep a final test set that you use only once.

## Look at the residuals

A single number can hide a wrong model. Fit a straight line to the exact values of $y=x^2$ at $x=0,1,\ldots,10$. The result is $\hat y=-15+10x$.

![A line fitted to a parabola, with a high R squared and a clear pattern in the residuals](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/6_regression/resources/plots/regression_residual_pattern.svg)

The usual summary is the *coefficient of determination*

$$
R^2=1-\frac{\sum_i(y_i-\hat y_i)^2}{\sum_i(y_i-\bar y)^2},
$$

the fraction of the variation around the mean $\bar y$ that the model accounts for. Here it is $0.93$, which sounds convincing. The residuals tell the truth: $15,6,-1,-6,-9,-10,-9,-6,-1,6,15$. Random errors do not line up in a perfect arch. The model is missing an $x^2$ term.

Note also that these residuals add up to zero. They always do when the model contains a constant, so a zero average says nothing about the quality of the fit. Plot the residuals against $x$, against the predictions, and against time if there is one. A pattern means that something is missing from the model.

Like training error, $R^2$ cannot fall when columns are added, so it must not be used to choose between models of different size. On new data it can even be negative, when the predictions are worse than simply guessing the mean.

The mean absolute error $\frac1N\sum\lvert r_i\rvert$ is a useful companion to RMSE. It is less dominated by a few large misses, so a large gap between the two hints at outliers.

## Keeping a flexible model in check

Instead of reducing the number of parameters we can keep them all and discourage large values. *Ridge regression* minimizes

$$
\lVert\mathbf y-X\boldsymbol\beta\rVert^2+\lambda\lVert\boldsymbol\beta\rVert^2,
$$

and setting the gradient to zero gives $(X^\top X+\lambda I)\hat{\boldsymbol\beta}=X^\top\mathbf y$. The constant term is usually left out of the penalty. The added diagonal makes the system solvable even when columns of $X$ are dependent.

Apply it to the hopeless polynomial of degree 12, written in Legendre polynomials on $[-1,1]$ so that the coefficients have comparable sizes. With $\lambda=0$ the error on new points is $5.851$. With $\lambda=0.3$ it is $0.263$, almost as good as the cubic, while the training error rises only from $0.188$ to $0.198$. With $\lambda=10$ it climbs back to $0.521$, because now the model is too stiff again. The parameter $\lambda$ takes over the role of the degree, and cross-validation can choose it in the same way.

Replacing the squares in the penalty by absolute values gives the *lasso*, which sets some coefficients exactly to zero and so selects variables. In either case bring the columns to a common scale first, because the penalty treats all coefficients alike. When comparing programs, check whether they divide the sum of squares by $N$, since that changes the meaning of $\lambda$.

## In the repository

[polynomial_regression](https://github.com/djeada/Numerical-Methods/blob/master/src/6_regression/polynomial_regression/implementation/polynomial_regression.py) fits a polynomial through the normal equations, after scaling the columns to unit length, and returns the coefficients starting with the constant. When the powers of $x$ are too much alike, it raises a `ValueError` that suggests shifting and scaling $x$. A cubic in the calendar year from $2000$ to $2020$ is such a case. [regression_methods_comparison](https://github.com/djeada/Numerical-Methods/blob/master/src/6_regression/regression_methods_comparison/implementation/regression_methods_comparison.py) scores competing models:

```python
candidates = {f"degree {d}": polynomial_fit_predict(d) for d in (1, 3, 5, 12)}
scores = cross_validate_methods(x, y, candidates, n_folds=10)
rank_methods(scores, metric="rmse")
```

The same module has `compare_methods`, which reports *training* error. It is useful for seeing the problem described above, but not for choosing a model.

- [Notebook on polynomial regression](https://github.com/djeada/Numerical-Methods/blob/master/src/6_regression/polynomial_regression/examples/example.ipynb)
- [Notebook on comparing models](https://github.com/djeada/Numerical-Methods/blob/master/src/6_regression/regression_methods_comparison/examples/example.ipynb)

## Choosing an approach

Ordinary least squares, solved by QR, is the starting point when the model is linear in its parameters and the errors are of similar size. Other situations call for something else:

| situation | choice |
| --- | --- |
| some readings are known to be less accurate | weighted least squares |
| some readings may be plain wrong | a loss that grows more slowly than the square, such as Huber's |
| many predictors, or nearly dependent ones | ridge regression or the lasso, with $\lambda$ from cross-validation |
| the formula is nonlinear in its parameters | nonlinear least squares, for example `scipy.optimize.curve_fit` |
| you want a smooth curve and have no formula in mind | a smoothing spline, not a high-degree polynomial |
| the response is yes or no | logistic regression, which models a probability |

The [least squares note](https://github.com/djeada/Numerical-Methods/blob/master/notes/6_regression/least_squares.md) covers the first two rows. For nonlinear least squares give the solver sensible starting values, because there may be several local minima.

## What a fit cannot tell you

A fitted curve is supported only where there are data. The cubic that was so good on $[0,1]$ predicts $18.6$ at $x=1.5$, where the sine is $0$. Record the range of the data together with the coefficients.

A coefficient describes how $y$ and $x$ vary *together* in the data, not what would happen if you changed $x$. Ice cream sales predict drownings quite well, and closing the ice cream stand saves nobody. Causes need experiments or additional assumptions, not a better fit.
