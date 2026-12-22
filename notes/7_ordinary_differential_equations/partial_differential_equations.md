# Partial Differential Equations

An ordinary differential equation follows a few numbers through time. A **partial differential equation** (PDE) follows a whole field: the temperature at every point of a rod, the height of every point of a string, the pressure everywhere in a room. The unknown depends on several variables, and the equation links its rates of change in all of them.

The numerical idea of this note fits in one sentence: put the field on a grid, replace each derivative by a difference between neighbouring grid values, and compute. The surprise is that doing this with perfectly accurate differences can still produce nonsense. Most of the note is about understanding why, using the heat equation, and then seeing the same story in a different form for waves.

## Three kinds of behaviour

Three equations serve as models for most of the subject.

- The **heat equation** $u_t=\alpha u_{xx}$ describes spreading. Bumps flatten, and details disappear.
- The **wave equation** $u_{tt}=c^2u_{xx}$ describes travelling. Shapes move at speed $c$ without fading.
- The **Laplace equation** $u_{xx}+u_{yy}=0$ describes equilibrium. There is no time; every point balances its surroundings.

For a second-order linear equation $Au_{xx}+2Bu_{xy}+Cu_{yy}+\dots=g$, the sign of $B^2-AC$ sorts these types: zero is *parabolic* (heat), positive is *hyperbolic* (waves), and negative is *elliptic* (equilibrium). If the coefficients vary, the type can change from place to place. The label matters in practice because it tells you what data the problem needs and what kind of algorithm will work.

A PDE also needs more information than an ODE. For the rod $0\le x\le L$ we must give the initial temperature $u(x,0)$ and say what happens at the ends for all later times. Common **boundary conditions** are a prescribed value (*Dirichlet*), a prescribed slope or flux (*Neumann*), or a combination of the two (*Robin*). The wave equation is second order in time, so it needs an initial velocity $u_t(x,0)$ as well. Initial and boundary data should agree at the corners; if they do not, the solution has a sudden jump there, and accuracy suffers near it.

## What heat does

![Heat equation started from two rectangular hot regions: profiles at five times and a space-time map](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/7_ordinary_differential_equations/resources/plots/pde_heat_diffusion.svg)

The rod starts with two hot blocks and its ends are held at $0$. On the left, the corners round off almost at once, the narrow block melts away next, and finally a single smooth arch remains and slowly sinks. The map on the right shows the whole run, with time on a logarithmic axis: two separate stripes widen and merge.

A single sine wave explains this order. Try $u(x,t)=T(t)\sin(kx)$ in $u_t=\alpha u_{xx}$. Two derivatives in $x$ bring down $-k^2$, so $T'=-\alpha k^2T$ and

$$
u(x,t)=e^{-\alpha k^2t}\sin(kx).
$$

Halving the wavelength makes the decay four times faster. Sharp edges are made of short waves, so they go first.

## Turning the heat equation into arithmetic

Divide the rod into cells of width $\Delta x$ and time into steps $\Delta t$. Write $u_j^n$ for the computed temperature at $x_j=j\Delta x$ and $t_n=n\Delta t$.

**In space**, add the Taylor expansions of $u(x+\Delta x)$ and $u(x-\Delta x)$. The odd terms cancel, which leaves

$$
\frac{u(x-\Delta x)-2u(x)+u(x+\Delta x)}{\Delta x^2}=u_{xx}+\frac{\Delta x^2}{12}u_{xxxx}+\cdots
$$

**In time**, use a forward difference, that is, one step of Euler's method:

$$
\frac{u(t+\Delta t)-u(t)}{\Delta t}=u_t+\frac{\Delta t}{2}u_{tt}+\cdots
$$

Dropping the remainders and solving for the new value gives the **FTCS scheme** (forward in time, centred in space):

```math
u_j^{n+1}=u_j^n+r\,\bigl(u_{j-1}^n-2u_j^n+u_{j+1}^n\bigr),\qquad r=\frac{\alpha\,\Delta t}{\Delta x^2}.
```

All the physical and numerical parameters have collapsed into the single number $r$.

There is a second way to read this. Discretizing only space turns the PDE into one ODE per grid point, a large coupled system to which any ODE solver can be applied. This is the **method of lines**, and FTCS is Euler's method used on that system.

## One time step by hand

Take a rod with five grid points, both ends at $0^\circ$ and a hot spot of $100^\circ$ in the middle: $(0,0,100,0,0)$.

With $r=\frac14$, the middle point becomes $100+\frac14(0-200+0)=50$, and its neighbours become $0+\frac14(0-0+100)=25$. The next step gives $50+\frac14(25-100+25)=37.5$ in the middle and $25+\frac14(0-50+50)=25$ beside it.

Now do the same with $r=1$. The middle point becomes $100+1(0-200+0)=-100$.

| step | $r=\frac14$ | $r=1$ |
| --: | --- | --- |
| $0$ | $(0,\ 0,\ 100,\ 0,\ 0)$ | $(0,\ 0,\ 100,\ 0,\ 0)$ |
| $1$ | $(0,\ 25,\ 50,\ 25,\ 0)$ | $(0,\ 100,\ -100,\ 100,\ 0)$ |
| $2$ | $(0,\ 25,\ 37.5,\ 25,\ 0)$ | $(0,\ -200,\ 300,\ -200,\ 0)$ |
| $3$ | $(0,\ 21.875,\ 31.25,\ 21.875,\ 0)$ | $(0,\ 500,\ -700,\ 500,\ 0)$ |

The left column looks like cooling. The right column contains temperatures far below anything physically present, and they grow. Rewriting the scheme shows what separates the two:

```math
u_j^{n+1}=(1-2r)\,u_j^n+r\,u_{j-1}^n+r\,u_{j+1}^n .
```

The weights add up to one. If $r\le\frac12$, none of them is negative, so the new value is an *average* of old ones and can never leave their range. If $r>\frac12$, the point's own weight is negative: a hot point tells itself to become cold, and the scheme overreacts.

To compare with an exact answer, start from one arch, $\sin(\pi x)$ on $[0,1]$ with $\alpha=1$, $\Delta x=\frac14$ and $r=\frac14$, so $\Delta t=\frac1{64}$. The middle value goes from $1$ to $1+\frac14(0.7071-2+0.7071)=0.853553$. The exact value is $e^{-\pi^2/64}=0.857090$, so one coarse step is off by $0.0035$.

## Von Neumann analysis

The averaging argument proves that $r\le\frac12$ is safe. To see precisely what happens beyond it, ask how the scheme treats one wave at a time. Insert $u_j^n=G^ne^{ikj\Delta x}$, where $G$ is the factor by which the wave is multiplied in each step. The neighbours contribute $e^{\pm ik\Delta x}$, and

$$
G=1+r\bigl(e^{-ik\Delta x}-2+e^{ik\Delta x}\bigr)=1-2r(1-\cos k\Delta x)=1-4r\sin^2\frac{k\Delta x}2 .
$$

No wave may grow, so we need $|G|\le1$ for every $k$. The upper limit is automatic. The lower one is tightest for the shortest wave the grid can carry, $k\Delta x=\pi$, which alternates in sign from point to point. There $G=1-4r$, and $1-4r\ge-1$ means

$$
r=\frac{\alpha\Delta t}{\Delta x^2}\le\frac12 .
$$

![Amplification factor against wavenumber for the exact solution, FTCS with r = 0.5 and 0.6, and the implicit scheme](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/7_ordinary_differential_equations/resources/plots/pde_amplification_factor.svg)

On the left end of the plot, long waves are handled well by every scheme. The trouble is on the right, where the red curve drops below $-1$. The zigzag wave is one that the true equation would destroy almost instantly, and the scheme amplifies it.

![FTCS at r = 0.48 giving a smooth profile, and at r = 0.52 giving a growing zigzag after 40 and 100 steps](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/7_ordinary_differential_equations/resources/plots/pde_ftcs_instability.svg)

This is what crossing the line looks like. With $r=0.48$ the profile is smooth. With $r=0.52$, a time step only 8% longer, the zigzag factor is $1-4(0.52)=-1.08$. After 40 steps the zigzag dominates, and after 100 the "temperature" reaches about $7600$ from a start of $100$. The repository's solver refuses to run with $r>\frac12$; these panels use the bare loop without the check.

The condition is expensive. Halving $\Delta x$ requires $\Delta t$ to be four times smaller, so a run in one dimension costs eight times as much.

## How accurate is it?

Put both Taylor remainders together. For a solution of the heat equation, $u_{tt}=\alpha^2u_{xxxx}$, so the two error terms involve the same derivative, and the defect of the scheme is

```math
\frac{\Delta t}2u_{tt}-\frac{\alpha\Delta x^2}{12}u_{xxxx}
=\frac{\alpha\,\Delta x^2}{2}\Bigl(r-\frac16\Bigr)u_{xxxx}+\cdots
```

In general the scheme is first order in $\Delta t$ and second order in $\Delta x$. With $r$ held fixed, halving $\Delta x$ should divide the error by four. For the single arch at $t=0.1$, the largest errors are:

| cells | $r=\frac12$ | $r=\frac14$ | $r=\frac16$ |
| --: | --: | --: | --: |
| $10$ | $6.16\times10^{-3}$ | $1.52\times10^{-3}$ | $6.69\times10^{-6}$ |
| $20$ | $1.52\times10^{-3}$ | $3.79\times10^{-4}$ | $4.16\times10^{-7}$ |
| $40$ | $3.79\times10^{-4}$ | $9.46\times10^{-5}$ | $2.59\times10^{-8}$ |

The first two columns fall by four per row. The last falls by sixteen, because at $r=\frac16$ the leading errors in time and space cancel. The trick is neat but fragile: it needs a constant $\alpha$, no source and a smooth solution.

## Escaping the time-step limit

The restriction disappears if the space difference is evaluated at the *new* time:

$$
u_j^{n+1}-r\bigl(u_{j-1}^{n+1}-2u_j^{n+1}+u_{j+1}^{n+1}\bigr)=u_j^n .
$$

The new values now appear together in a linear system, which has to be solved at each step. This is the **implicit** scheme, backward Euler in time. The same wave analysis gives

$$
G=\frac{1}{1+4r\sin^2(k\Delta x/2)},
$$

which lies between $0$ and $1$ for every $r>0$. The scheme is unconditionally stable.

Stable does not mean accurate. On a grid of 40 cells, the arch should have height $0.3727$ at $t=0.1$. The implicit scheme gives $0.3747$ with $\Delta t=0.001$, $0.3903$ with $\Delta t=0.01$ and $0.4485$ with $\Delta t=0.05$. The last run, at $r=80$, is perfectly smooth and 20% wrong. What the implicit scheme offers is freedom: you choose $\Delta t$ for accuracy alone, instead of having it dictated by the grid.

## Waves and the CFL condition

For $u_{tt}=c^2u_{xx}$, use a centred difference in both variables:

```math
u_j^{n+1}=2u_j^n-u_j^{n-1}+\nu^2\bigl(u_{j-1}^n-2u_j^n+u_{j+1}^n\bigr),\qquad \nu=\frac{c\,\Delta t}{\Delta x}.
```

This **leapfrog scheme** needs two old time levels, so the first step is special. Taylor's theorem supplies it from the initial shape $u^0$ and velocity $v$, with $u_{tt}$ replaced by $c^2u_{xx}$:

```math
u_j^1=u_j^0+\Delta t\,v_j+\frac{\nu^2}2\bigl(u_{j-1}^0-2u_j^0+u_{j+1}^0\bigr).
```

The **Courant number** $\nu$ is the number of cells a wave crosses in one time step. In each step the scheme passes information to the neighbouring grid point and no further. If $\nu>1$, the true wave outruns the information available to the scheme, which then cannot possibly get the right answer. Hence the **CFL condition**

```math
\nu=\frac{c\,\Delta t}{\Delta x}\le1 .
```

Wave analysis confirms it. Inserting $G^ne^{ikj\Delta x}$ gives $G^2-2bG+1=0$ with $b=1-2\nu^2\sin^2(k\Delta x/2)$. The two roots multiply to one. If $|b|\le1$ they are complex conjugates of size exactly one, so waves neither grow nor decay. If $|b|>1$, which happens for the zigzag wave as soon as $\nu>1$, one root is larger than one in size.

![Leapfrog on a pulse splitting in two: exact at Courant number 1, trailing ripples at 0.5, and a growing zigzag at 1.05](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/7_ordinary_differential_equations/resources/plots/pde_wave_cfl.svg)

A pulse released from rest splits into two halves that move apart. At $\nu=1$ the scheme reproduces the exact solution at the grid points. At $\nu=0.5$ it is stable, but short waves travel too slowly on the grid and fall behind as ripples; this error is called **numerical dispersion**. At $\nu=1.05$ a zigzag appears between the pulses after only 18 steps and grows by a factor of about $1.9$ per step. The repository's wave solver refuses $\nu>1$, so the unstable panel comes from a bare loop without the check, as it did for FTCS. Unlike FTCS, making the time step much smaller than the limit does not improve matters here. It is best to run close to $\nu=1$.

Note how much milder $\Delta t\le\Delta x/c$ is than the heat condition $\Delta t\le\Delta x^2/(2\alpha)$. That is why explicit schemes are standard for waves and implicit ones for diffusion.

## Equilibrium

For Laplace's equation on a grid with equal spacing, the centred differences reduce to a rule without any time in it: every interior value is the average of its four neighbours. Heat one side of a square plate to $100^\circ$ and hold the other three at $0^\circ$. With a single interior point, its value is $\frac14(100+0+0+0)=25$, which happens to be the exact answer, because rotating the plate and adding the four solutions gives $100^\circ$ everywhere.

On finer grids the averages depend on each other, and the values are found by sweeping over the grid until nothing changes. This is slow, since information spreads by about one cell per sweep. On a $21\times21$ grid, the centre is still at $1.1^\circ$ after 20 sweeps, although it should be at $25^\circ$. It also makes the end of the iteration hard to recognize. If we stop once no value changes by more than $0.1^\circ$ in a sweep, the centre has only reached $21.1^\circ$: many small changes in the same direction were still to come. Large problems use sparse direct solvers, conjugate gradients or multigrid.

## In code

The repository function `heat_equation_explicit` checks the stability condition and then applies FTCS to all interior points at once:

```python
rn = alpha * (t[n + 1] - t[n]) / dx**2
u[n + 1, 1:-1] = u[n, 1:-1] + rn * (u[n, 2:] - 2 * u[n, 1:-1] + u[n, :-2])
```

The module contains four solvers, all with fixed boundary values:

- The three time-dependent solvers need equally spaced points and raise an error if `x` is uneven.
- `heat_equation_explicit` and `heat_equation_implicit` shorten only the last step so that the run ends exactly at `t_end`. A shorter step has a smaller $r$, so stability is not at risk. The matrix of the implicit version has only three nonzero diagonals and is the same for every full step. The solver factorizes it once and reuses the factor, so a step costs a small multiple of the number of grid points, as in the explicit scheme.
- `wave_equation_explicit` needs equal steps, so it uses $n=\lceil t_{\text{end}}/\Delta t\rceil$ steps of a slightly smaller size instead. The Courant number actually used can therefore be below the one you asked for.
- `laplace_equation_2d` performs Gauss–Seidel sweeps until the largest change in a sweep is at most `tol` times the largest boundary value. If that takes more than `max_iter` sweeps, it raises an error instead of returning an unfinished field. The tolerance limits the change per sweep, not the error, so choose it well below the accuracy you want.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/7_ordinary_differential_equations/partial_differential_equations/implementation/partial_differential_equations.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/7_ordinary_differential_equations/partial_differential_equations/examples/example.ipynb)

## Checking a result, and where to go next

The equations themselves offer tests that need no exact solution. With the ends held at zero, multiplying the heat equation by $u$ and integrating by parts gives

```math
\frac{d}{dt}\,\frac12\int_0^Lu^2\,dx=-\alpha\int_0^Lu_x^2\,dx\le0,
```

so a computed $\sum u_j^2$ that ever increases is a sign of trouble. For the wave equation with fixed ends, the same technique shows that the energy $\frac12\int_0^L(u_t^2+c^2u_x^2)\thinspace dx$ is constant. Then refine the grid and see whether the answer settles at the expected rate.

Finite differences are the right start on rectangular regions. For irregular shapes, **finite elements** use flexible meshes. When a conserved quantity such as mass must balance exactly, **finite volumes** track the flux through each cell face. For smooth solutions on simple domains, **spectral methods** expand in sines or polynomials and converge extremely fast.

Nonlinear equations add effects of their own. In Burgers' equation, $u_t+uu_x=\nu u_{xx}$ (where $\nu$ is a viscosity, not a Courant number), fast parts catch up with slow ones and form steep fronts that a coarse grid cannot represent. Checking stability and convergence matters there even more than it does here.
