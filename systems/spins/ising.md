# What the coupling J changes

On the other spin pages the spins are independent: each one feels only the field, so
$Z = Z_1^N$ factorises and $M$ is a sum of independent terms. The coupling $J$ breaks
that. A spin now gains energy $-J$ for every neighbour that agrees with it, so for
$J > 0$ the spins act **cooperatively**: one flipped spin makes its neighbours more
likely to flip too. In 2D (square or triangular lattice) this cooperation wins over
thermal noise below a critical temperature $T_c$. The symmetric state at $h = 0$ is then
unstable, and the system picks a direction with a spontaneous magnetisation: a
**phase transition**. For the square lattice Onsager's exact solution gives
$T_c = 2J/\ln(1+\sqrt2) \approx 2.269\,J/k_B$. The 1D chain has no transition at any
$T > 0$: a single domain wall costs only $2J$ but can sit in any of $N$ places, so
entropy always wins.

## The order parameter, and why ⟨|m|⟩

The order parameter is $m = M/N$: zero in the disordered phase, non-zero in the
ordered one. At $h = 0$ a *finite* lattice has no preferred sign: given enough time it
tunnels between the $+m$ and $-m$ states, so the true ensemble average $\langle m\rangle$
is zero at every $T$. Averaging $|m|$ measures the size of the order without its
random sign. For the antiferromagnet ($J<0$) on a bipartite lattice the order is a
checkerboard, measured by the staggered $m_s = \frac1N\sum_i (-1)^{x+y}s_i$.

## Near T_c

Domains of every size appear, and the correlation length grows to the size of the
lattice. Fluctuations become large, so $C = \beta^2\langle\delta E^2\rangle$ and
$\chi = \beta\langle\delta M^2\rangle$ peak (they diverge for $L\to\infty$). The
dynamics slows down because big domains take long to rearrange: the autocorrelation
time $\tau_\text{int}$ in the readouts grows sharply (**critical slowing down**), so
runs near $T_c$ need many more sweeps for the same error bar. On a finite lattice the
transition is rounded and its apparent position shifts by roughly $1/L$. Compare
several $L$ in the scan.

## Link back to the CLT page

There, $M$ was a sum of $N$ *independent* spins, so its distribution was Gaussian with
$\langle\delta M^2\rangle \propto N$. Here that holds only while the correlation length
$\xi$ is small: the lattice then behaves like $N/\xi^d$ independent blocks. Near $T_c$
the spins are strongly correlated over the whole lattice and the "sum of independent
spins" picture behind the CLT breaks down. Below $T_c$ the distribution of $M$ is
two-peaked at $\pm Nm$, not Gaussian around zero.

## Things to try

Quench to $T=1$ and watch domains coarsen. Switch to the triangular antiferromagnet:
no arrangement satisfies all three bonds of a triangle (**frustration**). The energy
stays at $-|J|$ per spin instead of $-3|J|$, and many ground states survive at $T\to0$
(w4.pdf). Set $J = 0$ to recover the independent spins of the other pages, with
$\langle m\rangle = \tanh(\beta h)$ for $s_i = \pm1$ (the $\tanh(\beta h/2)$ of the
Ensembles page is the same law for $\pm\frac12$ spins).

*Sources: w4.pdf p.1 (Hamiltonian, ferro/antiferro, frustration); Lecture notes 2
(ergodicity). Onsager, Phys. Rev. 65, 117 (1944); m(T): C. N. Yang, Phys. Rev. 85, 808
(1952).*
