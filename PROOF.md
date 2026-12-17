# A current trace estimate beyond kinetic time in three dimensions

The only non-elementary random-operator inputs are the kinetic-scale mapping and
finite-volume transfer estimates of Black–Drogin–Hernández (BDH),
arXiv:2506.06468v2, Propositions 2.1 and 3.1 (Theorem 4.1 there may alternatively
be used for initialization at Q=1, or bypassed directly via the self-contained
bootstrap noted in Section 1). In particular, no two-resolvent estimate below the
kinetic height is assumed.

## Claim

Use adjacency $A$ with multiplier $h=2\sum_{j=1}^3\cos k_j$, normalized Haar
measure $dk/(2\pi)^3$, $H=A+\lambda V$, independent standard real Gaussian
sites. Conjugating by $(-1)^{\sum x_j}$ and shifting by 6 gives the positive
graph Laplacian convention; shift the energy filters accordingly. Let $K$ be
compact in $(-6,6)\setminus\{-2,0,2\}$, and let $\rho,\rho_j$ be the densities
of the pushforwards by $h$ of Haar measure and of $|\partial_j h|^2$ times Haar
measure. These are smooth near K by regularity of the levels, with $\rho>0$.

For any fixed $0<\kappa<3/8$, $T=\lambda^{-2-\kappa}$ and $s>0$, the proposed
pointwise limit for a nonzero real $g\in C_c^\infty$ supported in K is

$$
\lim_{\lambda\downarrow0}\frac{\lambda^2}{T}
\mathbb E\|X_j e^{-isTH}\psi\|^2
=s C_j,\qquad C_j=\frac1\pi\int g(E)^2\frac{\rho_j(E)}{\rho(E)}\,dE,\tag{1}
$$

for either $\psi=g(H)\delta_0$ or the fixed $g(A)\delta_0$. Sum over j for
the MSD. These packets are not divided by their norms. The sum of coefficients
is positive since the gradient does not vanish on these levels. This is not a
claim about arbitrary angular profiles or fixed disorder at infinite time.

## 1. One-resolvent control by changing height only once

Work first on BDH's torus of side $2\lceil\lambda^{-100}\rceil$, with normalized
trace tr and $\tau=\mathbb E\,\mathrm{tr}$. Use $\|B\|_\tau^2=\tau(B^*B)$.
Fix $E\in K$, $z=E+i\eta$, $R=(H-z)^{-1}$, $R_0=R(E+i\lambda^2)$ (same
disorder), $Q=\lambda^2/\eta$. Throughout $1\le Q\le\lambda^{-b}$, $b<1/2$
fixed. Write $\lesssim_*$ for a bound allowing $C_\epsilon\lambda^{-\epsilon}$
for every positive epsilon, uniformly in E and height. All random quantities
used with exceptional events have deterministic polynomial bounds, so events
of probability $O_D(\lambda^D)$ for every D can be discarded in any fixed
moment, with negligible additive error.

BDH Prop. 3.1 at the single initial height gives, up to such losses and with
overwhelming probability, $\|R_0\|_{1\to14/3}\lesssim_*1$ and
$\|R_0\|_{2\to14/3}\lesssim_*\lambda^{-1}$. At $Q=1$, Proposition 3.1 alone gives $\max_x|(R_0)_{xx}|\prec 1$ by the column
bound, hence $|m|\lesssim_* 1$, while Gaussian Poincaré gives $F_2\lesssim_*\lambda^{3/4}$
and row Ward gives $\|d R_0\|_\tau\lesssim_*\lambda^{-1/4}$; since $\Im(z+\lambda^2 m)\ge\lambda^2$
and $\lambda^2 m=o(1)$, $\mathrm{tr}\,M=m_+(E)+o(1)$ where $m_+(E)=\int\rho(u)/(u-E-i0)\,du$,
so (5) directly yields $\mathbb E(R_0)_{00}=m_+(E)+o(1)$ (bypassing BDH Theorem 4.1). Ward gives $\|R_0\|_{1\to2}=O(\lambda^{-1})$.
Interpolating the output with weight $7/8$ on $14/3$ gives

$$\|R_0\|_{1\to4}\lesssim_*\lambda^{-1/8},\qquad
\|R_0\|_{2\to4}\lesssim_*\lambda^{-9/8}.\tag{2}$$

Here and below bounds on good events mean one may choose any fixed power
loss before selecting the event. Put $m=\mathbb ER_{00}$ and temporarily assume
$|m-m_+|\le c$ with c small and uniform, so $\Im m\gtrsim1$. The identity
$R=R_0+i(\eta-\lambda^2)R_0R$ and Ward give for $u_x=\delta_x$

$$\|Ru_x\|_4\lesssim_*\lambda^{-1/8}(1+\sqrt{Q\Im R_{xx}}).\tag{3}$$

For fixed $p\ge2$ the Gaussian $L^p$ Poincaré bound (BDH (4.7), or use
even p) and symmetry $R^t=R$ give, writing $F_p=\|R_{xx}-m\|_{L^p}$,

$$F_p\le C_p\lambda\|\|Ru_x\|_4^2\|_{L^p}
\lesssim_*\lambda^{3/4}Q(1+F_p).$$

Indeed $\partial_{V_y}R=-\lambda R P_y R$, $P_y=u_yu_y^*$. Absorb the last
term. Markov with arbitrarily large fixed p and a polynomial union bound now
give on good events $\max_x|R_{xx}|=O(1)$, hence

$$\|R\|_{1\to4}\lesssim_*\lambda^{-1/8}\sqrt Q,\qquad
\|R\|_{1\to2}\lesssim\eta^{-1/2}.\tag{4}$$

Let $D$ extract a diagonal matrix, $d=DR-mI$, $M=(A-z-\lambda^2m)^{-1}$.
Gaussian integration by parts in $(A-z)R=I-\lambda VR$ gives exactly

$$\mathbb ER=M+\lambda^2 M\mathbb E(dR).\tag{5}$$

Here $\|M\|_{op}\lesssim\lambda^{-2}$ and $\|M\|_\tau\lesssim\lambda^{-1}$
by the free spectral integral. In this and later free integrals the torus
Riemann sum error is negligible: bound mesh times the sup gradient, at most
$O(L^{-1}\lambda^{-6})$ for the multipliers M and $|M|^2$ with smooth weights.
Taking trace in (5), Cauchy–Schwarz gives

$$|m-\mathrm{tr}M|\le\lambda^2\|M\|_\tau\|dR\|_\tau
\lesssim_*\lambda^{3/4}Q^{3/2}=:a.$$

Here and in what follows $a=\lambda^{3/4}Q^{3/2}$ without the loss;
$\|dR\|_\tau\lesssim_*\lambda^{3/4}Q\eta^{-1/2}$ follows by row Ward and
the second moment of d. Uniformly under the bootstrap $\mathrm{tr}M=m_++o(1)$
by smoothness near K and $\Im(z+\lambda^2m)\asymp\lambda^2$. Since a vanishes
by a power, continuity from $Q=1$ excludes a first exit. All estimates were
for deterministic heights with uniform constants; no random stopping is used.

## 2. Close the odd-current equation in its own norm

Let $v$ be the Fourier multiplier $\partial_j h$ on the torus, so $v^*=v$,
$v^t=-v$. Define

$$B=RvR^*,\quad S=\|B\|_\tau^2=\|RvR\|_\tau^2,\quad
Y=\lambda\eta\sqrt S,\quad J=\tau(vB),\quad P=\tau(vRvR).$$

Normality and trace cyclicity give the norm equality and

$$Y^2=\lambda^2\tau(v\Im R\,v\Im R)=\tfrac{\lambda^2}2\Re(J-P).\tag{6}$$

Gaussian integration by parts now gives

$$\mathbb EB=Mv\mathbb ER^*+\lambda^2 M\mathbb E(dB)
+\lambda^2 M\mathbb E((DB)R^*).\tag{7}$$

Indeed the two differentiated factors give $-\lambda(RP_yB+BP_yR^*)$.
This is the direct resolvent calculation underlying BDH Lemma 5.1; the
centered one-resolvent term has a **plus** sign with the present convention.
The estimates do not use its sign. Multiplying by v and tracing, the first
term differs from $J_0=\mathrm{tr}(vMvM^*)$ by at most
$C\lambda^2\|M\|_{op}\|M\|_\tau\|dR\|_\tau\lesssim_*\lambda^{-2}a$
by (5). The second term is bounded by

$$\lambda^2\|vMd\|_\tau\sqrt S\lesssim_*
\lambda^2\lambda^{-1}\lambda^{3/4}Q\sqrt S=\lambda^{-2}a\sqrt Q Y,$$

using translation invariance of the deterministic column norms.

The last trace is $\lambda^2\mathbb E[B_{00}C_{00}]$ where $C=R^*vM$.
Both diagonal entries have zero mean by inversion of all lattice coordinates,
which reverses v and preserves the law. The two separate fluctuation gains
are essential. Gaussian Poincaré and Hölder on the gradient imply

$$\|B_{00}\|_{L^2}\le 2\lambda\|\|Ru_0\|_4\|Bu_0\|_4\|_{L^2},\qquad
\|C_{00}\|_{L^2}\le\lambda\|\|Ru_0\|_4\|Cu_0\|_4\|_{L^2}.$$

For B use Hermiticity and symmetry of R; for C only the left resolvent is
random. Apply (2) to the left factor of B through the height identity:

$$\|Bu_0\|_4\lesssim_*\lambda^{-9/8}
(\eta^{-1/2}+\lambda^2\|Bu_0\|_2).$$

Crucially $\mathbb E\|Bu_0\|_2^2=S$ by stationarity, so no higher moment of
S is needed. For C use $\|R^*\|_{2\to4}\lesssim_*\lambda^{-9/8}(1+Q)$
from (2) and $\|R\|_{op}\le1/\eta$, and $\|Mu_0\|_2\lesssim\lambda^{-1}$.
Inserting (4) gives

$$\|B_{00}\|_{L^2}\lesssim_*\lambda^{-5/4}Q(1+\sqrt Q Y),\qquad
\|C_{00}\|_{L^2}\lesssim_*\lambda^{-5/4}Q^{3/2}.$$

Thus, including the normalization of J,

$$\lambda^2|J-J_0|\lesssim_* (a\sqrt Q+a^2)(1+Y).\tag{8}$$

To bound P, pass in this trace only to the infinite lattice. Products with
two resolvents and finite-range factors differ in expected diagonal by less
than any power by BDH Prop. 2.1 and (2.3): truncate intermediate sites to
$L/8$, sum polynomially many interior errors and the exponential tails
outside. The torus tail estimate follows by the same Combes–Thomas conjugation
with periodic distance (a Lipschitz weight changes the hopping by $O(c\eta)$).
On the lattice let $\partial$ differentiate conjugation by $e^{-iqX_j}$ at
zero, choosing the Fourier convention so $\partial A=v$. Then
$\partial R=-RvR$ and the diagonal of $\partial(vR)$ vanishes. Hence
$P=\tau((\partial v)R)+O(\lambda^N)$ for arbitrary N, with the right trace
now the expected origin diagonal. By Ward this is $O(\eta^{-1/2})$,
so $\lambda^2 P=o(1)$. No differentiation of a periodic position is used.

From here restrict $b<3/8$. Since $\lambda^2J_0=O(1)$, (6) and (8) give
$Y^2\le C+o(1)Y$, so $Y=O(1)$.
For $Q\to\infty$ the free Poisson kernel and $\Im m\to\pi\rho(E)$ give

$$\lambda^2 J_0=\frac{\pi\rho_j(E)+o(1)}{Q^{-1}+\Im m}.
\qquad \boxed{\lambda^2\eta^2 S\longrightarrow \rho_j(E)/(2\rho(E)).}\tag{9}$$

The limit is uniform on K. It holds in infinite volume: use (6) and the same
two-resolvent transfer for J and P. Trace cyclicity there follows by expanding
the origin diagonal of a product, shifting each summand by stationarity and
using Cauchy–Schwarz. In particular S is the expected spatial second moment
of the resolvent column since $\partial R=-RvR$.

## 3. From a resolvent moment to an instantaneous MSD

Work on the lattice. Put $U_t=e^{-itH}$, $G=g(H)$,
$F(t)=\|(\partial U_t)G\|_\tau$. The derivation acts in operator norm by
Duhamel because the changed hopping is bounded, even for unbounded V;
$\|\partial U_t\|_{op}\le |t|\|v\|$ and Fourier inversion gives
$\|\partial G\|_{op}\le C_g$. Thus the root MSD of $G\delta_0$ differs
from F by at most $C_g$. Plancherel for the damped half-line evolution gives

$$2\pi\int_0^\infty e^{-2\eta t}F(t)^2dt
=\int_{\mathbb R}\|(\partial R)G\|_\tau^2dE.$$

Replacing G on the right by $g(E)I$ costs at most $O_g(\eta^{-1/2})$ in
the **unsquared** integrated norm: $\|R(G-g(E))\|_{op}\le\|g'\|_\infty$
and $\int\|R\|_\tau^2dE=\pi/\eta$. Taking $\eta=r/T$, any fixed $r>0$,
choose $\kappa<b<3/8$. Equation (9) yields, for
$f_\lambda(s)=\lambda F(Ts)/\sqrt T$,

$$\int_0^\infty e^{-2rs}f_\lambda(s)^2ds\to C_j/(4r^2).\tag{10}$$

There is no monotonicity assumption. The product rule, unitarity, $[U_t,G]=0$
and traciality give $F(-t)=F(t)$, $F(t+u)\le F(t)+F(u)$. For $0\le h\le d$,
integrate $f(h)\le f(x)+f(x-h)$ over $d\le x\le2d$ to obtain

$$\sup_{0\le h\le d} f(h)^2\le (4/d)\int_0^{2d}f(x)^2dx.$$

By (10) with $r=1/d$ the limsup is $O(d)$ for every fixed d. This gives
asymptotic equicontinuity since $|f(s)-f(t)|\le f(|s-t|)$, and boundedness
on compacts. Every sequence tending to zero has a locally uniformly convergent
subsequence (discard finite prefixes for each tolerance; each f is continuous).
In (10) tails beyond M are bounded by $e^{-rM}$ times the bounded integral
at $r/2$. Uniqueness of Laplace transforms therefore forces every continuous
limit squared to be $C_js$. This proves (1) for the random packet.

Finally $\|(g(H)-g(A))\delta_0\|_{L^2(\Omega;\ell^2)}\le C_g\lambda$:
apply Duhamel with V acting on the free orbit, whose expected squared norm
after applying V is one, then integrate against $|\widehat g(t)|$. This
identity is justified by truncating the site values and using strong resolvent
convergence on the finitely supported core and Fatou. Both packets have
uniformly bounded first position norm by the commutator bound above. Thus
the difference in scaled root MSD is at most
$C_g\lambda(1+sT\lambda)/\sqrt T=o(1)$. This proves (1) for the deterministic
packet as well.

The obstruction in this argument is explicit: $a\sqrt Q=\lambda^{3/4}Q^2$ is
not small at $Q=\lambda^{-3/8}$, let alone at fixed $\lambda$ and $Q\to\infty$.
