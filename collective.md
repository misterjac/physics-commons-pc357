# Exact fidelity when a control bath can implement joint jumps

The phrase “couplings acting on S and A” has two physically distinct implementations. Separate local baths leave S and A independent when the coherent interaction is switched off. An engineered joint Lindblad operator can directly carry information between them. Here we compute the latter architecture's exact finite-time optimum. The local-bath comparison is in [the main analysis](comparison.md).

Assume no uncontrolled environmental noise, a pure initial auxiliary large enough to hold $2d-1$ orthogonal labels for a system of dimension d, and deterministic open-loop controls, optionally mixed by independent classical coins. The joint Hamiltonian after removal of all local unitary frames has spectral width at most $\hbar g$. Use units $\hbar=1$. The available vacuum-bath operators are arbitrary on the joint space with $\sum_a\|L_a(t)\|^2\le\gamma$. The bath is unobserved, with no postselection. Define $c(x)=\cos(\min\{x,\pi/2\})$ for $x\ge0$, and let $\lambda$ be the largest eigenvalue of the initial system density matrix. For a fixed pure target the best population is exactly
$$
 F_{\rm joint}(T)=1-(1-\lambda)q_*(T),\qquad
 q_*(T)=\min_{0\le u\le\gamma}
 e^{-uT}c^2\!\left(\frac{T}{2}\left[g+\sqrt{u(\gamma-u)}\right]\right). \tag{1}
$$
This is a one-variable minimization on a compact interval. It includes the endpoints $g=0$ and $\gamma=0$, and gives the exact purification time $\pi/(g+\gamma/2)$ for a mixed input when $g+\gamma/2>0$. For vanishing resources purification of a mixed input is impossible.

## Converse from the no-emission branch

Work in local rotating frames; these preserve all norms and carry the final target into some fixed projector $P=|y\rangle\langle y|\otimes I$. Write $D=\sum_a L_a^\dagger L_a$, so $0\le D\le\gamma I$. The no-emission propagator obeys $\dot K=(-iH-D/2)K$. For every unit input $x$ on the system with $x\perp y$, the joint initial vector $\xi=x\otimes a_0$ lies in the complement Q of P. The time-evolved no-emission vector is $r(t)\psi(t)$, with $\|\psi\|=1$, $r^2=\exp[-\int_0^t u(s)ds]$ and $u=\langle\psi|D|\psi\rangle$. The component of $\dot\psi$ perpendicular to $\psi$ has norm at most
$$
 \Delta_\psi H+\tfrac12\Delta_\psi D
 \le \tfrac12[g+\sqrt{u(\gamma-u)}].
$$
The first step follows from the normalized no-emission equation by projecting out its scalar part. The second uses the spectral-width variance bound and $D^2\le\gamma D$. The angle $\arccos|\langle\xi|\psi(T)\rangle|$ is bounded by the integral of this speed. This follows by differentiating the angle to a fixed unit vector on portions where it is regular and taking limits at the endpoints. Concavity of $\sqrt{u(\gamma-u)}$ then bounds the angle by $T[g+\sqrt{\bar u(\gamma-\bar u)}]/2$ with $\bar u=T^{-1}\int u$. The unconditional failure probability is at least that of failure on the no-emission branch. The latter is at least $r(T)^2|\langle\xi|\psi(T)\rangle|^2$, hence at least $q_*$. This reasoning holds for the full input subspace $x\perp y$. The effect E for successful population therefore satisfies $E\le I$ and its second and all lower eigenvalues are at most $1-q_*$ by min–max. The trace inequality for $\operatorname{tr}(E\rho)$ yields (1) as an upper bound. Independent randomization preserves the bound.

A gauge choice for the vacuum output affects the decomposition into trajectories. The proof uses the no-emission branch in the representation with the budgeted physical couplings. It does not impose a fictitious lower bound based on an arbitrarily displaced Lindblad representation.

## Construction attaining the optimum

Align the target with an initial eigenvector of weight $\lambda$ by free local rotations. Its joint vector with the ready auxiliary is inert. For each of the $d-1$ remaining system eigenvectors prepare a separate orthogonal two-plane with basis $b_i=|i,a_0\rangle$, $t_i=|y,a_i\rangle$ and an extra inert output $w_i=|y,a'_i\rangle$. All labels $a_0,a_i,a'_i$ are distinct. On each plane choose $H=(g/2)\sigma_y$. For a chosen constant u, set
$$
 \Omega=\tfrac12(g+\sqrt{u(\gamma-u)}),\quad
 v_i(t)=\cos(\Omega t)b_i+\sin(\Omega t)t_i,\quad
 e_i(t)=-\sin(\Omega t)b_i+\cos(\Omega t)t_i .
$$
Use a single joint jump
$$
 L(t)=\sum_i |w_i\rangle\left(\sqrt{u}\langle v_i(t)|-
                  \sqrt{\gamma-u}\langle e_i(t)|\right).
$$
All summands have mutually orthogonal input planes and output flags, so $\|L\|^2=\gamma$ when there is a nontrivial plane. The Hamiltonian has width g across their direct sum. The no-emission solution from $b_i$ is exactly $e^{-ut/2}v_i(t)$: the off-diagonal part of $-D/2$ in its moving basis adds $+\sqrt{u(\gamma-u)}/2$ to the Hamiltonian rotation speed. Every emitted trajectory immediately reaches an inert successful state $w_i$. Thus the failure from each such input is precisely $e^{-uT}\cos^2(\Omega T)$ up to the first arrival at $\Omega T=\pi/2$. Switch off the controls there to hold the target thereafter. Taking the minimizer in (1) proves equality. Engineered jumps are prescribed in advance and use no recorded feedback. A vacuum field with this time-dependent jump can be generated by successive fresh short collisions. Energy needed to implement its controls is external. This construction needs a genuinely joint dissipative interaction. Applying the same reset time to a system with separate local baths at $g=0$ would contradict their exact factorization.

An independent way to evaluate the scalar minimum before the reset time uses $u=\gamma(1+\cos\phi)/2$, $0\le\phi\le\pi/2$: for $u<\gamma/2$ reflecting it to $\gamma-u$ preserves the rotation angle and improves the norm loss. Differentiating $\log q$ with respect to $\phi$ gives $(\gamma T/2)\sin(\phi-\alpha)/\cos\alpha$, where $\alpha=gT/2+(\gamma T/4)\sin\phi$. For $g>0$ the unique stationary minimum satisfies $\phi=\alpha$ (the function $\phi-\alpha$ is convex, starts negative and ends positive). At $g=0$ it is at $\phi=0$ while $\gamma T\le4$, and otherwise is the positive root before the reset. At $\gamma=0$ only $u=0$ is possible. Independent integration of the unconditional density matrix and comparison with a direct scalar search are included in [the checker](verify_comparison.py) and [its output](comparison_output.txt).
