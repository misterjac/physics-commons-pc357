# What can be ordered at matched rates?

Use a known finite-dimensional system, deterministic open-loop local gates fast compared with the experiment, and give both controllers independent classical randomization if desired. MBC receives the classical outcomes of fresh vacuum probes and keeps no unmeasured quantum controller. CFC starts with an independent, pure quantum memory; its system–memory interaction has spectral width at most $\hbar g$. Normalize the instantaneous dissipative budget as $\sum_a\|L_a\|_{\rm op}^2\le\gamma$ in the actual available coupling representation. The free local gates include arbitrary record-dependent gates in MBC. Heating/cooling by an independent physical environment is specified separately. Terminal performance means average **unconditional** population of a designated pure target, optimized for a given input. We distinguish that single-input question from production of an entire quantum channel on unknown inputs, and from reproducing a sequence of operations with intermediate interventions.

There cannot be one ordering depending only on the two hardware rates. The observation time, memory dimension and boundary state, locality of the bath couplings, control bandwidth, and the known environmental noise affect it. Even in the same noise-free qubit model at the same two positive rates, the direction of the optimal-purification advantage reverses with time. The following comparisons make this quantitative. The catalogue's two dissipative architectures are given the same total coupling budget; the speed of noiseless classical feedback is an additional resource in its statement.

## Finite-time comparison for qubits

Start with Bloch radius $r_0$ and let $\lambda=(1+r_0)/2$. For the convention above and zero environmental noise the MBC optimum is
$$
 F_M(T)=\tfrac12\left(1+\sqrt{1-(1-r_0^2)e^{-4\gamma T}}\right).
$$
A [determinant bound and attaining protocol](measurement.md) prove this over all causal probe readouts in the specified class. For an isotropic unobserved environment shrinking the Bloch vector at rate $\nu$, replace the squared radius under the root by $e^{-(4\gamma+2\nu)T}r_0^2+\frac{2\gamma}{2\gamma+\nu}(1-e^{-(4\gamma+2\nu)T})$, with the continuous limit if both rates vanish. Thus even the steady optimum at fixed hardware rates changes with the environment. For fully monitored environmental noise the available measurement record would be different.

If only the coherent controller's local baths are removed, it still uses its initialized memory. A single auxiliary qubit suffices for the optimized terminal population
$$
 F_{C,0}(T)=\lambda+(1-\lambda)\sin^2\big(\min\{gT/2,\pi/2\}\big).
$$
This result and its generalization to finite memory, arbitrary input spectra, entropy and entire channels are proved in [coherent.md](coherent.md). For $r_0<1$, put $R_M=2F_M-1$. The bath-free coherent implementation strictly beats a still-monitored MBC exactly if
$$
 \sin^2\big(\min\{gT/2,\pi/2\}\big)>
 (R_M-r_0)/(1-r_0).
$$
Equality and the reversed inequality give the tie and the measurement advantage. If both architectures lose all control baths (including measured fields) and the environmental noise vanishes, MBC is limited to randomized unitaries. A pure coherent memory therefore gives a strict advantage for any positive interaction time and a mixed input. Reusing the same finite mixed auxiliary indefinitely or continuously reinitializing auxiliaries at no cost describes different entropy resources. For a memory of fixed dimension m, discarded and replaced after each contact, the number of full-strength time intervals required for perfect purification from rank r is $\lceil\log_m r\rceil$ for $m\ge2$.

With both bath budgets available there are two common coherent implementations.

- **Independent local couplings on S and on A.** At $g=0$ the optimal qubit target population in the absence of other noise is $1-(1-\lambda)e^{-\gamma T}$. Indeed the derivative of the larger eigenvalue due to any system dissipator consists of positive inflow from the smaller eigenvector minus nonnegative outflow, and is at most $\gamma(1-\lambda(t))$. At a degeneracy maximize over vectors in the degenerate eigenspace; the same bound holds. Free local Hamiltonians preserve eigenvalues. Ordinary amplitude damping into the desired state attains the bound. Comparing with $F_M$ gives strict MBC advantage for $\gamma T>0$ and $\lambda<1$. Every CFC channel here can be implemented by discarding the MBC readout because the auxiliary is disconnected.
- **Joint engineered couplings on S and A.** If the hardware can also implement arbitrary joint jump operators within the same operator-norm budget, [equation (1) of the joint-bath proof](collective.md) gives the exact CFC population, including at nonzero g. Comparing its one-dimensional minimum with $F_M$ decides the ordering at every horizon. It yields complete purification at $T=\pi/(g+\gamma/2)$ with a sufficiently large pure memory. At $g=0$ these joint couplings can themselves exchange information with the memory. This explains why the two implementations have different answers even at identical nominal rates.

For a prescribed initial qubit, convex mixing and arbitrary final rotations give the entire closed ball of radius $2F_{\max}-1$ for each architecture. This makes the scalar comparison an exact state-inclusion test. At a fixed horizon the entropy of an optimal unconditional qubit state is the binary entropy of $F_{\max}$.

## Separate local baths at positive g

There is a strict split between early and late times even without permitting any joint dissipator. For a maximally mixed qubit the coherent population at time T under either bath interpretation is at most
$$
 \tfrac12[1+\sin^2(\min\{gT/2,\pi/2\})]+\gamma T. \tag{1}
$$
Remove the controlled dissipators from a given joint evolution. Duhamel's formula and contractivity of a channel on Hermitian inputs give a trace distance at most $\gamma T$ between the resulting states, because $\|\mathcal D[L](\rho)\|_1\le2\|L\|^2$. Measuring the target changes its probability by at most this distance. The bath-free optimum gives (1), also for free control randomization. MBC instead increases the population by $\sqrt{\gamma T}+O((\gamma T)^{3/2})$ at short times. Thus MBC wins for a nonempty interval at the start for every fixed, finite g and every $\gamma>0$. This proof remains true with fixed finite isotropic noise by adding its bounded perturbation to the comparison; the leading square-root measurement gain remains.

For a qubit with a pure auxiliary of at least two levels we can determine the complete finite-time optimum **also with separate local baths**. Rotate the single-excitation plane $b=|1,0\rangle$, $t=|0,1\rangle$ with $H=(g/2)\sigma_y$ and spend the bath budget on system amplitude damping $L=\sqrt\gamma |0\rangle\langle1|\otimes I$. The initial largest eigenvalue occupies the inert state $|0,0\rangle$. Every emission reaches this same target system state. Let
$$
 x'=-\gamma x/2-g y/2,\qquad y'=g x/2,\qquad x(0)=1,\ y(0)=0 .
$$
For $g>0$ the optimal local coherent fidelity is exactly
$$
 F_{C,\mathrm{loc}}(T)=1-(1-\lambda)x(T)^2  \tag{2}
$$
up to the first zero of x, and one thereafter. Thus $F_M(T)$ and (2) settle the entire noise-free matched-bath qubit comparison at any $(\gamma,g,T)$. A proof of optimality allows arbitrary local bath allocation, time dependence, free local unitary controls and any finite memory dimension. Its argument follows a backwards moving target and is given in [the local-bath proof](local-reset.md). For $g=0$ the expression reduces to the amplitude-damping result above. With only a single auxiliary level the memory cannot assist. The exact result also applies to a known rank-two preparation in a larger system.

In polar coordinates for this attaining solution, $x=r\cos\phi,y=r\sin\phi$ satisfy $\dot\phi=g/2+(\gamma/4)\sin(2\phi)$ and $\dot r/r=-(\gamma/2)\cos^2\phi$. Accordingly the earliest possible exact reset for a mixed qubit is
$$
 T_{\rm loc}=\int_0^{\pi/2}\frac{d\phi}{g/2+(\gamma/4)\sin(2\phi)}
 \le \pi/g, \qquad g>0. \tag{3}
$$
It is strictly shorter than $\pi/g$ when $\gamma>0$. No finite-rate MBC with a causal readout purifies the mixed input exactly by that horizon. At $\gamma/g\to\infty$, (3) is asymptotic to $(4/\gamma)\log(\gamma/g)$, as seen by $z=\tan\phi$, which gives $(2/g)\int_0^\infty [z^2+(\gamma/g)z+1]^{-1}dz$. The optimum can be very different if a joint dissipator is permitted instead. At $g=1,\gamma=0.8$, the first zero of the no-emission amplitude occurs at $T_*\simeq 2.529755225$. For this underdamped example it is $\arctan(4\Omega/\gamma)/\Omega$, with $\Omega=\sqrt{g^2/4-\gamma^2/16}$. At that time the optimal MBC fidelity from the maximally mixed input is 0.999923746. At $T=0.01$ the optimal target populations are 0.588731925 for MBC and 0.503996459 for local CFC. [Computed comparison](comparison_output.txt)

For arbitrary finite systems, specified finite memories and known bounded environmental generators, the coherent endpoint optimum can also be evaluated to arbitrary accuracy by [finite generator products with a uniform error bound](local-computation.md). The limit includes time-dependent controllers and convex mixtures when supplied. For higher-rank inputs (2) gives an upper bound; full saturation with a local bath depends on how its rate can be distributed among initially populated levels.

These strict examples persist for sufficiently small strictly positive isotropic noise. For the late witness fix T from (3) and initial radius zero. On the enlarged space add the system generator $\nu(\mathcal R_S-I)$, where $\mathcal R_S$ replaces S by $I/2$ and preserves the memory marginal. Its perturbation changes the terminal target probability by at most $\nu T$. The optimal noisy measurement fidelity is at most its noise-free value by the displayed formula. Thus $\nu T<1-F_M(T)$ suffices for the same strict coherent advantage. The steady noiseless controller can also hold a reached pure state, while for a continuing noisy environment its steady-state optimization is a separate control problem. At $g=0$ and with isotropic noise the optimal unmonitored local damping obeys $\dot r=\gamma(1-r)-\nu r$ and reaches steady radius $\gamma/(\gamma+\nu)$. The exact MBC steady radius is $\sqrt{2\gamma/(2\gamma+\nu)}$.

## Channels, complete time courses and interventions

For sufficiently long times with zero environmental noise, a coherent controller of dimension at least $d^2$ attains **every system channel** already using the purely Hamiltonian construction in time $\pi/g$. At these endpoints the inclusion of all MBC channels in CFC is strict for $d\ge2$, since a full erasure on a qubit subspace cannot be realized by a finite-rate causally monitored MBC in finite time. This also applies if local dissipative controls are available and may be switched off. Reproducing a complete prescribed path is a stronger requirement: the short-time averaged MBC purification trajectory above cannot be reproduced by the bounded CFC trajectory starting from the same uncorrelated state. The long-time endpoint inclusion therefore does not imply pathwise simulation.

There is a second test when intermediate physical interventions are meaningful. Use a qubit memory initially in its ground state, and exchange an excitation with S for a duration $t$ before and again after an imposed operation that discards S and prepares a fresh ground-state qubit. Choose $0<gt/2<\pi/2$. The exchange on the single-excitation subspace has off-diagonal coupling $g/2$ and hence spectral width g. The composite channel through the break is a qubit amplitude-damping channel with transmissivity $\eta=\sin^4(gt/2)$, up to a phase: the first exchange transfers the amplitude to A, the second retrieves it, and the lost branches are traced out. On one half of a Bell pair the partially transposed Choi state has negative eigenvalue $-\eta/2$. Thus a reference initially entangled with S is entangled with the output even after S is completely replaced. A measurement controller carrying only classical information across the break implements a measure-and-prepare channel between the input and final output and cannot have this property. This test assumes initially independent fresh Markov fields and no other retained quantum memory connecting the two sides. It works for any $g>0$ within any positive overall horizon by choosing sufficiently short exchanges. Combined with (1), it proves that the two classes of controlled processes with interventions are incomparable at positive finite $g,\gamma$ in the stated resource convention. It does not by itself separate unperturbed single-time channels on the same short interval.

With $g=0$ and local baths, causal MBC contains the coherent controller with disconnected A; measurement already gives strict separation. With $\gamma=0$, zero uncontrolled noise and common free randomization, coherent control contains the random-unitary MBC operations and is strictly stronger on purification whenever a nontrivial pure memory and a positive interaction time are available. With both rates zero the two reduce to free local controls in this benchmark.
