# Exact coherent purification curve with independent local baths

Let a finite system interact with a pure independent memory by an arbitrary joint Hamiltonian of spectral spread at most $\hbar g$. Free predetermined unitary controls are allowed on either subsystem. The unobserved, controlled vacuum fields have separate jump operators $L_{S,j}\otimes I$ and $I\otimes L_{A,j}$, with the sum of all squared operator norms at most $\gamma$ at each time. The controls may be time-dependent and are independent of the unobserved outputs. There is no additional environmental generator in this theorem. Set $\hbar=1$.

Define the real functions $X,Y$ by
$$
 X'=-\gamma X/2-gY/2,\quad Y'=gX/2,\qquad X(0)=1,\quad Y(0)=0.
$$
For $g>0$ denote the first zero of $X$ by $T_*$. Since the polar angle of $(X,Y)$ grows at $g/2+(\gamma/4)\sin 2\phi$ until this zero,
$$
 T_*=\int_0^{\pi/2}\frac{d\phi}{g/2+(\gamma/4)\sin 2\phi},\qquad
 q_L(T)=\begin{cases}X(T)^2& T<T_* ,\\0&T\ge T_* .\end{cases}                 \tag{1}
$$
For $g=0$ put $T_*=\infty$ and $q_L(T)=e^{-\gamma T}$. For an input with largest eigenvalue $\lambda_1$, every pure-target population obeys
$$
                        F(T)\le 1-(1-\lambda_1)q_L(T).                     \tag{2}
$$
With a memory of at least two levels this is **exact for every qubit input**, more generally for a known input of rank at most two in any system dimension. In particular $T_*$ is its least exact purification time for rank two and $g>0$. Arbitrarily many local auxiliary bath channels do not improve this bound. For higher input rank (2) is a converse; the two-level attainment below uses the rank-two support.

## A target direction transported backwards

Work in local rotating frames; these may move the physical final target to another fixed vector $y_f$. Let $P_f=|y_f\rangle\langle y_f|\otimes I$. The no-emission propagator obeys
$$
 \dot K=(-iH-D/2)K,\qquad D=D_S\otimes I+I\otimes D_A,\qquad 0\le D\le\gamma I .
$$
Here $D_S=\sum_j L_{S,j}^\dagger L_{S,j}$ and similarly for $D_A$. Center $H$ to have norm at most $g/2$. For a unit system input $z$, let $\xi(t)=K(t)(z\otimes a_0)$ with the initially prepared auxiliary vector $a_0$. Its norm is between $e^{-\gamma t/2}$ and one. The unconditional final failure probability is at least the squared norm of the component of $\xi(T)$ outside $P_f$.

First take $g>0$ and $0<T<T_*$. Choose $\epsilon>0$ so $T+\epsilon<T_*$, and set $A(t)=X(T+\epsilon-t)$, $B(t)=Y(T+\epsilon-t)$. Both are strictly positive throughout $[0,T]$. For this input alone, introduce a time-dependent unit *comparison vector* $y(t)$ on the system with endpoint $y(T)=y_f$. Write $P_s=|y\rangle\langle y|$, $P=P_s\otimes I$, $Q=I-P$, and define $a=\|P\xi\|$, $b=\|Q\xi\|$. Transport the comparison vector by
$$
 \dot y=f(I-P_s)D_S y,\qquad
                f=\frac{B b-A a}{2(A a+B b)} .                           \tag{3}
$$
This defines a reference direction for the proof, with no change to the physical control. Its norm is preserved. The denominator is at least $2\min(A,B)e^{-\gamma T/2}$, so for fixed $\epsilon$ the vector field is uniformly Lipschitz on the unit sphere in $y$, measurable in time and continuous in $z$ with uniform bounds. The backward solution is unique and depends continuously on the unit input $z$. It depends on $z$ only through its ray: multiplying the input by any unit phase gives the same $y(t)$, including its fixed terminal phase.

We will need an input with $a(0)=0$ in **each** two-dimensional complex input subspace $V$. Fix orthogonal unit vectors $v_1,v_2$ in $V$. The map $z\mapsto\langle z,y_z(0)\rangle$ is continuous and satisfies $F(e^{i\varphi} z)=e^{-i\varphi}F(z)$ with the physics convention for inner products. If it were nowhere zero, normalize it to unit modulus. On the circle $z=e^{i\varphi}v_1$ it then has winding number minus one. This circle bounds the disk $z=\sin(\chi)e^{i\varphi}v_1+\cos(\chi)v_2$ in the unit sphere of $V$, with $0\le\chi\le\pi/2$. A continuous circle-valued function on the disk has boundary winding zero. This contradiction proves the assertion. The input supplied by the argument may depend on $\epsilon$, on $V$ and on the complete fixed control.

## No-emission comparison

Where $a,b>0$, denote the normalized projections by $p=P\xi/a$, $q=Q\xi/b$. Put $d_P=\langle p,Dp\rangle$, $d_Q=\langle q,Dq\rangle$, $c=\operatorname{Re}\langle p,Dq\rangle$, and $h=\operatorname{Re}\langle p,-iHq\rangle$. Then $|h|\le g/2$, $0\le d_P,d_Q\le\gamma$. The auxiliary part of $D$ commutes with $P$ and has no off-diagonal matrix element $\langle p,(I\otimes D_A)q\rangle$. Consequently (3) gives $\langle\xi,\dot P\xi\rangle=2fab c$. Differentiating the squared projected norms gives
$$
 a'=-d_P a/2+[h+(f-1/2)c]b,\qquad
 b'=-d_Q b/2+[-h-(f+1/2)c]a.
$$
The adjoint weights satisfy $A'=\gamma A/2+gB/2$, $B'=-gA/2$. In the derivative of $A b-B a$ the coefficient of $c$ is $(B b-A a)/2-f(A a+B b)=0$. Thus
$$
 (A b-B a)'=\tfrac12(\gamma-d_Q)A b+\tfrac12d_P B a
                      +(g/2-h)(A a+B b)\ge0 .
$$
The norms $a,b$ are absolutely continuous. On the set where one vanishes, its derivative is zero almost everywhere and the other norm has only its diagonal decay, since $\dot P$ is off-diagonal. If $a=0$, the derivative of the weighted difference is $(A'-A d_Q/2)b\ge0$ almost everywhere there. If $b=0$, it is $(-B'+B d_P/2)a\ge0$. This proves monotonicity on the full interval without dividing by a vanishing norm.

For the input selected above, $a(0)=0$, $b(0)=1$, so $A(T)b(T)\ge A(T)b(T)-B(T)a(T)\ge X(T+\epsilon)$. Hence each two-dimensional input subspace contains a unit input whose unconditional failure is at least $[X(T+\epsilon)/X(\epsilon)]^2$. If $E$ denotes the input effect for final success, Courant–Fischer gives
$$
 \lambda_2(E)=\max_{\dim V=2}\min_{z\in V,\ \|z\|=1}\langle z,Ez\rangle
       \le 1-[X(T+\epsilon)/X(\epsilon)]^2.
$$
Letting $\epsilon\downarrow0$ keeps $E$ fixed. The ordered trace inequality, $0\le E\le I$ and $\operatorname{Tr}\rho=1$ now give (2). For $T\ge T_*$ this upper bound is one. At $T=0$ local reorientation gives $\lambda_1$. For $g=0$ the no-emission propagator factors into local contractions. A two-dimensional input subspace contains some $z$ with $K_S(T)z\perp y_f$, and the joint survival is at least $e^{-\gamma T}$. The same min–max proof yields (2). Independent classical randomization retains the bound by linearity. When $\gamma=0$, (1) reduces to $q_L=\cos^2(\min\{gT/2,\pi/2\})$, agreeing with the bath-free proof.

## Attainment and local rate budget

With input rank two use free unitaries to place the top eigenvector on the target $|0\rangle$ and the other on $|1\rangle$. Occupied inputs with the memory ready are $|0,0\rangle,|1,0\rangle$. Drive only the two-plane $(|1,0\rangle,|0,1\rangle)$ by $(g/2)\sigma_y$. Use the single local system jump $\sqrt\gamma\,|0\rangle\langle1|\otimes I$ with all auxiliary jumps zero. Its squared norm is $\gamma$ in every ambient dimension. The first joint input is inert. From the second, the no-emission amplitudes are precisely $X,Y$ and every emission goes to the same inert $|0,0\rangle$. Thus the failure probability of the mixed input is $(1-\lambda_1)X^2$ until the first zero. Stop there; the output stays on target. For $g=0$ ordinary local amplitude damping supplies the same equality. A rank-one input requires only local orientation. For higher rank, independent jumps from all excited levels to the common ground would spend their **sum** of squared norms; this proof makes no such resource substitution. In fact the bound can be strict for higher rank. On the maximally mixed system at dimension $d>2$, independent local system jumps give the initial target-population gain at most $\gamma/d$ per unit time: for a unit target $y$ each jump contributes $(\|L^\dagger y\|^2-\|Ly\|^2)/d\le\|L\|^2/d$. Local auxiliary jumps leave the system marginal fixed, and the Hamiltonian derivative of this marginal is zero at the initial product with $I/d$. These estimates hold in every local frame and the bounded-generator remainder is uniformly $O(T^2)$. A single lowering operator attains the initial slope. The right side of (2) has initial slope $(d-1)\gamma/d$, which is strictly larger for $\gamma>0$.

The formulas concern the specified vacuum-coupling representation and unconditional terminal state. An arbitrary joint jump can have a nonlocal off-diagonal block that an evolving system target cannot cancel, leading to the different [joint-bath optimum](collective.md). With specified additional generators the state-dependent converse need not hold; [finite error bounds for numerical control](local-computation.md) address that setting.
