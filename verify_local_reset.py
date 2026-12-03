"""Verify the separate-local-bath bound by full joint density-matrix evolution."""

import math
import random


I2 = [[1, 0], [0, 1]]


def zeros(n):
    return [[0j for _ in range(n)] for _ in range(n)]


def adjoint(a):
    return [list(row) for row in zip(*[[v.conjugate() for v in row] for row in a])]


def mix(a, x, b, y):
    return [[a*u + b*v for u, v in zip(l, r)] for l, r in zip(x, y)]


def mul(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def act(a, v):
    return [sum(x*y for x, y in zip(row, v)) for row in a]


def kron(a, b):
    return [[x*y for x in ar for y in br] for ar in a for br in b]


def inner(v, w):
    return sum(x.conjugate()*y for x, y in zip(v, w))


def normalized(v):
    length = math.sqrt(inner(v, v).real)
    return [x/length for x in v]


def projector(v):
    return [[x*y.conjugate() for y in v] for x in v]


def basis(rng, n):
    vectors = []
    for _ in range(n):
        v = [complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(n)]
        for w in vectors:
            c = inner(w, v)
            v = [x-c*y for x, y in zip(v, w)]
        vectors.append(normalized(v))
    return vectors


def spectral(vectors, weights):
    a = zeros(len(weights))
    for v, w in zip(vectors, weights):
        a = mix(1, a, w, projector(v))
    return a


def controlled_operators(rng, g, gamma):
    # Known eigenvalues impose exactly the specified Hamiltonian spread.
    h = spectral(basis(rng, 4), [-g/2, -g*rng.random()/2, g*rng.random()/2, g/2])
    jumps = []
    strengths = [rng.random() for _ in range(3)]
    for i, weight in enumerate(strengths):
        norm = math.sqrt(gamma*weight/sum(strengths))
        diagonal = [[norm, 0], [0, norm*rng.random()]]
        j = mul(mul(basis(rng, 2), diagonal), basis(rng, 2))
        jumps.append(kron(j, I2) if i < 2 else kron(I2, j))
    return h, jumps


def generator(h, jumps):
    # Build the full 16 x 16 GKSL superoperator from arbitrary local jump matrices.
    z = zeros(4)
    for l in jumps:
        z = mix(1, z, 1, mul(adjoint(l), l))
    drift = mix(-1j, h, -0.5, z)
    def slope(rho):
        out = mix(1, mul(drift, rho), 1, mul(rho, adjoint(drift)))
        for l in jumps:
            out = mix(1, out, 1, mul(mul(l, rho), adjoint(l)))
        return [v for row in out for v in row]
    columns = []
    for i in range(16):
        unit = zeros(4)
        unit[i//4][i%4] = 1
        columns.append(slope(unit))
    return list(zip(*columns))


def evolve(rho, h, jumps, duration):
    gen = generator(h, jumps)
    scale = max(sum(abs(x) for x in row) for row in gen)
    steps = max(1, math.ceil(scale*duration))
    state = [v for row in rho for v in row]
    for _ in range(steps):
        term = state.copy()
        for order in range(1, 25):
            term = [x*duration/(steps*order) for x in act(gen, term)]
            state = [x+y for x, y in zip(state, term)]
        assert max(abs(x) for x in term) < 1e-20
    result = [state[i:i+4] for i in range(0, 16, 4)]
    assert abs(sum(result[i][i] for i in range(4))-1) < 1e-12
    return result


def failure_amplitude(g, gamma, t):
    """Closed solution of the scalar damped oscillator, clipped at its first zero."""
    if not g:
        return math.exp(-gamma*t/2), math.inf
    decay = gamma/4
    freq_squared = g*g/4 - decay*decay
    if abs(freq_squared) < 1e-14:
        reset = 1/decay
        factor = 1-decay*t
    elif freq_squared > 0:
        w = math.sqrt(freq_squared)
        reset = math.atan2(w, decay)/w
        factor = math.cos(w*t)-decay*math.sin(w*t)/w
    else:
        w = math.sqrt(-freq_squared)
        reset = math.atanh(w/decay)/w
        factor = math.cosh(w*t)-decay*math.sinh(w*t)/w
    return (0 if t >= reset else math.exp(-decay*t)*factor), reset


def saturating_checks():
    pop = 0.63
    rho = zeros(4)
    rho[0][0], rho[2][2] = pop, 1-pop
    # |10> --> |01> coherently, and local system damping throughout.
    for g, gamma, t in [(0, 0.9, 0.8), (1.3, 0, 0.9), (1.3, 0.6, 0.9),
                         (1, 2, 1.5), (0.4, 2, 1.7), (0.4, 2, 6), (1.3, 0.6, 3)]:
        x, reset = failure_amplitude(g, gamma, t)
        h = zeros(4)
        h[1][2], h[2][1] = 1j*g/2, -1j*g/2
        l = kron([[0, math.sqrt(gamma)], [0, 0]], I2)
        out = evolve(rho, h, [l], min(t, reset))
        fidelity = (out[0][0]+out[1][1]).real
        expected = 1-(1-pop)*x*x
        error = abs(fidelity-expected)
        assert error < 1e-12
        print(f"g={g:3.1f} gamma={gamma:3.1f} T={t:3.1f}: F={expected:.9f} "
              f"full-GKSL error {error:.1e}")


def random_protocols(rng):
    gaps = []
    for _ in range(36):
        g, gamma, t = [(0.8, 1.2, 0.3), (0.45, 1.5, 1.7), (1.4, 0.4, 1.2)][_%3]
        pop = rng.uniform(0.5, 0.94)
        rho = kron(spectral(basis(rng, 2), [pop, 1-pop]), projector(basis(rng, 2)[0]))
        for _segment in range(3):
            local = kron(basis(rng, 2), basis(rng, 2))
            rho = mul(mul(local, rho), adjoint(local))
            h, jumps = controlled_operators(rng, g, gamma)
            rho = evolve(rho, h, jumps, t/3)
        sys = [[rho[2*i][2*j]+rho[2*i+1][2*j+1] for j in range(2)] for i in range(2)]
        radius = math.hypot((sys[0][0]-sys[1][1]).real, 2*abs(sys[0][1]))
        x, _reset = failure_amplitude(g, gamma, t)
        gaps.append(1-(1-pop)*x*x-(1+radius)/2)
    assert min(gaps) > -1e-12
    print(f"36 independent three-stage local protocols with free rotations: "
          f"smallest gap to optimized final-system population bound {min(gaps):.7f}.")


def costate_test(rng):
    errors = []
    margins = []
    for _ in range(140):
        g, gamma = rng.uniform(.25, 2), rng.uniform(.25, 2)
        h, jumps = controlled_operators(rng, g, gamma)
        d = zeros(4)
        for l in jumps:
            d = mix(1, d, 1, mul(adjoint(l), l))
        # Extract D_S up to a scalar (which disappears from its tangent projection).
        ds = [[(d[2*i][2*j]+d[2*i+1][2*j+1])/2 for j in range(2)] for i in range(2)]
        y, v = basis(rng, 2)[0], basis(rng, 4)[0]
        alpha, beta = rng.uniform(.05, 1), rng.uniform(.05, 1)
        p = act(kron(projector(y), I2), v)
        q = [x-z for x, z in zip(v, p)]
        a, b = math.sqrt(inner(p,p).real), math.sqrt(inner(q,q).real)
        pn, qn = normalized(p), normalized(q)
        f = (beta*b-alpha*a)/(2*(alpha*a+beta*b))
        dyraw = act(ds, y)
        local_phase = inner(y, dyraw)
        dy = [f*(s-local_phase*u) for s, u in zip(dyraw, y)]
        dv = act(mix(-1j, h, -0.5, d), v)
        da, db = (gamma*alpha+g*beta)/2, -g*alpha/2
        def weighted(offset):
            yy = normalized([x+offset*z for x, z in zip(y, dy)])
            vv = [x+offset*z for x, z in zip(v,dv)]
            pp = act(kron(projector(yy), I2), vv)
            qq = [x-z for x, z in zip(vv, pp)]
            return ((alpha+offset*da)*math.sqrt(inner(qq,qq).real)
                    -(beta+offset*db)*math.sqrt(inner(pp,pp).real))
        eps = 1e-5
        numerical = (weighted(eps)-weighted(-eps))/(2*eps)
        hpq = (-1j*inner(pn,act(h,qn))).real
        predicted = ((gamma-inner(qn,act(d,qn)).real)*alpha*b/2
                     +inner(pn,act(d,pn)).real*beta*a/2
                     +(g/2-hpq)*(alpha*a+beta*b))
        margins.append(numerical)
        errors.append(abs(numerical-predicted))
    assert min(margins) > 0 and max(errors) < 1e-8
    print(f"140 independent moving-target derivatives: max absolute equation error "
          f"{max(errors):.2e}, minimum derivative {min(margins):.7f}.")


if __name__ == "__main__":
    rng = random.Random(357022)
    saturating_checks()
    random_protocols(rng)
    costate_test(rng)
    print("PASS")
