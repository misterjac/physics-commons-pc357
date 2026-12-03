"""Reproduce the qubit measurement bound and attaining causal instruments."""

import math
import random


IDENTITY = ((1, 0), (0, 1))
PAULIS = (((0, 1), (1, 0)), ((0, -1j), (1j, 0)), ((1, 0), (0, -1)))


def combine(a, u, b, v):
    return tuple(tuple(a * x + b * y for x, y in zip(ur, vr)) for ur, vr in zip(u, v))


def multiply(u, v):
    return tuple(tuple(sum(u[i][k] * v[k][j] for k in range(2))
                       for j in range(2)) for i in range(2))


def adjoint(u):
    return tuple(tuple(u[j][i].conjugate() for j in range(2)) for i in range(2))


def trace(u):
    return u[0][0] + u[1][1]


def determinant(u):
    return u[0][0] * u[1][1] - u[0][1] * u[1][0]


def unitary(rng):
    components = [rng.gauss(0, 1) for _ in range(4)]
    norm = math.sqrt(sum(x * x for x in components))
    a, b, c, d = (x / norm for x in components)
    return ((a + 1j * b, c + 1j * d), (-c + 1j * d, a - 1j * b))


def branch(k, rho):
    output = multiply(multiply(k, rho), adjoint(k))
    probability = trace(output).real
    conditional = combine(1 / probability, output, 0, IDENTITY)
    return probability, conditional


def radius(rho):
    return math.sqrt(max(0, 1 - 4 * determinant(rho).real))


def fixed_radius_x(r):
    return combine(0.5, IDENTITY, r / 2, PAULIS[0])


def random_instrument_check():
    rng = random.Random(357)
    for _ in range(600):
        x, y = rng.random(), rng.random()
        k0 = multiply(unitary(rng), ((math.sqrt(x), 0), (0, math.sqrt(y))))
        k1 = multiply(unitary(rng), ((math.sqrt(1-x), 0), (0, math.sqrt(1-y))))
        mix = unitary(rng)
        ks = [combine(a, k0, b, k1) for a, b in mix]
        detsum = sum(abs(determinant(k)) for k in ks)
        fidelity = sum(abs(trace(k)) ** 2 for k in ks) / 4
        assert detsum >= 2 * fidelity - 1 - 1e-14
        reference = fixed_radius_x(rng.random())
        branches = [branch(k, reference) for k in ks]
        total = sum(p * math.sqrt(max(0, determinant(rho).real)) for p, rho in branches)
        assert abs(total - detsum * math.sqrt(determinant(reference).real)) < 3e-13
        (p, r), (q, s) = branches
        assert abs(p + q - 1) < 1e-14
        coarse = combine(p, r, q, s)
        assert math.sqrt(determinant(coarse).real) >= total - 1e-14
    print("600 nonnormal instruments, complex probe rotations and coarse outcomes passed.")


def collision_limit(gamma, nu, horizon, start):
    k = 4*gamma + 2*nu
    exact = math.sqrt(math.exp(-k*horizon)*start**2
                      + 4*gamma*(-math.expm1(-k*horizon))/k) if k else start
    errors = []
    for steps in (16, 64, 256, 1024):
        dt = horizon / steps
        angle = math.acos(math.exp(-2 * gamma * dt)) / 2
        # Probe starts in |0>, joint coupling exp(-i angle Z tensor Y),
        # projective readout of the probe in the X basis.
        pair = [combine(math.cos(angle)/math.sqrt(2), IDENTITY,
                        sign*math.sin(angle)/math.sqrt(2), PAULIS[2]) for sign in (-1, 1)]
        eta = math.exp(-nu * dt)
        r = start
        for _ in range(steps):
            output = []
            for kraus in pair:
                p, conditional = branch(kraus, fixed_radius_x(r))
                assert abs(p - 0.5) < 1e-13
                depolarized = combine(eta, conditional, (1-eta)/2, IDENTITY)
                output.append(radius(depolarized))
            assert abs(output[0]-output[1]) < 1e-12
            r = output[0]
        errors.append(abs(r-exact))
    if nu and gamma:
        assert errors[-1] < errors[0]/40 and errors[-1] < 0.001
    else:
        assert max(errors) < 1e-11
    print(f"gamma={gamma:g} nu={nu:g} T={horizon:g} r0={start:g}: R={exact:.9f}; "
          f"errors at 16/1024 causal slices {errors[0]:.2e}/{errors[-1]:.2e}.")


def delayed_detector():
    rho = ((0.60, 0.17+0.12j), (0.17-0.12j, 0.40))
    average = ((0, 0), (0, 0))
    total = 0
    for axis in PAULIS:
        for sign in (-1, 1):
            k = combine(1/(2*math.sqrt(3)), IDENTITY, sign/(2*math.sqrt(3)), axis)
            p, conditional = branch(k, rho)
            assert abs(determinant(conditional)) < 1e-15
            total += p
            average = combine(1, average, p, conditional)
    assert abs(total - 1) < 1e-14 and abs(radius(average) - radius(rho)/3) < 1e-14
    print("Delayed collective output: six pure branches, average Bloch shrinkage exactly 1/3.")


def norm_squared(v):
    return sum(z*z for z in v)


def optimal_noise_radius(scales, displacement, r):
    """Trust-region solution for a diagonal affine map, including the hard case."""
    spectrum = [s*s for s in scales]
    top = max(spectrum)
    bias = [s*z for s, z in zip(scales, displacement)]
    if not r:
        return math.sqrt(norm_squared(displacement)), False
    has_top_bias = any(abs(t) > 1e-14 for t, a in zip(bias, spectrum) if a == top)
    v = [0 if a == top else t/(top-a) for t, a in zip(bias, spectrum)]
    hard = not has_top_bias and norm_squared(v) <= r*r
    if hard:
        v[spectrum.index(top)] = math.sqrt(max(0, r*r-norm_squared(v)))
    else:
        low, high = top, top + math.sqrt(norm_squared(bias))/r + 1
        for _ in range(75):
            trial = (low+high)/2
            if trial == top:
                break
            if sum((t/(trial-a))**2 for t, a in zip(bias, spectrum)) > r*r:
                low = trial
            else:
                high = trial
        v = [t/(high-a) for t, a in zip(bias, spectrum)]
    return math.sqrt(norm_squared([s*x+z for s, x, z in zip(scales, v, displacement)])), hard


def arbitrary_noise():
    # Compose two thermal qubit channels with different damping axes.
    e1, e2 = 0.56, 0.72
    scales = [e2*math.sqrt(e1), math.sqrt(e1*e2), e1*math.sqrt(e2)]
    angular_grid = [(math.sin(i*math.pi/80)*math.cos(j*math.pi/80),
                     math.sin(i*math.pi/80)*math.sin(j*math.pi/80), math.cos(i*math.pi/80))
                    for i in range(81) for j in range(160)]
    hard_cases = 0
    worst = 0
    for thermal_z, thermal_x in [(0.23, 0.31), (0.65, 0.51), (0, 0)]:
        displacement = [(1-e2)*thermal_x, 0, math.sqrt(e2)*(1-e1)*thermal_z]
        potential = []
        for i in range(101):
            c = i/100
            r = math.sqrt(1-c*c)
            optimum, hard = optimal_noise_radius(scales, displacement, r)
            hard_cases += int(hard)
            potential.append(math.sqrt(1-optimum**2))
            if i % 20 == 0:
                brute = max(math.sqrt(norm_squared([s*r*n+z for s, n, z
                                                    in zip(scales, axis, displacement)]))
                            for axis in angular_grid)
                assert -1e-12 < optimum-brute < 2e-4
                worst = max(worst, optimum-brute)
        assert all(y-x >= -1e-13 for x, y in zip(potential, potential[1:]))
        assert all(x-2*y+z >= -2e-13 for x, y, z
                   in zip(potential, potential[1:], potential[2:]))
    print(f"Affine noise convexity: 303 radii, {hard_cases} hard cases; angular-grid gap {worst:.2e}.")
    gamma, kappa, equilibrium, horizon = .3, 1.7, .45, 1.8
    ratesum = 4*gamma + kappa
    steady = (4*gamma+kappa*equilibrium**2)/ratesum
    start = .65
    exact = math.sqrt(steady + (start**2-steady)*math.exp(-ratesum*horizon))
    for steps in (64, 1024):
        dt = horizon/steps
        eta = math.exp(-kappa*dt)
        c_multiplier = math.exp(-2*gamma*dt)
        r = start
        for _ in range(steps):
            output, _ = optimal_noise_radius([math.sqrt(eta), math.sqrt(eta), eta],
                                             [0, 0, (1-eta)*equilibrium], r)
            r = math.sqrt(1-(1-output**2)*c_multiplier**2)
        if steps == 64:
            coarse_error = abs(r-exact)
    assert abs(r-exact) < coarse_error/10 and abs(r-exact) < .001
    print(f"Thermal noise: exact R={exact:.9f}, steady R={math.sqrt(steady):.9f}, "
          f"1024-slice error {abs(r-exact):.2e}.")


if __name__ == "__main__":
    random_instrument_check()
    for params in [(1, 0, 0.7, 0), (0.60, 0.35, 1.7, 0.20),
                   (0.25, 1.25, 1.3, 1), (0, 0.5, 1.3, 0.7)]:
        collision_limit(*params)
    delayed_detector()
    arbitrary_noise()
    print("PASS")
