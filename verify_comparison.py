"""Cross-check physical coupled-bath controls by direct master-equation evolution."""

from math import atan2, cos, exp, pi, sin, sqrt


def clock_parameters(g, gamma, duration):
    if gamma == 0:
        return 0.0, g / 2
    if (g + gamma / 2) * duration >= pi:
        return gamma / 2, (g + gamma / 2) / 2
    if g == 0 and gamma * duration <= 4:
        return gamma, 0.0
    # In the upper half of the u interval write u=gamma(1+cos phi)/2.
    # Stationarity of log failure gives phi=gT/2+(gamma T/4)sin phi.
    low, high = 0.0, pi / 2
    for _ in range(90):
        phi = (low + high) / 2
        if phi - g * duration / 2 - gamma * duration * sin(phi) / 4 >= 0:
            high = phi
        else:
            low = phi
    u = gamma * (1 + cos((low + high) / 2)) / 2
    return u, (g + sqrt(u * (gamma - u))) / 2


def rk4(fun, initial, end, steps=500):
    state = list(initial)
    dt = end / steps
    for n in range(steps):
        t = n * dt
        a = fun(t, state)
        b = fun(t + dt / 2, [v + dt*x/2 for v, x in zip(state, a)])
        c = fun(t + dt / 2, [v + dt*x/2 for v, x in zip(state, b)])
        d = fun(t + dt, [v + dt*x for v, x in zip(state, c)])
        state = [v + dt*(w + 2*x + 2*y + z)/6
                 for v, w, x, y, z in zip(state, a, b, c, d)]
    return state


def failure_from_joint_equation(g, gamma, u, omega, t):
    def slope(time, rho):
        angle = omega * time
        lb = sqrt(u) * cos(angle) + sqrt(gamma - u) * sin(angle)
        lt = sqrt(u) * sin(angle) - sqrt(gamma - u) * cos(angle)
        db, dt, dc = lb**2, lt**2, lb * lt
        b, target, c, _ = rho
        return (-g*c - db*b - dc*c,
                g*c - dt*target - dc*c,
                (g*(b-target) - gamma*c - dc*(b+target))/2,
                db*b + dt*target + 2*dc*c)
    if omega:
        t = min(t, pi/(2*omega))
    b, target, _, absorbed = rk4(slope, (1.0, 0.0, 0.0, 0.0), t)
    assert abs(b+target+absorbed-1) < 2e-13
    return b


def main():
    print("Joint jump controlled by physical rotating weights")
    for g, gamma, time in [(0, 1, 2), (0, 1, 5), (0, 1, 7), (0.8, 0, 1),
                           (0.8, 1, 0.3), (0.8, 1, 2), (2, 0.5, 2)]:
        u, omega = clock_parameters(g, gamma, time)
        optimum = exp(-u*time)*cos(min(omega*time, pi/2))**2
        brute = min(exp(-gamma*k*time/5000) *
                    cos(min(time*(g+gamma*sqrt(k/5000*(1-k/5000)))/2, pi/2))**2
                    for k in range(5001))
        numeric = failure_from_joint_equation(g, gamma, u, omega, time)
        assert abs(optimum - numeric) < 1e-9
        assert -1e-12 <= brute - optimum < 3e-7
        print(f"g={g:3.1f} gamma={gamma:3.1f} T={time:4.1f}"
              f"  failure={optimum:.9f}  GKSL error={abs(numeric - optimum):.2e}")
    g, gamma = 1.0, 0.8
    # Local-only contact: independent quadrature of the conditional-angle time.
    nodes = 600
    h = pi/(2*nodes)
    angle_rates = [1 / (g/2 + gamma*sin(2*k*h)/4) for k in range(nodes+1)]
    integral = h/3 * (angle_rates[0] + angle_rates[-1]
                      + 4*sum(angle_rates[1:-1:2]) + 2*sum(angle_rates[2:-1:2]))
    decay = gamma/4
    frequency = sqrt((g/2)**2 - decay**2)
    time = atan2(frequency, decay)/frequency
    assert abs(integral-time) < 1e-10
    def local_slope(_, state):
        x, y = state
        return (-gamma*x/2 - g*y/2, g*x/2)
    x, y = rk4(local_slope, (1.0, 0.0), time)
    assert abs(x) < 1e-10 and 0 < y < 1
    assert pi/(g+gamma/2) < time < pi/g
    fm_at_pure = (1 + sqrt(1 - exp(-4*gamma*time)))/2
    early = 0.01
    fm_early = (1 + sqrt(1 - exp(-4*gamma*early)))/2
    x_early = exp(-decay*early)*(cos(frequency*early)
                                - decay/frequency*sin(frequency*early))
    fc_early = 1 - x_early**2/2
    x_ode, _ = rk4(local_slope, (1.0, 0.0), early)
    assert abs(x_early-x_ode) < 1e-12
    assert fc_early < fm_early < 1 and fm_at_pure < 1
    print(f"Local baths g=1 gamma=0.8: T=0.01 MBC {fm_early:.9f}"
          f" > CFC {fc_early:.9f}")
    print(f"Local baths reset time witness {time:.9f};"
          f" MBC at same time {fm_at_pure:.9f}")
    print("PASS")


if __name__ == "__main__":
    main()
