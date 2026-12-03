"""Cone-dependent absorption in reciprocal multiport temporal coupled modes."""

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigvalsh, solve_continuous_lyapunov

pi = np.pi
H = np.array([[0.15, 0.39], [0.39, 0.87]])
W = np.array([[0.83, 0.48, 0.12], [-0.31, 0.67, 0.53]])
I = np.eye(2)
LOSS = np.array([[0.19, 0.04], [0.04, 0.27]])
RAD = W @ W.T
WI = W[:, :1]
PORT = WI @ WI.T


def pencil_log(loss, port):
    total = loss + RAD
    zmat = np.block([[H - 1j * total, -2j * port],
                     [2j * loss, H + 1j * total]])
    zeros = np.linalg.eigvals(zmat)
    return 2 * pi * (np.trace(total) - sum(abs(zeros.imag)) / 2)


def survival(omega, loss, chosen):
    d = 1j * (H - omega * I) + RAD + loss
    scatter = np.eye(W.shape[1]) - 2 * W.T @ np.linalg.solve(d, W)
    columns = scatter[:, :chosen]
    return columns.conj().T @ columns


def integrate(function):
    value, error = quad(function, -np.inf, np.inf, epsabs=2e-10, limit=200)
    assert error < 1e-7
    return value


def main():
    all_log = pencil_log(LOSS, RAD)
    port_log = pencil_log(LOSS, PORT)
    integral = integrate(lambda w: -np.linalg.slogdet(survival(w, LOSS, 1))[1])
    full_integral = integrate(lambda w: -np.linalg.slogdet(survival(w, LOSS, 3))[1])
    branch_cap = max(eigvalsh(PORT, RAD))
    assert abs(integral - port_log) < 2e-9 and abs(full_integral - all_log) < 2e-9
    assert port_log <= branch_cap * all_log <= 4 * pi * branch_cap * np.trace(LOSS)
    print(f"Two noncommuting resonances, three ports, one illuminated")
    print(f"  log area     det-root {port_log:.10f}, scattering integration {integral:.10f}")
    print(f"  all-port log det-root {all_log:.10f}, scattering integration {full_integral:.10f}")
    print(f"  operator branching cap {branch_cap:.8f}, port log bound {branch_cap*all_log:.10f}")

    generator = RAD + LOSS + 1j * H
    gramian = solve_continuous_lyapunov(generator, PORT)
    exact_area = 8 * pi * np.trace(LOSS @ gramian).real
    direct_area = integrate(lambda w: 1 - survival(w, LOSS, 1)[0, 0].real)
    assert abs(exact_area - direct_area) < 2e-9
    print(f"  absorption area Lyapunov {exact_area:.10f}, scattering integration {direct_area:.10f}")
    b = 2 * solve_continuous_lyapunov(RAD + 1j * H, PORT)
    slope = 4 * pi * np.trace(LOSS @ b).real
    print(f"  weak material-loss slope {slope:.10f}")
    for scale in [1e-2, 1e-4]:
        value = pencil_log(scale * LOSS, PORT) / scale
        print(f"    projected log area / loss scale {scale:g}: {value:.10f}")
    assert abs(pencil_log(1e-4*LOSS, PORT)/1e-4 - slope) < 5e-4

    n, alpha_d, sine_i, sine_e, branch = 2., .02, .5, 1., .8
    maximum = 4*n*n/sine_i**2
    uniform = 4*n*n/sine_e**2
    hexagonal = 8*pi*n*n/(np.sqrt(3)*(sine_i+sine_e)**2)
    g = maximum * alpha_d / (4*pi)  # comb spacing is one
    radiative = 1.
    def bright_survival(t):
        sine = np.sin(pi*t)**2
        return ((sine + np.sinh(pi*(radiative-g))**2) /
                (sine + np.sinh(pi*(radiative+g))**2))
    actual = quad(lambda t: branch*(1-bright_survival(t)), 0, 1)[0]
    projected_log = quad(lambda t: -np.log(1-branch*(1-bright_survival(t))), 0, 1)[0]
    unif_abs, hex_abs = (1-np.exp(-a*alpha_d) for a in (uniform, hexagonal))
    assert max(unif_abs, hex_abs) < actual <= 1-np.exp(-projected_log) + 1e-14
    assert projected_log <= branch*maximum*alpha_d
    print("Reciprocal bright-channel comb, both cones and polarizations normalized")
    print(f"  F_inc={maximum:.6f}, F_iso={uniform:.6f}, F_hex={hexagonal:.6f}")
    print(f"  actual absorptance {actual:.9f}; isotropic {unif_abs:.9f}, hexagonal {hex_abs:.9f}")
    print(f"  Jensen envelope from actual projected log {1-np.exp(-projected_log):.9f}")
    print(f"  fraction required to beat both in flat-comb limit: "
          f"{max(unif_abs,hex_abs)/(1-np.exp(-maximum*alpha_d)):.8f}")


if __name__ == "__main__":
    main()
