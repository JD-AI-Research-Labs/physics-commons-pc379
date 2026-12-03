"""Sharp disorder bounds for a reciprocal multi-resonant channel model."""
import cmath
import math
import random


def comb_absorption(width, spacing_factor, loss):
    """One-period bright-channel mean, computed without small-width cancellation."""
    intrinsic_loss = -math.expm1(-spacing_factor * loss)
    radiative_loss = -math.expm1(-spacing_factor * width)
    total_loss = -math.expm1(-spacing_factor * (loss + width))
    return intrinsic_loss * radiative_loss / total_loss


def integrated_reflection(width, spacing_factor, loss, count=8192):
    internal = math.exp(-spacing_factor * loss / 2)
    coupler = math.exp(-spacing_factor * width / 2)
    terms = []
    for index in range(count):
        phase = cmath.exp(2j * math.pi * (index + 0.5) / count)
        amplitude = (coupler - internal * phase) / (1 - internal * coupler * phase)
        terms.append(1 - abs(amplitude) ** 2)
    return math.fsum(terms) / count


def interval(incident_mean, outer_mean, cap, response):
    remaining = max(0.0, 1 - outer_mean / cap)
    low = (incident_mean / cap) * response(cap)
    high = remaining * response(incident_mean / remaining) if remaining else 0.0
    return low, high


def mean_absorption(law, response):
    return math.fsum(prob * x / (x + z) * response(x + z)
                     for prob, x, z in law if x + z > 0)


def verify():
    cap = 4.0
    spacing_factor = 0.4
    loss = 1.0

    def response(width):
        return comb_absorption(width, spacing_factor, loss)

    incident_mean = outer_mean = 1.0
    low, high = interval(incident_mean, outer_mean, cap, response)
    lower_law = [(0.25, 4, 0), (0.25, 0, 4), (0.5, 0, 0)]
    upper_law = [(0.75, 4 / 3, 0), (0.25, 0, 4)]
    for law, endpoint in [(lower_law, low), (upper_law, high)]:
        assert abs(math.fsum(p * x for p, x, z in law) - incident_mean) < 1e-14
        assert abs(math.fsum(p * z for p, x, z in law) - outer_mean) < 1e-14
        assert abs(mean_absorption(law, response) - endpoint) < 1e-14
        assert abs(mean_absorption(law, lambda t: integrated_reflection(t, spacing_factor, loss))
                   - endpoint) < 1e-13

    rng = random.Random(379)
    for _ in range(500):
        weights = [rng.random() for _ in range(8)]
        total = sum(weights)
        widths = [(rng.uniform(0, cap), rng.random()) for _ in weights]
        law = [(w / total, t * fraction, t * (1 - fraction))
               for w, (t, fraction) in zip(weights, widths)]
        u = math.fsum(p * x for p, x, z in law)
        v = math.fsum(p * z for p, x, z in law)
        minimum, maximum = interval(u, v, cap, response)
        assert minimum - 1e-14 <= mean_absorption(law, response) <= maximum + 1e-14

    n = 2.0
    optical_depth = 0.00625
    incident_sine = 0.5
    escape_sine = 1.0
    f_isotropic = 4 * n ** 2 / escape_sine ** 2
    f_periodic = 8 * math.pi * n ** 2 / (math.sqrt(3) * (incident_sine + escape_sine) ** 2)
    assert abs(spacing_factor * loss - 4 * f_isotropic * optical_depth) < 1e-14
    isotropic = -math.expm1(-f_isotropic * optical_depth)
    periodic = -math.expm1(-f_periodic * optical_depth)
    deterministic = mean_absorption([(1.0, 1, 1)], response)
    assert low < isotropic < deterministic < periodic < high
    print('Group: one illuminated channel, three outer channels, gamma=1, C=4')
    for label, value in [('lower endpoint', low), ('isotropic benchmark', isotropic),
                         ('fixed widths', deterministic), ('hexagonal benchmark', periodic),
                         ('upper endpoint', high)]:
        print(f'{label:20s} A={value:.10f}  F_effective={-math.log1p(-value) / optical_depth:.6f}')
    print('Both extremizers have the same incident/outer mean widths, 1 and 1.')
    single_pass_cap = -math.expm1(-spacing_factor * cap)
    survival = math.exp(-spacing_factor * loss)

    def single_pass_response(power):
        return (1 - survival) * power / (1 - survival + survival * power)

    for width in [0.0, 0.1, 1.0, 4.0]:
        assert abs(single_pass_response(-math.expm1(-spacing_factor * width))
                   - integrated_reflection(width, spacing_factor, loss)) < 1e-13
    port_low, port_high = interval(0.24, 0.09, single_pass_cap, single_pass_response)
    assert port_low < isotropic < periodic < port_high
    print(f'Fixed single-pass power means 0.24 and 0.09: [{port_low:.10f}, {port_high:.10f}]')
    weak_low, weak_high = interval(1, 1, cap, lambda t: t / (1 + t))
    assert abs(weak_low - 1 / 5) < 1e-15 and abs(weak_high - 3 / 7) < 1e-15
    for test_loss, width, factor in [(0.1, 1, 0.2), (1, 20, 2), (10, 0.3, 2)]:
        assert abs(comb_absorption(width, factor, test_loss)
                   - integrated_reflection(width, factor, test_loss)) < 1e-13
    print('Weak-line limits: 1/5 and 3/7. Exact band integration and 500 laws passed.')


if __name__ == '__main__':
    verify()
