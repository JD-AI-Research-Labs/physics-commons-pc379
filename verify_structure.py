"""Verify the angular and annular-spectrum bounds using the standard library."""

import math


def arc_fraction(b, q, radius):
    if b + q <= radius:
        return 1.0
    if abs(b - q) >= radius:
        return 0.0
    return math.acos((b*b + q*q - radius*radius)/(2*b*q)) / math.pi


def disk_intersection(distance, radius, other):
    """Area common to two disks, evaluated as two circular segments."""
    if distance >= radius + other:
        return 0.0
    if distance <= abs(radius - other):
        return math.pi * min(radius, other)**2
    axis = (distance**2 + radius**2 - other**2) / (2*distance)
    remaining = distance - axis
    height = math.sqrt(max(0.0, radius**2 - axis**2))
    return (radius**2 * math.acos(axis/radius)
            + other**2 * math.acos(remaining/other) - distance*height)


def disk_rate(b, qlo, qhi, radius):
    outer = disk_intersection(b, qhi, radius)
    inner = disk_intersection(b, qlo, radius)
    return (outer - inner) / (math.pi*(qhi**2 - qlo**2))


def directional_ratio(n, p, qlo, qhi, delta, nr=12, nphi=384):
    """Average h_n(p+q)/(delta+H_e) over a uniform two-dimensional annulus."""
    total = 0.0
    for j in range(nr):
        q = math.sqrt(qlo**2 + (qhi**2-qlo**2)*(j+0.5)/nr)
        for l in range(nphi):
            phi = 2*math.pi*(l+0.5)/nphi
            b = math.sqrt(p**2 + q**2 + 2*p*q*math.cos(phi))
            if b >= n:
                continue
            rate = disk_rate(b, qlo, qhi, 1)
            total += 1 / (2*n*math.sqrt(n**2-b**2)*(delta+rate))
    return total / (nr*nphi)


def check_geometry():
    count = 32768
    for b, q, radius in [(0, 0.2, 0.4), (1.3, 1.22, 0.05),
                          (1.5, 1.48, 0.05), (1.0, 0.8, 1.1)]:
        numerical = sum(b*b + q*q - 2*b*q*math.cos(2*math.pi*(j+0.5)/count)
                        <= radius**2 for j in range(count)) / count
        assert abs(numerical - arc_fraction(b, q, radius)) <= 2/count
    b = 1.25
    rings = [(1.15, .3), (1.23, .6), (1.5, .1)]
    eta = .003
    small = sum(weight*arc_fraction(b, q, .12) for q, weight in rings)
    large = sum(weight*arc_fraction(b, q, 1.0) for q, weight in rings)
    shell_best = max(arc_fraction(b, q, .12)/(eta+arc_fraction(b, q, 1.0))
                     for q, _ in rings)
    assert small/(eta+large) <= shell_best <= .12
    print(f"Three-shell branching {small/(eta+large):.8f}, best individual shell "
          f"{shell_best:.8f}, guided universal bound 0.12000000")
    print(f"Angular fractions independently counted with {count} directions.")


def check_band(n, i, qlo, qhi, slo, shi):
    delta = 1e-4
    transfer_min, transfer_max = qlo/shi, qhi/slo
    bmin, bmax = transfer_min-i, transfer_max+i
    assert 1 < bmin < bmax < n
    emission_cap = 2*math.asin(1/(2*math.sqrt(bmin*transfer_min))) / math.pi
    bound = 1 / (2*n*math.sqrt(n*n-bmin*bmin)*(delta+emission_cap))
    periodic = 2*math.pi/(math.sqrt(3)*(1+i)**2)
    assert bound > max(periodic, 1)
    values = []
    for step in range(7):
        k = slo + (shi-slo)*step/6
        for p in (0.0, i/3, 2*i/3, i):
            values.append(directional_ratio(n, p, qlo/k, qhi/k, delta))
    assert min(values) > bound
    print(f"n={n:g}, sin(theta_i)={i:g}, fractional bandwidth={shi-slo:.2f}")
    # Round printed interval boundaries outwards.
    left = math.floor(bmin * 10**9) / 10**9
    right = math.ceil(bmax * 10**9) / 10**9
    cap = math.ceil(emission_cap * 10**9) / 10**9
    assert left <= bmin < bmax <= right and emission_cap <= cap
    print(f"  b in [{left:.9f}, {right:.9f}], escape branching <= {cap:.9f}")
    print(f"  F/F_iso analytic floor {math.floor(bound * 10**8) / 10**8:.8f}, periodic benchmark {periodic:.8f}")
    print(f"  independent disk-area integration, 28 samples: [{min(values):.8f}, "
          f"{max(values):.8f}]")


if __name__ == "__main__":
    check_geometry()
    check_band(1.25, .01, 1.220, 1.221, .985, 1.015)
    check_band(1.10, .002, 1.064, 1.0647, .97, 1.03)
