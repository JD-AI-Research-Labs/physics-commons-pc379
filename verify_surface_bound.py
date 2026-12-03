"""Finite three-site full-pair-data optimization with exact primal and dual certificates."""
from fractions import Fraction


def line_absorption(count):
    power = 4 ** (count * count)
    return Fraction(3 * (power - 1), 4 * power - 1)


def lagrange_value(nodes, count):
    value = Fraction(0)
    for node in nodes:
        term = line_absorption(node)
        for other in nodes:
            if other != node:
                term *= Fraction(count - other, node - other)
        value += term
    return value


def expectation(law, observable):
    return sum(prob * observable(count) for count, prob in enumerate(law))


def verify():
    even = [Fraction(1, 4), 0, Fraction(3, 4), 0]
    odd = [0, Fraction(3, 4), 0, Fraction(1, 4)]
    for law in [even, odd]:
        assert sum(law) == 1
        assert expectation(law, lambda k: k) == Fraction(3, 2)
        assert expectation(law, lambda k: k * (k - 1)) == Fraction(3, 2)
    for count in range(4):
        lower = lagrange_value((0, 1, 2), count)
        upper = lagrange_value((1, 2, 3), count)
        value = line_absorption(count)
        assert lower <= value <= upper
        print(f'count {count}: lower {str(lower):15s}  response {str(value):15s}  upper {upper}')
    minimum = expectation(even, line_absorption)
    maximum = expectation(odd, line_absorption)
    for law in [even, odd]:
        assert expectation(law, lambda k: lagrange_value((0, 1, 2), k)) == minimum
        assert expectation(law, lambda k: lagrange_value((1, 2, 3), k)) == maximum
    assert minimum < maximum
    print(f'sharp lower {minimum} = {float(minimum):.10f}')
    print(f'sharp upper {maximum} = {float(maximum):.10f}')
    print('All shapes, all pair moments and both supporting quadratics checked exactly.')


if __name__ == '__main__':
    verify()
