"""Exact finite algebra checks, not a proof of the random-operator estimates."""

import sympy as sp
from functools import lru_cache


def check_gaussian_equations():
    sites = sp.symbols('site0:3', real=True)
    potential = sp.diag(*sites)
    identity = sp.eye(3)
    hopping = sp.ones(3) - identity
    velocity = sp.I * sp.Matrix([[0, 1, -1], [-1, 0, 1], [1, -1, 0]])
    free = (hopping - sp.I * identity).inv()

    @lru_cache(None)
    def mean(expression):
        result = 0
        for powers, coefficient in sp.Poly(expression, *sites).terms():
            if all(power % 2 == 0 for power in powers):
                result += coefficient * sp.prod(sp.factorial2(power - 1) for power in powers)
        return sp.expand(result)

    def diagonal(matrix):
        return sp.diag(*matrix.diagonal())

    def zero(matrix):
        assert matrix.applyfunc(sp.expand) == sp.zeros(3)

    order = 4
    series = [free]
    for degree in range(order):
        series.append((-free * potential * series[-1]).applyfunc(sp.expand))
    currents = []
    for degree in range(order + 1):
        current = sum((series[left] * velocity * series[degree-left].H
                       for left in range(degree+1)), sp.zeros(3)).applyfunc(sp.expand)
        currents.append(current)
        zero(diagonal(current.applyfunc(mean)))
        single = (hopping - sp.I * identity) * series[degree].applyfunc(mean)
        pair = (hopping - sp.I * identity) * current.applyfunc(mean)
        pair -= velocity * series[degree].H.applyfunc(mean)
        if degree == 0:
            single -= identity
        for left in range(degree - 1):
            right = degree - 2 - left
            single -= (diagonal(series[left]) * series[right]).applyfunc(mean)
            pair -= (diagonal(series[left]) * currents[right]
                     + diagonal(currents[left]) * series[right].H).applyfunc(mean)
        zero(single)
        zero(pair)
    print('PASS: independent Gaussian moments through degree four, uncentered (5),(7), parity')


def check_ward():
    hopping = sp.Matrix([[0, 1, 0, 1], [1, 0, 1, 0], [0, 1, 0, 1], [1, 0, 1, 0]])
    position = sp.diag(0, 1, 2, 4)

    def derivative(matrix):
        return -sp.I * (position * matrix - matrix * position)

    velocity = derivative(hopping)
    eta = sp.Rational(2, 7)
    resolvent = (hopping + sp.diag(2, -1, 3, 5) - sp.I * eta * sp.eye(4)).inv()
    current = resolvent * velocity * resolvent.H
    mixed = sp.trace(velocity * current)
    same = sp.trace(velocity * resolvent * velocity * resolvent)
    moment = sp.trace(derivative(resolvent).H * derivative(resolvent))
    assert sp.expand(moment - sp.trace(current.H * current)) == 0
    assert sp.expand(2 * eta**2 * moment - sp.re(sp.expand(mixed - same))) == 0
    assert sp.expand(same - sp.trace(derivative(velocity) * resolvent)) == 0
    print('PASS: nonuniform exact resolvent, Ward, commutator, same-sign trace')


def check_powers():
    coupling, ratio, scaled = sp.symbols('lambda Q Y', positive=True)
    eta = coupling**2 / ratio
    weight = sp.solve(sp.Eq(sp.Symbol('w') * sp.Rational(3, 14)
                            + (1-sp.Symbol('w')) / 2, sp.Rational(1, 4)))[0]
    kinetic = coupling**(-2+weight)
    column = kinetic * coupling**2 / sp.sqrt(eta)
    fluctuation = coupling * column**2
    root = scaled / (coupling * eta)
    gradient_b = coupling * column * kinetic * (1/sp.sqrt(eta) + coupling**2 * root)
    gradient_c = coupling * column * kinetic * ratio / coupling
    errors = [coupling**2 / coupling * fluctuation / sp.sqrt(eta),
              coupling**4 / coupling**3 * fluctuation / sp.sqrt(eta),
              coupling**4 / coupling * fluctuation * root,
              coupling**4 * gradient_b * gradient_c]
    thresholds = []
    for error in errors:
        for term in sp.Add.make_args(sp.expand(error)):
            powers = term.as_powers_dict()
            assert powers[scaled] <= 1
            thresholds.append(powers[coupling] / powers[ratio])
    assert thresholds[0] == sp.Rational(1, 2)
    assert min(thresholds) == sp.Rational(3, 8)
    print('PASS: normalized errors', [sp.expand(error) for error in errors])
    print('PASS: individual thresholds', thresholds)
    rate, time, density_ratio = sp.symbols('rate time density_ratio', positive=True)
    coefficient = sp.solve(sp.Eq(2 * sp.pi * sp.Symbol('coef') * sp.integrate(
        time * sp.exp(-2 * rate * time), (time, 0, sp.oo)), density_ratio / (2 * rate**2)),
        sp.Symbol('coef'))[0]
    assert coefficient == density_ratio / sp.pi
    print('PASS: Laplace coefficient', coefficient)


if __name__ == '__main__':
    check_gaussian_equations()
    check_ward()
    check_powers()
