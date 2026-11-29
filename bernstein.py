import itertools
import math
from fractions import Fraction as F
import sympy as sp


def bernstein(expression, variables, box, degrees=None):
    z = sp.symbols("z:" + str(len(variables)))
    substitutions = {x: sp.Rational(a) + sp.Rational(b-a)*t
                     for x, t, (a, b) in zip(variables, z, box)}
    polynomial = sp.Poly(expression.subs(substitutions, simultaneous=True).expand(), *z)
    degrees = degrees or tuple(max(0, int(polynomial.degree(x))) for x in z)
    table = {}
    terms = polynomial.terms()
    for index in itertools.product(*(range(d+1) for d in degrees)):
        value = F(0)
        for powers, coefficient in terms:
            if all(p <= i for p, i in zip(powers, index)):
                weight = F(coefficient)
                for i, p, degree in zip(index, powers, degrees):
                    weight *= F(math.comb(i, p), math.comb(degree, p))
                value += weight
        table[index] = value
    return table, tuple(degrees)


def split_table(table, degree, axis):
    low, high = {}, {}
    others = [a for a in range(len(degree)) if a != axis]
    for fixed in itertools.product(*(range(degree[a]+1) for a in others)):
        def key(i):
            result = [0] * len(degree)
            result[axis] = i
            for a, value in zip(others, fixed):
                result[a] = value
            return tuple(result)

        values = [table[key(i)] for i in range(degree[axis]+1)]
        left, right = [values[0]], [values[-1]]
        while len(values) > 1:
            values = [(a+b)/2 for a, b in zip(values, values[1:])]
            left.append(values[0])
            right.append(values[-1])
        for i, value in enumerate(left):
            low[key(i)] = value
        for i, value in enumerate(reversed(right)):
            high[key(i)] = value
    return low, high
