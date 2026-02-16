
# This code is my own work. I used ChatGPT for guidance on function setup and formatting.

import math
import NumericalMethods as NM


def fn1(x):
    """Equation 1: x - 3*cos(x) = 0."""
    return x - 3.0 * math.cos(x)


def fn2(x):
    """Equation 2: cos(2x) * x^3 = 0."""
    return math.cos(2.0 * x) * (x ** 3)


def main():
    # (1) x - 3cos(x) = 0 with x0=1, x1=2, maxiter=5, xtol=1e-4
    r1 = NM.Secant(fn1, 1.0, 2.0, maxiter=5, xtol=1e-4)
    print('r1=', r1[0], "in", r1[1], 'iterations')

    # (2) cos(2x) * x^3 = 0 with x0=1, x1=2, maxiter=15, xtol=1e-8
    r2 = NM.Secant(fn2, 1.0, 2.0, maxiter=15, xtol=1e-8)
    print('r2=', r2[0], "in", r2[1], 'iterations')

    # (3) cos(2x) * x^3 = 0 with x0=1, x1=2, maxiter=3, xtol=1e-8
    r3 = NM.Secant(fn2, 1.0, 2.0, maxiter=3, xtol=1e-8)
    print('r3=', r3[0], "in", r3[1], 'iterations')


if __name__ == "__main__":
    main()
