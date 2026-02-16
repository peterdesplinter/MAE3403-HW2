
# This code is my own work. I used ChatGPT for guidance on Simpson/Probability structure.

import math
import random
import copy


def GPDF(args):
    """
    Gaussian/Normal Probability Density Function

    args: tuple (x, mu, sig)
    returns: float PDF(x)
    """
    x, mu, sig = args
    if sig <= 0:
        raise ValueError("sig must be > 0")

    z = (x - mu) / sig
    return (1.0 / (sig * math.sqrt(2.0 * math.pi))) * math.exp(-0.5 * z * z)


def Simpson(fn, args, N=50):
    """
    Simpson's 1/3 Rule for numerical integration.

    fn: callback function, called as fn((x, mu, sig))
    args: tuple (mu, sig, lhl, rhl)
    N: number of subintervals (must be even; if odd, we make it even)

    returns: float approximate integral of fn from lhl to rhl
    """
    mu, sig, lhl, rhl = args

    if N <= 0:
        raise ValueError("N must be a positive integer.")
    if N % 2 != 0:
        N += 1  # Simpson requires even N

    # Handle reversed limits
    sign = 1.0
    if rhl < lhl:
        lhl, rhl = rhl, lhl
        sign = -1.0

    h = (rhl - lhl) / N

    # Endpoints
    s = fn((lhl, mu, sig)) + fn((rhl, mu, sig))

    # Interior points
    for k in range(1, N):
        xk = lhl + k * h
        if k % 2 == 1:
            s += 4.0 * fn((xk, mu, sig))
        else:
            s += 2.0 * fn((xk, mu, sig))

    area = (h / 3.0) * s
    return sign * area


def Probability(PDF, args, c, GT=True):
    """
    Compute probability using Simpson integration of a Gaussian PDF.

    PDF: callback function like GPDF; called as PDF((x, mu, sig))
    args: tuple (mu, sig)
    c: cutoff (upper limit for P(x<c))
    GT: if True return P(x>c), else return P(x<c)

    HW requirement:
      P(x<c): integrate from mu - 5*sig to c
      P(x>c): 1 - P(x<c)
    """
    mu, sig = args
    if sig <= 0:
        raise ValueError("sig must be > 0")

    lhl = mu - 5.0 * sig

    # If c is left of lhl, then P(x<c) ~ 0 and P(x>c) ~ 1
    if c <= lhl:
        return 1.0 if GT else 0.0

    p_less = Simpson(PDF, (mu, sig, lhl, c), N=200)

    # Numerical safety clamp
    if p_less < 0.0:
        p_less = 0.0
    if p_less > 1.0:
        p_less = 1.0

    if GT:
        return 1.0 - p_less
    return p_less

def Secant(fcn, x0, x1, maxiter=10, xtol=1e-5):
    """
    Purpose: use the Secant Method to find the root of fcn(x), near x0 and x1.

    Parameters
    ----------
    fcn : function
        function for which we want the root (fcn(x)=0)
    x0, x1 : float
        initial guesses near the root
    maxiter : int
        maximum number of iterations
    xtol : float
        stop if abs(x_new - x_prev) < xtol

    Returns
    -------
    (x_root, iters_used)
        tuple so hw2b.py can print root and iteration count
    """
    x_prev = float(x0)
    x_curr = float(x1)

    f_prev = fcn(x_prev)
    f_curr = fcn(x_curr)

    # If either starting point is already a root
    if f_prev == 0.0:
        return x_prev, 0
    if f_curr == 0.0:
        return x_curr, 0

    iters_used = 0
    for iters_used in range(1, maxiter + 1):
        denom = f_curr - f_prev
        if denom == 0.0:
            # Avoid division by zero; return best current estimate
            return x_curr, iters_used

        x_new = x_curr - f_curr * (x_curr - x_prev) / denom

        if abs(x_new - x_curr) < xtol:
            return x_new, iters_used

        # Shift forward
        x_prev, f_prev = x_curr, f_curr
        x_curr = x_new
        f_curr = fcn(x_curr)

    return x_curr, iters_used

def GaussSeidel(Aaug, x, Niter=15):
    """
    Gauss-Seidel method to estimate solution x to Ax=b.

    Aaug: augmented matrix [A|b], N rows and N+1 columns
    x: initial guess vector (length N)
    Niter: number of iterations

    returns: final estimated x vector (length N)
    """
    import copy
    import Gauss_Elim as GE

    # Copy matrix so we don't mutate caller data
    Awork = copy.deepcopy(Aaug)

    # Reorder rows to improve diagonal dominance
    Awork = GE.MakeDiagDom(Awork)

    n = len(Awork)
    if len(x) != n:
        raise ValueError("Initial guess x must have length N.")

    # Work with floats
    x_old = [float(v) for v in x]

    for _ in range(Niter):
        x_new = x_old[:]  # update in-place using newest values

        for i in range(n):
            a_ii = Awork[i][i]
            if a_ii == 0.0:
                raise ZeroDivisionError("Zero diagonal entry; cannot proceed.")

            # sum_{j != i} a_ij * x_j (use newest values already stored in x_new)
            s = 0.0
            for j in range(n):
                if j != i:
                    s += Awork[i][j] * x_new[j]

            b_i = Awork[i][n]
            x_new[i] = (b_i - s) / a_ii

        x_old = x_new

    return x_old


def main():
    """
    Simple sanity check:
    ∫_{-5}^{0} N(0,1) dx should be close to 0.5
    """
    a = Simpson(GPDF, (0.0, 1.0, -5.0, 0.0), N=200)
    print("Simpson sanity check (should be ~0.5):", a)


if __name__ == "__main__":
    main()
