"""Rational checks for the determinant response at the correlation edge."""
from fractions import Fraction as Q
from math import comb, factorial, prod
from random import Random


def cross_moments():
    # For integer gamma shape a at x, the upper moment of order j has
    # a common exp(-x) factor. Products of two upper moments cancel.
    count = 0
    for a in range(2, 19):
        for x in (Q(1, 21), Q(3, 5), Q(a-1), Q(a), Q(a+1), Q(3*a), Q(101)):
            def moment(j):
                return Q(factorial(a+j-1), factorial(a-1))

            def tail(j):
                return moment(j)*sum(x**i/factorial(i) for i in range(a+j))

            def cross(j, k):
                return moment(j)*tail(k)-moment(k)*tail(j)

            mass = x**a/factorial(a-1)
            assert cross(0, 1) == mass
            assert cross(0, 2) == mass*(x+a+1)
            assert cross(-1, 1) == mass*(x+a)/(x*(a-1))
            assert 0 < 2*x/(x+a+1) <= (x+a)/(2*(a-1))
            count += 1
    return count


def beta_check():
    # For two columns, (root-1)^2 is Beta(1/2,(n-1)/2). Multiplying by
    # det(C)^m = (1-(root-1)^2)^m must shift the degree by 2m.
    count = 0
    for n in range(2, 21):
        def moment(j, df):
            return prod((Q(2*i+1, 2*i+df) for i in range(j)), start=Q(1))

        for m in range(1, 8):
            def tilted(k):
                return sum((-1)**i*comb(m, i)*moment(k+i, n) for i in range(m+1))
            # One pair contributes 2*rho^2 to the trace. Its covariance
            # with L is the derivative at zero of 2/(n+2m).
            pair_var = 4*(moment(2, n)-moment(1, n)**2)
            pair_cov = Q(-4, n*n)
            assert -pair_cov/pair_var == Q(n+2, 2*(n-1))
            for k in range(1, 6):
                assert tilted(k) == tilted(0)*moment(k, n+2*m)
                assert tilted(k) != tilted(0)*moment(k, n+m)
                count += 1
    return count


def deficit_and_slope():
    rng = Random(4891)
    count = 0
    for r in (Q(1, 5), Q(1, 2), Q(2, 3), Q(4, 5), Q(1)):
        g = r*r
        b = (1+r)**2
        kappa = r*(1+r)
        assert 2*kappa - 4*b*r/(2*(1+r)) == 0
        # Sum the responses of the first m-1 nonconstant trace modes.
        for m in range(2, 29):
            partial = sum(-2*b*(-1)**(j+1)*r**(j-1) for j in range(2, m+1))
            assert partial == 2*kappa*(1-(-r)**(m-1))
            if r == 1:
                assert partial in (0, 8)
        for rep in range(1, 22):
            p, n = rep*r.numerator**2, rep*r.denominator**2
            if p < 2:
                continue
            z = [Q(rng.randrange(-101, 102), 101) for _ in range(p)]
            size = sum(t*t for t in z)
            assert size > 0
            near = sum(x*y for x, y in zip(z, z[1:]))
            position = sum(Q(i, n)*x*x for i, x in enumerate(z))
            diagonal = [1] + [1+g-Q(2*i, n) for i in range(1, p)]
            # The deficit identity needs only that the off-diagonal entries
            # lie between zero and r, so try unrelated rational choices.
            e = [Q(0)]+[r*Q(rng.randrange(101), 100) for _ in range(p-1)]+[Q(0)]
            ray = sum(t*x*x for t, x in zip(diagonal, z))
            ray += 2*sum(e[i]*z[i-1]*z[i] for i in range(1, p))
            loss = g*z[0]**2+2*position
            loss += sum(e[i]*(z[i]-z[i-1])**2 for i in range(1, p))
            loss += sum((2*r-e[i]-e[i+1])*z[i]**2 for i in range(p))
            assert b*size-ray == loss >= 2*position
            assert 0 <= size-near <= loss/r
            # The first-order raw increment is size + r*near. Restoring
            # normalization subtracts the old Rayleigh quotient.
            assert size+r*near-ray+kappa*size == loss-r*(size-near)
            count += 1
    return count


if __name__ == "__main__":
    print(f"Determinant response: {cross_moments()} gamma crossings, "
          f"{beta_check()} exact tilts, {deficit_and_slope()} signed deficit tests")
