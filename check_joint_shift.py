"""Exact controls for joint-shift.md. No random matrix libraries required."""
from fractions import Fraction as Q
from math import comb, factorial
from random import Random


def derivative(f, x, degree):
    # Newton forward interpolation, exact for degree <= degree.
    table = [f(x+i) for i in range(degree+1)]
    out = Q()
    for k in range(1, degree+1):
        table = [b-a for a, b in zip(table, table[1:])]
        out += Q((-1)**(k-1), k)*table[0]
    return out


def determinant(a):
    if not a:
        return 1
    return sum((-1)**j*x*determinant([row[:j]+row[j+1:] for row in a[1:]])
               for j, x in enumerate(a[0]))


def oriented_flux(x, t, coefficients):
    d = len(x)
    f, jac = [], []
    for i, (c, a, b) in enumerate(coefficients):
        # Symmetric b gives a quadratic displacement with Hessian 2b.
        disp = c+sum(x[j]*(a[j]+sum(b[j][k]*x[k] for k in range(d)))
                     for j in range(d))
        f.append(x[i]+t*disp)
        jac.append([int(i == j)+t*(a[j]+2*sum(v*y for v, y in zip(b[j], x)))
                    for j in range(d)])
    return f, jac


def piola_case(x, t, coeff):
    d = len(x)

    def test(y):
        return 1+y[0]*y[-1]**2+sum((i+1)*v for i, v in enumerate(y))

    def left(s, signed=True):
        y, jac = oriented_flux(x, s, coeff)
        return test(y)*(determinant(jac) if signed else 1)

    def flux(u, j):
        z = x[:j]+[u]+x[j+1:]
        y, jac = oriented_flux(z, t, coeff)
        end, _ = oriented_flux(z, 1, coeff)
        # Replacing a column computes component j of adj(J) times velocity.
        for i in range(d):
            jac[i][j] = end[i]-z[i]
        return test(y)*determinant(jac)

    lhs = derivative(left, t, d+3)
    rhs = sum(derivative(lambda u: flux(u, j), x[j], d+7) for j in range(d))
    assert lhs == rhs
    _, jac = oriented_flux(x, t, coeff)
    return determinant(jac), lhs != derivative(lambda s: left(s, False), t, 3)


def piola():
    gen = Random(50137)
    results = []
    for d in (2, 3):
        def vector():
            return [gen.randint(-2, 2) for _ in range(d)]

        for _ in range(24):
            coeff = []
            for i in range(d):
                b = [vector() for _ in range(d)]
                b = [[b[i][j]+b[j][i] for j in range(d)] for i in range(d)]
                coeff.append((vector()[0], vector(), b))
            results.append(piola_case(vector(), 1, coeff))
    # At t=1 the mapping is (x^2,y). It has a fold and changes orientation.
    fold = [(0, [-1, 0], [[1, 0], [0, 0]]), (0, [0, 0], [[0, 0], [0, 0]])]
    for x in (-1, 0, 1):
        result = piola_case([x, 1], 1, fold)
        assert result[0] == 2*x
        results.append(result)
    assert any(value == 0 and failed for value, failed in results)
    print("Piola", len(results), "negative determinants", sum(v < 0 for v, _ in results),
          "singular", sum(v == 0 for v, _ in results),
          "missing determinant detected", sum(failed for _, failed in results))


def laguerre():
    # n=5,p=2 gives xi=1. Use u=y1-y2 and v=y2, both positive.
    # Density before normalization is (u+v)*u*v*exp(-5u/2-5v).
    def moment(i, j):
        return factorial(i)*Q(2, 5)**(i+1)*factorial(j)*Q(1, 5)**(j+1)

    def integral(a, b):
        return sum(comb(a, i)*(moment(i+2, a-i+b+1)+moment(i+1, a-i+b+2))
                   for i in range(a+1))

    for a in range(8):
        for b in range(8):
            # Apply the radial identity after a y1 derivative.
            lhs = integral(a+1, b)+integral(a, b+1)-2*integral(a, b)
            assert lhs == Q(2*(a+b), 5)*integral(a, b)
    # Ignoring the derivative of the wall indicator changes total mass.
    inside = (2*moment(0, 1)-5*(2*moment(1, 1)+moment(0, 2))
              +Q(25, 4)*(moment(2, 1)+moment(1, 2)))
    wall = factorial(2)*Q(1, 5)**3
    assert inside == -wall != 0
    print("64 radial identities, required wall mass / original mass", wall/integral(0, 0))


def tied():
    # Three coordinates, first two roots equal, third root differs by one.
    # Conditional on the third Haar column q, average the traceless difference
    # on the random basis of q^perp. v_k = sum(q_j^(2k)).
    v2, v3 = Q(3, 5), Q(3, 7)
    v22 = Q(3*105+6*9, 3*5*7*9)
    angular = v2-2*v3+v22-(1-2*v2+v22)/2
    p = 3
    c = [Q(1, 3), Q(1, 3), Q(-2, 3)]
    m2 = sum(v*v for v in c)
    off = (2*m2+4*(c[0]**2+c[1]**2)-8*(c[0]+c[1])**2/(p+4))/((p+1)*(p+2)*(p+6))
    assert angular == 4*off == Q(4, 105)

    for root in map(Q, [Q(1, 3), Q(1, 2), 1, Q(3, 2), 2]):
        g, b = root**2, (1+root)**2
        positive = (b-abs(1-g))/(2*b)
        all_terms = positive+max(g-1, 0)/b
        assert all_terms == root/(1+root)
        assert -2*b*(b-1)/g+2*b*b*all_terms/g == -2*b/root
        if g > 1:
            assert -2*b*(b-1)/g+2*b*b*positive/g != -2*b/root
    print("Tied variance", angular, "and five aspect ratios")


if __name__ == "__main__":
    piola()
    laguerre()
    tied()
