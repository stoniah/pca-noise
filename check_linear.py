"""Exact coefficient checks for the two Wishart edge corrections."""
from sympy import Matrix, cancel, symbols, zeros

# Basis Ai, Ai' in each variable. The matrix entries are rational functions.

x, y, t = symbols("x y tau")
a = Matrix([1, 0])
ap = Matrix([0, 1])


def reduced(m):
    return m.applyfunc(cancel)


def dx(m):
    return reduced(m.diff(x) + Matrix([[0, x], [1, 0]])*m)


def dy(m):
    return reduced(m.diff(y) + m*Matrix([[0, 1], [y, 0]]))


def shift(m):
    return reduced(dx(m)+dy(m))


def wedge(u, v):
    return reduced(u*v.subs(x, y).T-v*u.subs(x, y).T)


def lie(X, m):
    if m.cols == 1:
        return dx(X*m)
    return reduced(dx(X*m)+dy(X.subs(x, y)*m))


c, d = (1-2*t)/5, (t-3)/5
e, r = (43*t**2-18*t-8)/175, (9*t**2+496*t-744)/700
k = -2*(4*t**2+26*t-39)/175
X, Y = c*x**2, e*x**3+r
f1 = -(3*t+1)*x/5*a+c*x**2*ap
f2 = (c**2*x**5/2+(33*t**2+8*t+9)*x**2/70)*a
f2 += ((17*t**2-5*t-3)*x**3/35+(t**2+24*t-36)/140)*ap
q1 = f1+2*(1-t)*x*a
q2 = f2+2*(1-t)*x*f1-2*t*(1-t)*x**2*a

# Independent endpoint test. Differentiate the proposed primitive of
# each wave coefficient, obtained from the slope at count parameter zero.
assert reduced(dx(X*a+d*ap)-f1) == zeros(2, 1)
primitive = Y*a+(k*x+X**2/2)*ap+d*X*dx(ap)+d**2/2*dx(dx(ap))
assert reduced(dx(primitive)-f2) == zeros(2, 1)

# Start from the Christoffel-Darboux quotient, leaving tau symbolic.
P = wedge(a, ap)/(x-y)
D = reduced(dx(P)-dy(P))
assert shift(D) == wedge(a, ap)
assert lie(x, D) == wedge(a, dx(dx(ap)))-2*wedge(ap, dx(ap))
assert reduced(shift(lie(x, shift(D)))-(y-x)*Matrix([[4, y], [x, 0]])) == zeros(2)
# Pull back the border and the upper block separately.
for m, op in [(a, dx), (D, shift)]:
    first = op(m)
    second = op(first)
    fourth = op(op(second))
    h1 = reduced(lie(X, m)+d*second)
    h2 = lie(Y, m)+(lie(X, lie(X, m))-lie(X*X.diff(x), m))/2
    h2 += d*lie(X, second)+d**2/2*fourth+k*lie(x, first)
    if m == a:
        assert h1 == f1.applyfunc(cancel)
        assert reduced(h2-f2) == zeros(2, 1)
    else:
        residual1 = shift(h1)-wedge(q1, ap)-wedge(a, dx(f1))
        residual2 = shift(reduced(h2))-wedge(q2, ap)-wedge(q1, dx(f1))-wedge(a, dx(f2))
        assert reduced(residual1) == zeros(2)
        assert reduced(residual2) == zeros(2)
print("Both border and skew kernel identities passed through order two")
