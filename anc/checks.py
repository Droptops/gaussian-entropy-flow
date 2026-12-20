"""Exact checks for the two-mode entropy-flow arguments. Run with python checks.py.

Only SymPy is required. Covariances are C = 2 Sigma, with vacuum C = I.
The symbolic identities are general. The explicit fold and full-span bases
are examples testing the proof, not an exhaustive classification by search.
"""

import sympy as sp


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def variance(matrix, vector):
    v = sp.Matrix(vector)
    return v.dot(matrix * v)


def check_upper_bounds():
    # Coordinate order q1, p1, q2. This part does not use purity.
    a, b, c, x, y, d = sp.symbols("a b c x y d")
    M = sp.Matrix([[a, b, x], [b, c, y], [x, y, d]])
    q, p, r = sp.eye(3).columnspace()

    def V(v):
        return variance(M, v)

    aa, cc, total = V(q), V(p), V(q + p)
    bb = (total - aa - cc) / 2
    require(sp.expand(aa * cc - bb**2) == a * c - b**2, "D recovery")
    u = bb * q - aa * p
    adaptive = (V(u + r) - V(u - r)) / 4
    xx = (V(q + r) - aa - V(r)) / 2
    yy = (V(p + r) - cc - V(r)) / 2
    fixed = bb * xx - aa * yy
    for name, estimate in [("adaptive", adaptive), ("fixed", fixed)]:
        require(sp.expand(estimate) == b * x - a * y, name + " L recovery")
    print("PASS  Five adaptive and six fixed variance identities")


def check_cubic_jacobian():
    # Keep the diagonal fixed. The top degree of the determinant comes from
    # the cubic part of F and the quadratic parts of both adjugate forms.
    y1, y2, y3, z = sp.symbols("y1 y2 y3 z")
    a, b, c = sp.symbols("a b c")
    ell = sp.Matrix(sp.symbols("l1:4"))
    m = sp.Matrix(sp.symbols("m1:4"))
    w = sp.Matrix(sp.symbols("w1:4"))
    K = sp.Matrix([[a, y3, y2], [y3, b, y1], [y2, y1, c]])
    adj = K.adjugate()
    forms = sp.Matrix([K.det() - variance(K, w), variance(adj, ell), ell.dot(adj * m)])
    J = forms.jacobian([y1, y2, y3])
    # Differentiate before restricting y3 to zero.
    scaled = J.subs({y1: z * y1, y2: z * y2, y3: 0})
    top = sp.Matrix(3, 3, lambda i, j: scaled[i, j].expand().coeff(z, 2 if i == 0 else 1))
    expected = (
        -4 * y1 * y2 * (ell[0] * y1 - ell[1] * y2)**2
        * (ell[0] * m[1] - ell[1] * m[0])
    )
    require(sp.expand(top.det() - expected) == 0, "cubic Jacobian")
    print("PASS  Restricted degree-four term of the cubic Jacobian")


def check_fold():
    # M = [[S + d u u^T, d u], [d u^T, d]]. Purity gives det S = 1.
    u = sp.Matrix([3, 2])

    def block(S):
        return (S + u * u.T).row_join(u).col_join(sp.Matrix([[3, 2, 1]]))

    R = sp.diag(1, -1, 0)
    t = sp.Symbol("t")
    M = block(sp.eye(2)) + t * R
    require(sp.expand(M.det() - M[2, 2]) == -t**2, "quadratic tangency")
    probes = [(1, 1, 0), (1, -1, 0), (1, 1, 1), (1, -1, 1), (0, 0, 1)]
    rows = [[a*a, b*b, c*c, 2*a*b, 2*a*c, 2*b*c] for a, b, c in probes]
    require(sp.Matrix(rows).rank() == 5, "five independent linear observations")
    states = [block(sp.Matrix(S)) for S in ([[2, 1], [1, 1]], [[1, 1], [1, 2]])]
    for N in states:
        require(N.is_positive_definite and N.det() == N[2, 2], "physical block")
    for v in probes:
        require(variance(states[0] - states[1], v) == 0, "fold ambiguity")
    rates = [(N[:2, :2].det(), N[0, 1] * N[0, 2] - N[0, 0] * N[1, 2]) for N in states]
    require(rates == [(6, -1), (11, 1)], "opposite signs of flow")
    print("PASS  Local tangency and a five-setting ambiguity with opposite flow signs")


def check_nonlocal_orbit():
    # In order (u,v,U,V), h shears both conjugate variables by h(u+v).
    # For q1 = alpha u + beta U, an actual conjugate kappa u + mu U
    # satisfies alpha*mu - beta*kappa = 1. Expand the response determinant
    # in this pair to remove kappa, mu from the expression below.
    a, x, d, m, n, h = sp.symbols("a x d m n h")
    alpha, beta, gamma, delta = sp.symbols("alpha beta gamma delta")
    Q = sp.Matrix([[a, x], [x, d]])
    Delta = Q.det()
    phase = sp.Matrix([[m + h, h], [h, n + h]])
    C = Q.row_join(Q * phase).col_join((phase * Q).row_join(Q.inv() + phase * Q * phase))
    u, v, U, V = sp.eye(4).columnspace()
    q1 = alpha * u + beta * U
    q2 = gamma * v + delta * V
    D = C[0, 0] * C[2, 2] - C[0, 2]**2
    require(sp.cancel(D - a*d / Delta - Delta*h**2) == 0, "orbit D")
    L = U.dot(C*q1) * u.dot(C*q2) - u.dot(C*q1) * U.dot(C*q2)
    A, B = alpha + beta*m, gamma + delta*n
    expected = [
        -Delta * A * B + beta*delta*(a+x)*(d+x) / Delta,
        -Delta * (delta*A + beta*B),
    ]
    polynomial = sp.Poly(L.expand(), h)
    require(polynomial.degree() == 2, "orbit L degree")
    for power, value in enumerate(expected, start=1):
        require(sp.cancel(polynomial.nth(power) - value) == 0, f"orbit L power {power}")
    print("PASS  Nonlocal shear orbit D and both nonconstant L coefficients")


def check_full_span():
    # Order q1, q2, p1, p2. The graph parametrization is exactly pure.
    r, s, t, U, V, L, lam = sp.symbols("r s t U V L lambda", real=True)
    Q = sp.Matrix([[r*r, t*r*s], [t*r*s, s*s]])
    z = -L / Q.det()
    phase = sp.Matrix([[lam * U / r, z], [z, lam * V / s]])
    C = Q.row_join(Q * phase).col_join((phase * Q).row_join(Q.inv() + phase * Q * phase))
    D = (1 + L**2 / (r*s)**2) / (1 - t**2)
    require(sp.cancel(C[0, 0] * C[2, 2] - C[0, 2]**2 - D) == 0, "graph D")
    require(sp.cancel(C[0, 2] * C[0, 1] - C[0, 0] * C[2, 1] - L) == 0, "graph L")

    # Nuisance derivatives preserve D, L. At fixed r and varying t,
    # ds/dt = f'(t)/r for f = r s.
    ds_dt = s * D * t / (D * (1 - t**2) - 1)
    require(sp.cancel(D.diff(t) + ds_dt * D.diff(s)) == 0, "fixed D along t")
    require(sp.cancel(D.diff(r) - s * D.diff(s) / r) == 0, "fixed D along r")
    point = {U: 5, V: 7, r: 2, s: 3, t: sp.Rational(3, 5), L: 2}
    partials = [C.diff(k).subs(point) for k in (U, V, r, s, t)]
    dU, dV, dr, ds, dt = partials
    derivatives = [dU, dV, dr - (s / r).subs(point) * ds, dt + ds_dt.subs(point) * ds]

    q1, q2, p1, p2 = sp.eye(4).columnspace()
    # One example for each multiplicity pattern of nonzero projective
    # momentum directions. The last entry is the predicted leading degree.
    cases = [
        ("two directions, two position probes", [p1, p2, q1, q2], 4),
        ("two directions, one position probe", [p1, p2, p1 + q1, q2], 5),
        ("two directions, 3+1", [p1, p2, p1 + q1, p1 + q2], 6),
        ("two directions, 2+2", [p1, p2, p1 + q1, p2 + q2], 6),
        ("three directions, one position probe", [p1, p2, p1 + p2 + q1, q2], 6),
        ("three directions, 2+1+1", [p1, p2, p1 + p2 + q1, p1 + q2], 7),
        ("four directions", [p1, p2, p1 + p2 + q1, p1 + 2*p2 + q2], 7),
    ]
    for label, basis, degree in cases:
        require(sp.Matrix.hstack(*basis).det() != 0, "dependent example " + label)
        J = sp.Matrix([[variance(dC, v) for dC in derivatives] for v in basis])
        det = sp.Poly(J.det(method="berkowitz"), lam)
        require(det.degree() == degree and det.LC() != 0, label)
        print(f"PASS  {label}  degree {degree}, leading coefficient {det.LC()}")


if __name__ == "__main__":
    check_upper_bounds()
    check_cubic_jacobian()
    check_fold()
    check_nonlocal_orbit()
    check_full_span()
