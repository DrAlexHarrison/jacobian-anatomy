#!/usr/bin/env python3
# Quotient identities of PROOFS.md §1 and §2 against det JF on the full
# spaces: supports recomputed from the weights, generic coefficients.
#  §1  w = (0,b,-c), u = y^c z^b, F = (f, y*A, z*B) with f, A, B in C[x,u]:
#        Jac_(x,u)(f, u*A^c*B^b) = A^(c-1) * B^(b-1) * det JF      (Lemma 1.1)
#      for the eleven (c,b) with b + c <= 6.
#  §2  w = (a,-e,-e), (r,u0) = (z/y, x^e y^a), F = (x*A, y*B, y*C),
#      D = B*C_r - C*B_r, E = B*C_u0 - C*B_u0:
#        det JF * B = D*(A*B + u0*(e*A_u0*B + a*A*B_u0)) - u0*E*(e*A_r*B + a*A*B_r),
#        Jac_(r,u0)(C/B, u0*A^e*B^a) * B^2 = det JF * A^(e-1) * B^a,
#        u0^4 layer of det JF * B = (1+e+a) * l * Bhat * W(Bhat, Chat),
#        det JF(0) = alpha * detM0,
#      for (a,e) = (3,1), (3,2), (4,1).
# Run: python3 q15_quotient_identities.py   (expect 23 PASS lines, then ALL PASS)
import math
import sympy as sp

x, y, z, u, r, u0 = sp.symbols('x y z u r u0')
DELTA = [(i, j, k) for i in range(7) for j in range(7) for k in range(7) if i + j + k <= 6]

def support(w, i):
    # monomials of degree <= 6 allowed in component i: <w, alpha - e_i> = 0
    return [al for al in DELTA if sum(wj*aj for wj, aj in zip(w, al)) == w[i]]

def det_jac(F):
    return sp.expand(sp.Matrix(F).jacobian([x, y, z]).det())

ok_all = True
def report(tag, ok):
    global ok_all
    ok_all &= bool(ok)
    print(f'{tag}: {"PASS" if ok else "FAIL"}', flush=True)

# ---- §1 ---------------------------------------------------------------
for c_ in range(1, 6):
    for b_ in range(1, 7 - c_):
        if math.gcd(b_, c_) != 1:
            continue
        w = (0, b_, -c_)
        # every monomial of the space is x^i u^m times 1, y, z respectively
        parts = []
        for i, (ey, ez) in enumerate([(0, 0), (1, 0), (0, 1)]):
            expr = 0
            for n, al in enumerate(support(w, i)):
                m, rem = divmod(al[1] - ey, c_)
                assert rem == 0 and al[2] - ez == b_*m
                expr += sp.Symbol(f'{"fab"[i]}{n}') * x**al[0] * u**m
            parts.append(expr)
        f, A, B = parts
        U = y**c_ * z**b_
        det = det_jac([f.subs(u, U), y*A.subs(u, U), z*B.subs(u, U)])
        G = u * A**c_ * B**b_
        jac = sp.diff(f, x)*sp.diff(G, u) - sp.diff(f, u)*sp.diff(G, x)
        rhs = (A**(c_ - 1) * B**(b_ - 1)).subs(u, U) * det
        ncoef = sum(len(support(w, i)) for i in range(3))
        report(f'w=(0,{b_},-{c_}) ({ncoef} coefficients) Lemma 1.1',
               sp.expand(jac.subs(u, U) - rhs) == 0)

# ---- §2 ---------------------------------------------------------------
def W(p, q): return p*sp.diff(q, r) - sp.diff(p, r)*q

for (a_, e_) in [(3, 1), (3, 2), (4, 1)]:
    w = (a_, -e_, -e_)
    # F1 = x*A, F2 = y*B, F3 = y*C with A, B, C polynomial in u0 over C[r]
    parts = []
    for i, name in enumerate('ABC'):
        lead = (1, 0, 0) if i == 0 else (0, 1, 0)
        expr = 0
        for n, al in enumerate(support(w, i)):
            d = tuple(p - q for p, q in zip(al, lead))      # exponent of F_i/x or F_i/y
            m, rem = divmod(d[0], e_)
            assert rem == 0 and m in (0, 1) and d[1] + d[2] == a_*m and d[2] >= 0
            expr += sp.Symbol(f'{name}{n}') * u0**m * r**d[2]
        parts.append(expr)
    A, B, C = parts
    chart = {r: z/y, u0: x**e_ * y**a_}
    F = [sp.expand(x*A.subs(chart)), sp.expand(y*B.subs(chart)), sp.expand(y*C.subs(chart))]
    assert all(sorted(sp.Poly(F[i], x, y, z).monoms()) == sorted(support(w, i)) for i in range(3))
    det = det_jac(F)
    D = B*sp.diff(C, r) - C*sp.diff(B, r)
    E = B*sp.diff(C, u0) - C*sp.diff(B, u0)
    rhs = D*(A*B + u0*(e_*sp.diff(A, u0)*B + a_*A*sp.diff(B, u0))) \
        - u0*E*(e_*sp.diff(A, r)*B + a_*A*sp.diff(B, r))
    ncoef = sum(len(support(w, i)) for i in range(3))
    tag = f'w=({a_},-{e_},-{e_}) ({ncoef} coefficients)'
    report(f'{tag} det JF * B = D*(...) - u0*E*(...)',
           sp.expand((det*B - rhs).subs(chart)) == 0)
    Psi = u0 * A**e_ * B**a_
    jacB2 = D*sp.diff(Psi, u0) - E*sp.diff(Psi, r)          # Jac(C/B, Psi) * B^2
    report(f'{tag} Jac(Phi) * B^2 = det JF * A^(e-1) * B^a',   # rhs = det JF * B
           sp.expand(jacB2 - A**(e_ - 1) * B**(a_ - 1) * rhs) == 0)
    layers = sp.Poly(sp.expand(rhs), u0)
    l, Bh, Ch = (p.coeff(u0, 1) for p in (A, B, C))
    report(f'{tag} u0^4 layer = (1+e+a) * l * Bhat * W(Bhat, Chat)',
           layers.degree() == 4 and
           sp.expand(layers.coeff_monomial(u0**4) - (1 + e_ + a_)*l*Bh*W(Bh, Ch)) == 0)
    A0, B0, C0 = (p.subs(u0, 0) for p in (A, B, C))
    report(f'{tag} det JF(0) = alpha * detM0',
           sp.expand(det.subs({x: 0, y: 0, z: 0}) - A0*W(B0, C0)) == 0)

print('ALL PASS' if ok_all else 'FAILURES PRESENT')
