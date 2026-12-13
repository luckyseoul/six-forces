"""check.py -- symbolic checks for "Global meromorphic first integrals of Berry's six planar forces".

Requires sympy.  Run: python3 -I check.py
Each line prints PASS or FAIL; the exit code is 0 only if every check passes.

Forces: Berry, Eur. J. Phys. 46 (2025) 065003, equations (5), (9), (12), (14), (16), (17),
with x' = p, y' = v, (p', v') = F_j(x, y).
"""
import sys
import sympy as sp

x, y, p, v, q, t, h, t0, a, A, c, E = sp.symbols('x y p v q t h t0 a A c E')
results = []


def check(name, ok):
    ok = bool(ok)
    results.append(ok)
    print(f'{"PASS" if ok else "FAIL"}  {name}')


def zero(expr):
    return sp.simplify(sp.expand(expr)) == 0


G = sp.Matrix([-x**3, -y**3])
F = {1: G,
     2: G + sp.Matrix([2*x*y - y**2, 2*x*y - x**2]),
     3: sp.Matrix([-x**3, -2*y**3]) + sp.Matrix([-y**2 + 4*x*y, -2*x**2 + 2*x*y]),
     4: G + sp.Matrix([x*y, 0]),
     5: G + sp.Matrix([x*y, x**2/3]),
     6: G + sp.Matrix([x*y, x**3/2])}

# Table column F_j - G
table = {1: (0, 0), 2: (2*x*y - y**2, 2*x*y - x**2), 3: (4*x*y - y**2, 2*x*y - 2*x**2 - y**3),
         4: (x*y, 0), 5: (x*y, x**2/3), 6: (x*y, x**3/2)}
for j in F:
    check(f'F{j} - G matches the table', all(zero(F[j][i] - G[i] - table[j][i]) for i in (0, 1)))

# Curls as printed by Berry: 0, -4x+4y, -8x+4y, -x, -x/3, -x+3x^2/2
berry_curl = {1: 0, 2: -4*x + 4*y, 3: -8*x + 4*y, 4: -x, 5: -x/3, 6: -x + sp.Rational(3, 2)*x**2}
for j in F:
    check(f'curl F{j} = {berry_curl[j]}', zero(sp.diff(F[j][1], x) - sp.diff(F[j][0], y) - berry_curl[j]))

Ex = p**2/2 + x**4/4
Ey = v**2/2 + y**4/4
L = lambda aa: Ex - Ey + x*y**2 - aa*x**2*y


def Xf(j, f):
    return p*sp.diff(f, x) + v*sp.diff(f, y) + F[j][0]*sp.diff(f, p) + F[j][1]*sp.diff(f, v)


ints = {1: [('E_x', Ex), ('E_y', Ey)], 2: [('L_1', L(1))], 3: [('L_2 - y^4/4', L(2) - y**4/4)],
        4: [('E_y', Ey)], 5: [('E_y + (2E_x - x^2 y)/3', Ey + (2*Ex - x**2*y)/3)]}
for j, fs in ints.items():
    for name, f in fs:
        check(f'{name} is a first integral of F{j}', zero(Xf(j, f)))
check('E_x, E_y independent (dE_x ^ dE_y != 0)',
      sp.Matrix([[sp.diff(f, s) for s in (x, y, p, v)] for f in (Ex, Ey)]).rank() == 2)

# Fifth force: multiplier, energy, value at Berry's data, the two derivatives in the text
U = x**4/2 + 3*y**4/4 - x**2*y
M = sp.diag(2, 3)
check('M F5 = -grad U with M = diag(2,3), U = x^4/2 + 3y^4/4 - x^2 y',
      all(zero(e) for e in (M*F[5] + sp.Matrix([sp.diff(U, x), sp.diff(U, y)]))))
I5 = p**2/3 + v**2/2 + x**4/6 + y**4/4 - x**2*y/3
check('I5 = (total energy (2p^2 + 3v^2)/2 + U)/3', zero(I5 - ((2*p**2 + 3*v**2)/2 + U)/3))
check('I5 = E_y + (2E_x - x^2 y)/3', zero(I5 - (Ey + (2*Ex - x**2*y)/3)))
check('dE_y/dt = v x^2/3 along F5', zero(Xf(5, Ey) - v*x**2/3))
check('d(2E_x - x^2 y)/dt = -v x^2 along F5', zero(Xf(5, 2*Ex - x**2*y) + v*x**2))
check('I5 = 7/12 at (x, y, p, v) = (0, 1, 1, 0)', I5.subs({x: 0, y: 1, p: 1, v: 0}) == sp.Rational(7, 12))
check('section p = 0: v^2 = 7/6 - y^4/2 - x^4/3 + 2x^2y/3 is I5 = 7/12',
      zero(2*(I5.subs(p, 0) - sp.Rational(7, 12)) - (v**2 - (sp.Rational(7, 6) - y**4/2 - x**4/3 + 2*x**2*y/3))))
check('U = (x^2 - y)^2/2 + 3y^4/4 - y^2/2 (so U is bounded below and proper)',
      zero(U - ((x**2 - y)**2/2 + 3*y**4/4 - y**2/2)))

# Berry-Shukla 2015, eq. (2.6): F comes from H = a p_x^2/2 + b p_x p_y + g p_y^2/2 + U(x, y)
# with constant (a, b, g) iff b (dFx/dx - dFy/dy) - a dFy/dx + g dFx/dy = 0 identically.
al, be, ga = sp.symbols('alpha beta gamma')


def bs_conditions(j):
    Fx, Fy = F[j]
    expr = sp.expand(be*(sp.diff(Fx, x) - sp.diff(Fy, y)) - al*sp.diff(Fy, x) + ga*sp.diff(Fx, y))
    return sp.Poly(expr, x, y).coeffs()


sol5 = sp.solve(bs_conditions(5), [al, be, ga], dict=True)
check('Berry-Shukla (2.6) holds for F5 with (alpha, beta, gamma) = (1/2, 0, 1/3)',
      all(zero(cf.subs({al: sp.Rational(1, 2), be: 0, ga: sp.Rational(1, 3)})) for cf in bs_conditions(5)))
check('Berry-Shukla (2.6) for F5 forces beta = 0 and alpha = 3 gamma / 2',
      len(sol5) == 1 and sol5[0].get(be) == 0 and zero(sol5[0].get(al) - sp.Rational(3, 2)*ga))
sol4 = sp.solve(bs_conditions(4), [al, be, ga], dict=True)
check('Berry-Shukla (2.6) for F4 forces beta = gamma = 0 (singular kinetic matrix)',
      len(sol4) == 1 and sol4[0].get(be) == 0 and sol4[0].get(ga) == 0)
sol6 = sp.solve(bs_conditions(6), [al, be, ga], dict=True)
check('Berry-Shukla (2.6) for F6 forces alpha = beta = gamma = 0',
      sol6 == [{al: 0, be: 0, ga: 0}])

# Section 2: the degree-preserving operator and the quadratic analogue
Lop = lambda f: sp.expand(v*sp.diff(f, y) - y**3*sp.diff(f, v) + p*sp.diff(f, x) + y*x*sp.diff(f, p))
check('L(p^2 - y x^2) = -v x^2', zero(Lop(p**2 - y*x**2) + v*x**2))
check('degree-3 source: (x^3/2) d/dv f(E_y) = c v x^3 when f\' = 2c',
      zero(x**3/2*sp.diff(2*c*Ey, v) - c*v*x**3))
check('L(c y x^3) = c v x^3 + 3c y x^2 p, giving (4)', zero(Lop(c*y*x**3) - (c*v*x**3 + 3*c*y*x**2*p)))

# Lemma 2: Laurent data and the residue of xi_1^-2
c0, c1L = sp.symbols('c0 c1L')
ys = A/t + c0 + c1L*t
lr = sp.expand((sp.diff(ys, t, 2) + ys**3)*t**3)
check('y = A/t + c0 + O(t) solves y\'\' = -y^3 at orders t^-3, t^-2 iff A^2 = -2 and c0 = 0',
      set(sp.solve(lr.coeff(t, 0), A)) == {0, -sp.sqrt(2)*sp.I, sp.sqrt(2)*sp.I}
      and zero(lr.coeff(t, 0) - A*(A**2 + 2)) and zero(lr.coeff(t, 1) - 3*A**2*c0))
d3, B = sp.symbols('d3 B')
xi1 = t + A/2*t**2 + d3*t**3
r = sp.expand(sp.diff(xi1, t, 2) - (A/t + B)*xi1)
check('xi_1 = t + (A/2) t^2 + O(t^3) solves xi\'\' = (A/t + B) xi through order t^0', zero(r.coeff(t, 0)))
s = sp.expand(sp.series(1/xi1**2, t, 0, 1).removeO())
check('xi_1^-2 = t^-2 - A/t + O(1)', zero(s.coeff(t, -2) - 1) and zero(s.coeff(t, -1) + A))

# Hamiltonian (5) reproduces F2 and F3 with q = -v
for (aa, b, j) in [(1, 1, 2), (2, 2, 3)]:
    H = p**2/2 + x**4/4 - q**2/2 - b*y**4/4 + (x*y**2 - aa*x**2*y)
    ok = zero(-sp.diff(H, x) - F[j][0]) and zero(sp.diff(H, q) + q) and zero(sp.diff(H, y) - F[j][1])
    # y' = dH/dq = -q = v; v' = -q' = dH/dy must equal F_j,y
    check(f'(5) with (a, b) = ({aa}, {b}) generates F{j}', ok)

# Residue (6): x ~ A_j/s near the pole, y(t) = y - t q, V = x y^2 - a x^2 y
s_, c1, tj, y0 = sp.symbols('s c1 tj y0')
xs = A/s_ + c1*s_
Vs = sp.expand((xs*(y0 - (tj + s_)*q)**2 - a*xs**2*(y0 - (tj + s_)*q))*s_**2)
res = sp.Poly(Vs, s_).coeff_monomial(s_)
check('Res V = A (y - t_j q)^2 + a A^2 q', zero(res - (A*(y0 - tj*q)**2 + a*A**2*q)))

# Section 4: determinant and brackets
tjf = lambda j: t0 + j*h
Qs = [sp.expand((-1)**j*(y - tjf(j)*q)**2 - (y - tjf(0)*q)**2) for j in (1, 2, 3)]
Mx = sp.Matrix([[sp.Poly(Qj, y, q).coeff_monomial(m) for m in (y**2, y*q, q**2)] for Qj in Qs])
check('det of (Q_1, Q_2, Q_3) in (y^2, yq, q^2) = -32 h^3', zero(Mx.det() + 32*h**3))
pb = lambda f, g: sp.expand(sp.diff(f, y)*sp.diff(g, q) - sp.diff(f, q)*sp.diff(g, y))
check('{y^2, yq} = 2y^2, {yq, q^2} = 2q^2, {q^2, y^2} = -4yq  with {f, g} = f_y g_q - f_q g_y',
      zero(pb(y**2, y*q) - 2*y**2) and zero(pb(y*q, q**2) - 2*q**2) and zero(pb(q**2, y**2) + 4*y*q))

print()
print(f'{sum(results)} of {len(results)} checks passed.')
sys.exit(0 if all(results) else 1)
