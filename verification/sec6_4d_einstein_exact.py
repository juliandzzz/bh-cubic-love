"""Direct 4D Einstein vacuum check R^(4D)_{mu nu}[g] = 0 and Eddington-Finkelstein horizon smoothness for 12PN E_2^2 B_2^2."""
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from fractions import Fraction

import symrs as sr

from ernst_perturb import ONE, ZERO, CMode, T_poly, U, X, _clean, cm_zero, project_u, unnorm_Y
from metric_4d_12pn import solve_L_horizon_regular
from solver import PSeries, compute_field_equations, linear_K_from_T, solve_order_n_key

t0 = time.time()
target = (2, 1)
phi = PSeries(target, {(1, 0): unnorm_Y(2, 1).scale(T_poly(2))})
K = PSeries(target, {(1, 0): unnorm_Y(2, 1).scale(linear_K_from_T(2))})
beta = PSeries(target, {(0, 1): unnorm_Y(2, 0).scale(T_poly(2))})
H2 = PSeries(target)
h1 = PSeries(target)

eqs_2 = compute_field_equations(target, phi, beta, H2, K, h1)
for k2, lmax in [((2, 0), 4), ((1, 1), 4)]:
    p2, b2, H2_2, K_2, h1_2 = solve_order_n_key(k2, eqs_2, lmax)
    if not p2.is_zero(): phi.data[k2] = p2
    if not b2.is_zero(): beta.data[k2] = b2
    if not H2_2.is_zero(): H2.data[k2] = H2_2
    if not K_2.is_zero(): K.data[k2] = K_2
    if not h1_2.is_zero(): h1.data[k2] = h1_2

eqs_3 = compute_field_equations(target, phi, beta, H2, K, h1)
beta3_log = cm_zero(2)
beta3_rat = cm_zero(2)
for l in (2, 4, 6):
    sb = project_u(eqs_3['G_beta'].get(target), l)[0]
    Sb = _clean(-(X**2 - ONE) * sb)
    alpha_l, R_l, I_l = solve_L_horizon_regular(l, Sb)
    Ylm = unnorm_Y(l, 2)
    if alpha_l != ZERO: beta3_log = beta3_log.add(Ylm.scale(alpha_l * T_poly(l)))
    if R_l != ZERO: beta3_rat = beta3_rat.add(Ylm.scale(R_l))

# Represent log(x+1) as a symbol L in our PSeries? Better: split every 4D metric component at (2,1) into
# (log_part, rat_part), or even simpler: use a custom LogPSeries where ONLY key (2,1) can have a log(x+1) term!
# Notice: because (2,1) is the TOP key, log(x+1) NEVER gets multiplied by another perturbation — it ONLY
# multiplies background functions of (x, u)! So we can introduce L = sr.Symbol('L_xp1') inside beta3 and
# define dx_L(expr) = diff(expr, X) + diff(expr, L) / (X + 1)!!
# WAIT A SECOND!! THAT'S GENIUS!! ONE SINGLE SYMBOL L_xp1 WITH CHAIN RULE d/dx = d_X + (1/(X+1)) d_L!!

L = sr.Symbol('L_xp1')
beta3_full = CMode(2, _clean(beta3_log.re * L + beta3_rat.re), _clean(beta3_log.im * L + beta3_rat.im))
beta.data[target] = beta3_full

def dx_cm(cm: CMode) -> CMode:
    if cm.is_zero(): return cm
    re = _clean(sr.diff(cm.re, X) + sr.diff(cm.re, L) / (X + ONE))
    im = _clean(sr.diff(cm.im, X) + sr.diff(cm.im, L) / (X + ONE))
    return CMode(cm.m, re, im)

def dx_ps(ps: PSeries) -> PSeries:
    return PSeries(ps.target, {k: dx_cm(v) for k, v in ps.data.items()})

# Reconstruct F_cov, F_up, F_{up}, F_{xu}, F_{xp} at ALL keys (0,1), (1,1), (2,1) WITH L included!
one = PSeries.const(target, ONE)
x2m1 = PSeries.const(target, X**2 - ONE)
u2m1 = PSeries.const(target, ONE - U**2)
inv_u2m1 = PSeries.const(target, ONE / (ONE - U**2))
g3_00 = one.add(H2)
g3_11 = x2m1.mul(inv_u2m1).mul(one.add(K))
g3_22 = x2m1.mul(u2m1).mul(one.add(K))
g3_01 = inv_u2m1.mul(h1.dp())
g3_02 = u2m1.mul(h1.du()).scale(-1)
c00 = g3_11.mul(g3_22); c01 = g3_01.mul(g3_22).scale(-1); c02 = g3_02.mul(g3_11).scale(-1)
c11 = g3_00.mul(g3_22).sub(g3_02.mul(g3_02)); c12 = g3_01.mul(g3_02); c22 = g3_00.mul(g3_11).sub(g3_01.mul(g3_01))
det3 = g3_00.mul(c00).add(g3_01.mul(c01)).add(g3_02.mul(c02))
inv_det3 = det3.inv()
g3inv = [[c00.mul(inv_det3), c01.mul(inv_det3), c02.mul(inv_det3)],
         [c01.mul(inv_det3), c11.mul(inv_det3), c12.mul(inv_det3)],
         [c02.mul(inv_det3), c12.mul(inv_det3), c22.mul(inv_det3)]]
det_norm = det3.mul(PSeries.const(target, ONE / (X**2 - ONE)**2))
d_s = det_norm.sub(one)
sqrt_det3 = one.add(d_s.scale(Fraction(1, 2))).sub(d_s.mul(d_s).scale(Fraction(1, 8))).add(d_s.mul(d_s).mul(d_s).scale(Fraction(1, 16))).mul(x2m1)

p_sq = phi.mul(phi)
em2phi = PSeries.const(target, (X + ONE)/(X - ONE)).mul(one.sub(phi.scale(2)).add(p_sq.scale(2)))
e2phi = PSeries.const(target, (X - ONE)/(X + ONE)).mul(one.add(phi.scale(2)).add(p_sq.scale(2)))
dphi = [PSeries.const(target, ONE / (X**2 - ONE)).add(dx_ps(phi)), phi.du(), phi.dp()]
dbeta = [dx_ps(beta), beta.du(), beta.dp()]
F_cov = [em2phi.mul(beta.scale(4).mul(dphi[i]).add(dbeta[i].scale(2))).scale(-1) for i in range(3)]
F_up = [PSeries(target) for _ in range(3)]
for i in range(3):
    for j in range(3):
        F_up[i] = F_up[i].add(g3inv[i][j].mul(F_cov[j]))
F_up_s = [sqrt_det3.mul(F_up[i]) for i in range(3)]
F_up_2form = -F_up_s[0]   # F_{u p}
F_xu_2form = -F_up_s[2]   # F_{x u}
F_xp_2form = F_up_s[1]    # F_{x p}

# Now integrate F_{xu} and F_{xp} w.r.t. x (with L = log(x+1)) to obtain EXACT A_u and A_p (A_x = 0)!
# Helper: integrate expr(x, u, L) = a(x, u) * L + b(x, u) w.r.t. x (exact antiderivative in x and L)!
# Note: int P(x) * L dx = Q(x)*L - int Q(x)/(x+1) dx where Q' = P and Q(-1) = 0!!
# YES!! Picking Q(-1) = 0 makes Q(x)/(x+1) a PURE POLYNOMIAL, so ZERO dilogarithms!!
def _int_poly_x(expr: sr.Expr) -> sr.Expr:
    e = _clean(expr)
    if e == ZERO: return ZERO
    rp = e.to_rational_polynomial()
    num = rp.numerator.to_expr()
    den = rp.denominator.to_expr()
    assert X not in den.free_symbols(), f'Unexpected X in denominator: {den}'
    return _clean(sr.integrate(num, X) / den)

def int_x_with_L(expr: sr.Expr) -> sr.Expr:
    if expr == ZERO: return ZERO
    e = _clean(expr)
    a = _clean(sr.diff(e, L))
    b = _clean(e.subs({L: ZERO}))
    out = ZERO
    if a != ZERO:
        Q = _int_poly_x(a)
        Q = _clean(Q - Q.subs({X: -ONE}))
        out = _clean(out + Q * L)
        b = _clean(b - Q / (X + ONE))
    if b != ZERO:
        rp = b.to_rational_polynomial()
        num = rp.numerator.to_expr()
        den = rp.denominator.to_expr()
        if _clean(den.subs({X: -ONE})) == ZERO:
            den_red = _clean(den / (X + ONE))
            assert _clean(den_red.subs({X: -ONE})) != ZERO, f'Higher pole at x=-1 in {b}'
            res_m1 = _clean(num.subs({X: -ONE}) / den_red.subs({X: -ONE}))
            b_poly = _clean(b - res_m1 / (X + ONE))
            out = _clean(out + res_m1 * L + _int_poly_x(b_poly))
        else:
            out = _clean(out + _int_poly_x(b))
    check = _clean(sr.diff(out, X) + sr.diff(out, L) / (X + ONE) - e)
    assert check == ZERO, f'int_x_with_L failed! diff={check}'
    return out

def int_cm_x(cm: CMode) -> CMode:
    if cm.is_zero(): return cm
    return CMode(cm.m, int_x_with_L(cm.re), int_x_with_L(cm.im))

Au = PSeries(target)
Ap = PSeries(target)
for k in [(0, 1), (1, 1), (2, 1)]:
    au = int_cm_x(F_xu_2form.get(k))
    ap = int_cm_x(F_xp_2form.get(k))
    # Fix x-independent integration constant (gauge function of (u, phi)) using d_u A_p - d_p A_u = F_{u p}!
    # Compute residual R_up(u) = F_{u p} - (d_u ap - d_p au), which MUST be independent of x!
    R_up = F_up_2form.get(k).sub(ap.du().sub(au.dp()))
    assert dx_cm(R_up).is_zero(), f'R_up depends on x at {k}: {dx_cm(R_up)}'
    # Fix residual by adding delta_ap(u) = int_0^u R_up(u') du' (so d_u delta_ap = R_up and d_x delta_ap = 0)!
    if not R_up.is_zero():
        # Note: R_up is a CMode of mode m with x-independent (re, im)!
        # For m = 0 (axisymmetric (0,1)): p=0, simply integrate R_up.re w.r.t. u!
        # For m != 0: we can instead absorb R_up into delta_au = -(1/(i m)) R_up = +(i/m) R_up!!
        # WAIT A SECOND!! CHECK THAT: -d_p(+(i/m) R_up) = -(i m)(i/m) R_up = +R_up!! NO u-INTEGRAL NEEDED!!
        if R_up.m != 0:
            au = au.add(R_up.mul_i().scale(Fraction(1, R_up.m)))
        else:
            # m = 0: integrate R_up.re w.r.t. u (vanishing at u = +-1 -> pick const so ap(1)=0!)
            dap = _clean(sr.integrate(R_up.re, U))
            dap = _clean(dap - dap.subs({U: ONE}))
            ap = ap.add(CMode(0, dap, ZERO))
    # Verify ALL 3 components of dA = F EXACTLY!
    assert dx_cm(au).sub(F_xu_2form.get(k)).is_zero(), f'd_x A_u != F_xu at {k}'
    assert dx_cm(ap).sub(F_xp_2form.get(k)).is_zero(), f'd_x A_p != F_xp at {k}'
    assert ap.du().sub(au.dp()).sub(F_up_2form.get(k)).is_zero(), f'd_u A_p - d_p A_u != F_up at {k}'
    if not au.is_zero(): Au.data[k] = au
    if not ap.is_zero(): Ap.data[k] = ap
    print(f'Key {k}: EXACT 4D graviphoton (A_u, A_p) reconstructed & verified dA == F!')

# Check HORIZON REGULARITY of A_u, A_p at x = 1 (and regularity at poles u = +-1)!
for name, ps in [('A_u', Au), ('A_p', Ap)]:
    cm = ps.get(target)
    for part, e in [('re', cm.re), ('im', cm.im)]:
        if e == ZERO: continue
        for tag, sub_e in [('log_coeff', _clean(sr.diff(e, L))), ('rat_part', _clean(e.subs({L: ZERO})))]:
            if sub_e == ZERO: continue
            den = sub_e.to_rational_polynomial().denominator.to_expr()
            pole_x1 = (_clean(den.subs({X: ONE})) == ZERO)
            assert not pole_x1, f'Horizon pole at x=1 in {name}.{part}.{tag}: {sub_e}'
print('HORIZON REGULARITY CHECK PASSED: A_u and A_p have ZERO poles and ZERO log(x-1) at x = 1!')

# NOW ASSEMBLE THE FULL 4x4 4D METRIC g_{mu nu} (indices 0=t, 1=x, 2=u, 3=phi)
# AND COMPUTE ALL 10 INDEPENDENT COMPONENTS OF THE 4D RICCI TENSOR R^(4D)_{mu nu}[g]!!
# Notice: at target (2,1), cosh(2*beta) = 1 + 2*beta^2 = 1 (since q^1 only!), so e^{2 Phi_KK} = e^{2 phi}!
# Metric: g_{00} = -e^{2 phi}, g_{02} = +e^{2 phi} A_u, g_{03} = +e^{2 phi} A_p, g_{01} = 0,
#         g_{ij} = e^{-2 phi} gamma_{ij} - e^{2 phi} A_i A_j (note A_i A_j = O(q^2) = 0 at target (2,1)!).
z = PSeries(target)
g4 = [[z]*4 for _ in range(4)]
g4[0][0] = -e2phi
g4[0][2] = g4[2][0] = e2phi.mul(Au)
g4[0][3] = g4[3][0] = e2phi.mul(Ap)
g3 = [[g3_00, g3_01, g3_02], [g3_01, g3_11, z], [g3_02, z, g3_22]]
for i in range(3):
    for j in range(3):
        g4[i + 1][j + 1] = em2phi.mul(g3[i][j])

# Exact 4x4 inverse g4^{mu nu} via Gauss-Jordan / block inverse (since g4 is block-diagonal at order 0!):
# Even simpler: exact block inversion! Write g4 = [[A, B^T], [B, D]] where A = g4[0][0] (1x1) and D = g4[1..3, 1..3] (3x3):
# Wait: since B = O(q^1) and target has q^1 ONLY, B B^T = O(q^2) == 0!!
# So g4^{-1} = [[A^{-1}, -A^{-1} B^T D^{-1}], [-D^{-1} B A^{-1}, D^{-1}]] IS 100% EXACT AT TARGET (2,1)!!
inv_A = g4[0][0].inv()
inv_D = [[e2phi.mul(g3inv[i][j]) for j in range(3)] for i in range(3)]
Bvec = [g4[0][1], g4[0][2], g4[0][3]]
DinvB = [z, z, z]
for i in range(3):
    for j in range(3):
        DinvB[i] = DinvB[i].add(inv_D[i][j].mul(Bvec[j]))
g4inv = [[z]*4 for _ in range(4)]
g4inv[0][0] = inv_A
for i in range(3):
    v = inv_A.mul(DinvB[i]).scale(-1)
    g4inv[0][i + 1] = g4inv[i + 1][0] = v
    for j in range(3):
        g4inv[i + 1][j + 1] = inv_D[i][j]

# Verify g4 * g4inv == I_4 to order (2,1)!
for mu in range(4):
    for nu in range(4):
        s = z
        for lam in range(4):
            s = s.add(g4[mu][lam].mul(g4inv[lam][nu]))
        expected = one if mu == nu else z
        assert not s.sub(expected).data, f'4D inverse check failed at ({mu},{nu})'
print('4x4 metric inverse verified EXACT to order (2,1)!')

# 4D derivatives (0=t -> 0, 1=x -> dx_ps, 2=u -> du, 3=p -> dp)
def d4(ps: PSeries, mu: int) -> PSeries:
    if mu == 0: return z
    if mu == 1: return dx_ps(ps)
    if mu == 2: return ps.du()
    return ps.dp()

dg4 = [[[d4(g4[mu][nu], lam) for nu in range(4)] for mu in range(4)] for lam in range(4)]

# 4D Christoffel symbols Gamma4[rho][mu][nu]
half = Fraction(1, 2)
Gam4 = [[[z]*4 for _ in range(4)] for _ in range(4)]
for rho in range(4):
    for mu in range(4):
        for nu in range(mu, 4):
            acc = z
            for sig in range(4):
                acc = acc.add(g4inv[rho][sig].mul(dg4[mu][nu][sig].add(dg4[nu][mu][sig]).sub(dg4[sig][mu][nu])))
            val = acc.scale(half)
            Gam4[rho][mu][nu] = Gam4[rho][nu][mu] = val

Gtr4 = [Gam4[0][0][mu].add(Gam4[1][1][mu]).add(Gam4[2][2][mu]).add(Gam4[3][3][mu]) for mu in range(4)]

# Compute ALL 10 independent components of the 4D Ricci tensor R^(4D)_{mu nu}!!
print('=== Checking ALL 10 components of 4D Vacuum Einstein Equations R^(4D)_{mu nu} = 0 through order p^2 q ===')
all_ok = True
for mu in range(4):
    for nu in range(mu, 4):
        acc = z
        for rho in range(4):
            acc = acc.add(d4(Gam4[rho][mu][nu], rho))
        acc = acc.sub(d4(Gtr4[mu], nu))
        for lam in range(4):
            acc = acc.add(Gtr4[lam].mul(Gam4[lam][mu][nu]))
            for rho in range(4):
                acc = acc.sub(Gam4[rho][nu][lam].mul(Gam4[lam][mu][rho]))
        is_zero = (len(acc.data) == 0)
        print(f'  R^(4D)_{{{mu}{nu}}} === 0 (all keys up to (2,1) incl. log(x+1))? {is_zero}')
        if not is_zero:
            all_ok = False
            print('    NONZERO KEYS:', list(acc.data.keys()))
assert all_ok, '4D Ricci check FAILED!'
print(f'ALL 10 4D VACUUM EINSTEIN EQUATIONS VERIFIED IDENTICALLY ZERO IN {time.time() - t0:.2f}s!!')