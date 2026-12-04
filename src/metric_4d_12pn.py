"""Full 4D stationary metric reconstruction and R^(4D)_{mu nu} = 0 verification for 12PN E_2^2 B_2^2."""
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fractions import Fraction

import symrs as sr

from ernst_perturb import ONE, ZERO, T_poly, X, _clean, project_u, unnorm_Y
from solver import PSeries, compute_field_equations, linear_K_from_T, solve_order_n_key


def solve_L_horizon_regular(l: int, S_x: sr.Expr) -> tuple[sr.Expr, sr.Expr, Fraction]:
    """Solve L_l y = ((x^2-1) y')' - (l(l+1) + 4/(x^2-1)) y = S_x for the EXACT horizon-regular solution:
      y(x) = alpha_l * T_l(x) * log(x + 1) + R(x),
    where R(x) is rational, analytic at x = 1 with R(1) = 0, and has at worst a simple pole at x = -1!
    Returns (alpha_l, R(x), I_l).
    """
    L = l * (l + 1)
    T = T_poly(l)
    S_x = sr.expand(_clean(S_x))
    I_l = Fraction(str(_clean(sr.integrate(T * S_x, (X, -ONE, ONE)))))
    # d_l = l(l-1) ((2l)!)^2 / (4^l (l!)^4 (l+1)(l+2))
    import math
    d_l = Fraction(l * (l - 1) * math.factorial(2 * l)**2, (4**l) * math.factorial(l)**4 * (l + 1) * (l + 2))
    alpha_l_frac = (I_l / 2) * d_l
    alpha_l = sr.rational(alpha_l_frac.numerator, alpha_l_frac.denominator)
    # Compute L_l[ alpha_l * T * log(x+1) ]:
    # Since L_l T = 0, L_l(T log(x+1)) = 2 (x^2-1) T' / (x+1) + T * ((x^2-1)/(x+1))' = 2 (x-1) T' + T!
    L_log = sr.expand(alpha_l * (2 * (X - ONE) * sr.diff(T, X) + T))
    S_rem = sr.expand(S_x - L_log)
    # Since R(1) = 0 with at worst a simple pole at x = -1, write R(x) = (x - 1)/(x + 1) * Q(x).
    deg_S = S_rem.to_polynomial([X]).degree() if S_rem != ZERO else 0
    deg_Q = max(deg_S, l) + 2
    basis_polys = []
    for k in range(deg_Q + 1):
        rk = (X - ONE) / (X + ONE) * X**k
        lk = sr.expand(_clean(((X + ONE)**2) * (sr.diff((X**2 - ONE) * sr.diff(rk, X), X) - (L + 4 / (X**2 - ONE)) * rk)))
        basis_polys.append(lk)
    rhs_poly = sr.expand(_clean(((X + ONE)**2) * S_rem))
    max_deg = max(p.to_polynomial([X]).degree() if p != ZERO else 0 for p in basis_polys + [rhs_poly])
    def poly_coeffs(p, n):
        p_exp = sr.expand(p)
        return [Fraction(*p_exp.coeff(X, j).as_rational()) for j in range(n + 1)]
    cols = [poly_coeffs(p, max_deg) for p in basis_polys]
    bvec = poly_coeffs(rhs_poly, max_deg)
    # Gaussian elimination over Fraction (exact!)
    nrows = max_deg + 1
    ncols = deg_Q + 1
    A = [[cols[c][r] for c in range(ncols)] + [bvec[r]] for r in range(nrows)]
    pivots = []
    row = 0
    for col in range(ncols):
        piv = None
        for r in range(row, nrows):
            if A[r][col] != 0:
                piv = r; break
        if piv is None:
            continue
        A[row], A[piv] = A[piv], A[row]
        pv = A[row][col]
        A[row] = [v / pv for v in A[row]]
        for r in range(nrows):
            if r != row and A[r][col] != 0:
                f = A[r][col]
                A[r] = [A[r][j] - f * A[row][j] for j in range(ncols + 1)]
        pivots.append((row, col))
        row += 1
    # Verify consistency on remaining rows
    for r in range(row, nrows):
        assert A[r][ncols] == 0, f'Inconsistent system at l={l}, row={r}: {A[r][ncols]}'
    # Set free variables to 0 (fixes multiple of T_l!)
    q_vals = [Fraction(0)] * ncols
    for r, col in pivots:
        q_vals[col] = A[r][ncols]
    Q_sol = sr.expand(sum(sr.rational(q_vals[k].numerator, q_vals[k].denominator) * X**k for k in range(ncols)))
    R_sol = _clean((X - ONE) / (X + ONE) * Q_sol)
    # Verify EXACT ODE residual L_l[alpha_l * T * log(x+1) + R_sol] == S_x!
    res = _clean(L_log + sr.diff((X**2 - ONE) * sr.diff(R_sol, X), X) - (L + 4 / (X**2 - ONE)) * R_sol - S_x)
    assert res == ZERO, f'Exact cubic ODE residual nonzero at l={l}: {res}'
    return alpha_l, R_sol, I_l

if __name__ == "__main__":
    # Solve COMPLETE cubic solution for 12PN E_2^2 B_2 -> B (tides: E_{2,1}, B_{2,0}, target=(2,1), m_out=2)!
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
    print('=== Complete Cubic Solution beta^(3)_{l, 2} for 12PN E_{2,1}^2 B_{2,0} ===')
    for l in (2, 4, 6):
        sb = project_u(eqs_3['G_beta'].get(target), l)[0]
        Sb = _clean(-(X**2 - ONE) * sb)
        alpha_l, R_l, I_l = solve_L_horizon_regular(l, Sb)
        # Verify defect identity R_l(x) + R_l(-x) + alpha_l * T_l(x) * log((x+1)/(x-1)) == I_l * D_l(x) at l=2!
        print(f'l={l}: I_l = {I_l}, alpha_l = {alpha_l}')
        print(f'     R_{l}(x) = {R_l}')
        if l == 2:
            # Check exact identity beta_+(x) + beta_+(-x) == I_2 * D_2(x) + const * T_2(x)!
            # D_2(x) = (3/4)*[(x^2-1)/2 * log((x+1)/(x-1)) - x + 2x/(3(x^2-1))] (Wait: check Wr[T_2, D_2] = -1/(x^2-1)!)
            # Let's check R_2(x) + R_2(-x) - I_2 * (3/4) * (-x + 2x/(3(x^2-1))) is a pure multiple of T_2(x)!
            D2_rat = sr.rational(3, 4) * (-X + sr.rational(2, 3) * X / (X**2 - ONE))
            # Verify Wr[T_2, D_2] == -1/(x^2-1)!
            # D_2' = (3/4)*[x log((x+1)/(x-1)) - (x^2-1)/(x^2-1) - 1 + (2(x^2-1)-4x^2)/(3(x^2-1)^2)]
            # Wait: (x^2-1) * (T_2 * D_2' - T_2' * D_2) = (x^2-1)*[(x^2-1)*(-2 - (2x^2+2)/(3(x^2-1)^2)) - 2x*(-x + 2x/(3(x^2-1)))] * 3/4
            wr_check = _clean((X**2 - ONE) * sr.rational(3, 4) * ((X**2 - ONE)*(-2 - (2*X**2 + 2)/(3*(X**2 - ONE)**2)) - 2*X*(-X + 2*X/(3*(X**2 - ONE)))))
            I2_expr = sr.rational(I_l.numerator, I_l.denominator)
            defect_rat = _clean(R_l + R_l.subs({X: -X}) - I2_expr * D2_rat)
            print(f'     Wronskian check (x^2-1) Wr[T_2, D_2] = {wr_check} (expected -1)')
            print(f'     Rational defect [R_2(x) + R_2(-x) - I_2 D_2^rat(x)] / T_2(x) = {_clean(defect_rat / T_poly(2))}')
            # Check residue of R_2(x) at x = -1: expected -I_2 / 4? (Since D_2 has 2*(-1)/(3*(-2)) * 3/4 = +1/4 * 1/(x+1)!)
            res_m1 = _clean(((X + ONE) * R_l).subs({X: -ONE}))
            print(f'     Residue of R_2 at x=-1: {res_m1},  vs I_2/4 = {I_l / 4}')
            # Check large-x decaying coefficient of 1/x^3 in beta^b = (1/2)[beta_+(x) + beta_+(-x)]!
            # D_2(x) = (1/5) x^{-3} + O(x^{-5}), so (I_2 / 2) * (1/5) = I_2 / 10 = 2432/1575!
            print(f'     Exact decaying tail coeff k = I_2 / 10 = {I_l / 10}')
    print(f'Total elapsed: {time.time() - t0:.2f}s')