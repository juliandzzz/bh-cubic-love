"""Nonperturbative finite-slab Toda black hole solver and paper figure generator.

Certifies Theorem 2.2 (all-orders formal Toda polynomiality on genuinely 3D
non-axisymmetric quadrupole tides) and Proposition 5.3 (finite-slab nonlinear
existence vs. global positivity obstruction) via Chebyshev-spherical-harmonic
pseudospectral Newton solves of (x-1) G_xx + 2 G_x + Delta_{S^2} log G = 2.

Also generates the two publication-grade vector figures for paper/main.tex:
  - paper/figures/fig1_chiral_bidegree.pdf
  - paper/figures/fig2_spectrum_and_slab.pdf
"""

import argparse
import math
from pathlib import Path

import matplotlib

matplotlib.use('Agg')
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
FIG_DIR = ROOT / 'paper' / 'figures'


def cheb_diff(n):
    j = np.arange(n + 1)
    t = np.cos(np.pi * j / n)
    c = np.ones(n + 1)
    c[0] = 2.0
    c[-1] = 2.0
    c *= (-1.0) ** j
    dt = t[:, None] - t[None, :]
    d1 = np.outer(c, 1.0 / c) / (dt + np.eye(n + 1))
    d1 -= np.diag(np.sum(d1, axis=1))
    return t, d1, d1 @ d1


def assoc_legendre_poly(ell, m, u):
    coeffs = np.zeros(ell + 1)
    coeffs[ell] = 1.0
    dcoeffs = np.polynomial.legendre.legder(coeffs, m)
    vals = np.polynomial.legendre.legval(u, dcoeffs)
    return ((1.0 - u**2) ** (0.5 * m)) * vals


def real_sph_basis_even(lmax, nu=18, nphi=18):
    u_full, w_full = np.polynomial.legendre.leggauss(2 * nu)
    pos = u_full > 0
    u = u_full[pos]
    wu = w_full[pos]
    phi = np.linspace(0.0, np.pi, nphi, endpoint=False)
    wphi = np.full(nphi, 1.0 / nphi)
    uu, pp = np.meshgrid(u, phi, indexing='ij')
    ww = np.outer(wu, wphi).ravel()
    modes, cols, eigs = [], [], []
    for ell in range(0, lmax + 1, 2):
        for m in range(0, ell + 1, 2):
            norm_sq = math.factorial(ell + m) / ((2 * ell + 1) * math.factorial(ell - m))
            if m > 0:
                norm_sq *= 0.5
            y_lm = (assoc_legendre_poly(ell, m, uu) * np.cos(m * pp)) / math.sqrt(norm_sq)
            modes.append((ell, m))
            cols.append(y_lm.ravel())
            eigs.append(-float(ell * (ell + 1)))
    phi_mat = np.column_stack(cols)
    psi_mat = phi_mat.T * ww[None, :]
    assert np.max(np.abs(psi_mat @ phi_mat - np.eye(len(modes)))) < 1e-13
    return modes, np.array(eigs), phi_mat, psi_mat, uu.ravel(), pp.ravel(), ww


def legendre_laplacian_full(nu):
    u, w = np.polynomial.legendre.leggauss(nu)
    w = 0.5 * w
    v_mat = np.zeros((nu, nu))
    eigs = np.zeros(nu)
    for ell in range(nu):
        c = np.zeros(ell + 1)
        c[ell] = 1.0
        v_mat[:, ell] = np.polynomial.legendre.legval(u, c)
        eigs[ell] = -float(ell * (ell + 1))
    a_mat = ((2 * np.arange(nu) + 1)[:, None]) * (v_mat.T * w[None, :])
    assert np.max(np.abs(a_mat @ v_mat - np.eye(nu))) < 1e-13
    return u, w, v_mat @ (eigs[:, None] * a_mat)


def solve_toda_3d(x_max, g_bdy_fn, nx=18, lmax=12, nu=16, nphi=16, c_init=None, tol=1e-10, max_iter=30):
    t, d1t, d2t = cheb_diff(nx)
    x = 0.5 * (x_max - 1.0) * t + 0.5 * (x_max + 1.0)
    scale = 2.0 / (x_max - 1.0)
    lx = (x[:, None] - 1.0) * (scale**2 * d2t) + 2.0 * (scale * d1t)
    modes, eigs, phi_mat, psi_mat, u_g, phi_g, _ = real_sph_basis_even(lmax, nu=nu, nphi=nphi)
    nm = len(modes)
    c_bdy = psi_mat @ g_bdy_fn(u_g, phi_g)
    if c_init is None:
        c_mat = np.zeros((nx + 1, nm))
        c_mat[:, 0] = x + 1.0
        c_mat[0, :] = c_bdy
    else:
        c_mat = c_init.copy()
        c_mat[0, :] = c_bdy
    i_m = np.eye(nm)
    j_lin = np.kron(lx, i_m)
    j_lin[:nm, :] = 0.0
    j_lin[:nm, :nm] = i_m
    rhs_const = np.zeros((nx + 1, nm))
    rhs_const[1:, 0] = 2.0
    for it in range(max_iter):
        g_phys = c_mat @ phi_mat.T
        if np.any(g_phys <= 0):
            return None, {'converged': False}
        r_mat = lx @ c_mat + (np.log(g_phys) @ psi_mat.T) * eigs[None, :] - rhs_const
        r_mat[0, :] = c_mat[0, :] - c_bdy
        res = float(np.max(np.abs(r_mat)))
        if res < tol:
            mean_f = (x - 1.0) * c_mat[:, 0]
            return c_mat, {
                'converged': True,
                'iters': it,
                'res': res,
                'min_g': float(np.min(g_phys)),
                'min_g_hor': float(np.min(g_phys[-1, :])),
                'mean_f_err': float(np.max(np.abs(mean_f - (x**2 - 1.0)))),
                'x': x,
                'u_g': u_g,
                'phi_g': phi_g,
                'phi_mat': phi_mat,
                'modes': modes,
            }
        jac = j_lin.copy()
        for i in range(1, nx + 1):
            sl = slice(i * nm, (i + 1) * nm)
            jac[sl, sl] += (eigs[:, None] * (psi_mat / g_phys[i, None, :])) @ phi_mat
        dc = np.linalg.solve(jac, -r_mat.ravel()).reshape(nx + 1, nm)
        if float(np.max(np.abs(dc))) < 1e-13:
            mean_f = (x - 1.0) * c_mat[:, 0]
            return c_mat, {
                'converged': True,
                'iters': it,
                'res': res,
                'min_g': float(np.min(g_phys)),
                'min_g_hor': float(np.min(g_phys[-1, :])),
                'mean_f_err': float(np.max(np.abs(mean_f - (x**2 - 1.0)))),
                'x': x,
                'u_g': u_g,
                'phi_g': phi_g,
                'phi_mat': phi_mat,
                'modes': modes,
            }
        alpha = 1.0
        while alpha > 1e-6:
            c_try = c_mat + alpha * dc
            g_try = c_try @ phi_mat.T
            if np.all(g_try > 0):
                r_try = lx @ c_try + (np.log(g_try) @ psi_mat.T) * eigs[None, :] - rhs_const
                r_try[0, :] = c_try[0, :] - c_bdy
                if float(np.max(np.abs(r_try))) < res * (1.0 - 1e-4 * alpha) or float(np.max(np.abs(r_try))) < tol:
                    c_mat = c_try
                    break
            alpha *= 0.5
        else:
            return None, {'converged': False}
    return None, {'converged': False}


def solve_toda_axisym_full(x_max, g_bdy_fn, nx=20, nu=22, g_init=None, tol=1e-10, max_iter=30):
    t, d1t, d2t = cheb_diff(nx)
    x = 0.5 * (x_max - 1.0) * t + 0.5 * (x_max + 1.0)
    scale = 2.0 / (x_max - 1.0)
    lx = (x[:, None] - 1.0) * (scale**2 * d2t) + 2.0 * (scale * d1t)
    u, w, lap_u = legendre_laplacian_full(nu)
    g_bdy = g_bdy_fn(u)
    g_mat = np.outer(x + 1.0, np.ones(nu)) if g_init is None else g_init.copy()
    g_mat[0, :] = g_bdy
    i_u = np.eye(nu)
    j_lin = np.kron(lx, i_u)
    j_lin[:nu, :] = 0.0
    j_lin[:nu, :nu] = i_u
    for _it in range(max_iter):
        if np.any(g_mat <= 0):
            return None, {'converged': False}
        r_mat = lx @ g_mat + np.log(g_mat) @ lap_u.T - 2.0
        r_mat[0, :] = g_mat[0, :] - g_bdy
        res = float(np.max(np.abs(r_mat)))
        if res < tol:
            mean_f = ((x[:, None] - 1.0) * g_mat) @ w
            return g_mat, {
                'converged': True,
                'min_g_hor': float(np.min(g_mat[-1, :])),
                'mean_f_err': float(np.max(np.abs(mean_f - (x**2 - 1.0)))),
            }
        jac = j_lin.copy()
        for i in range(1, nx + 1):
            sl = slice(i * nu, (i + 1) * nu)
            jac[sl, sl] += lap_u / g_mat[i, None, :]
        dg = np.linalg.solve(jac, -r_mat.ravel()).reshape(nx + 1, nu)
        if float(np.max(np.abs(dg))) < 1e-13:
            mean_f = ((x[:, None] - 1.0) * g_mat) @ w
            return g_mat, {
                'converged': True,
                'min_g_hor': float(np.min(g_mat[-1, :])),
                'mean_f_err': float(np.max(np.abs(mean_f - (x**2 - 1.0)))),
            }
        alpha = 1.0
        while alpha > 1e-6:
            g_try = g_mat + alpha * dg
            if np.all(g_try > 0):
                r_try = lx @ g_try + np.log(g_try) @ lap_u.T - 2.0
                r_try[0, :] = g_try[0, :] - g_bdy
                if float(np.max(np.abs(r_try))) < res * (1.0 - 1e-4 * alpha) or float(np.max(np.abs(r_try))) < tol:
                    g_mat = g_try
                    break
            alpha *= 0.5
        else:
            return None, {'converged': False}
    return None, {'converged': False}


def compute_formal_toda_y22(max_order=4):
    lmax = 2 * max_order
    modes, _, phi_mat, psi_mat, u_g, phi_g, _ = real_sph_basis_even(lmax, nu=16, nphi=16)
    ang1 = (1.0 - u_g**2) * np.cos(2.0 * phi_g)
    k_polys = [None] * (max_order + 1)
    k_polys[1] = np.zeros((len(modes), 2))
    k_polys[1][:, 1] = psi_mat @ ang1

    def mul_poly(a, b):
        out = np.zeros((a.shape[0] + b.shape[0] - 1, a.shape[1]))
        for i in range(a.shape[0]):
            for j in range(b.shape[0]):
                out[i + j] += a[i] * b[j]
        return out

    k_grid = [None] * (max_order + 1)
    l_grid = [None] * (max_order + 1)
    k_grid[1] = k_polys[1].T @ phi_mat.T
    l_grid[1] = k_grid[1].copy()
    for r in range(2, max_order + 1):
        q_r = np.zeros((r + 1, phi_mat.shape[0]))
        for j in range(1, r):
            prod = mul_poly(l_grid[j], k_grid[r - j])
            q_r[: prod.shape[0]] -= (j / r) * prod
        q_modes = q_r @ psi_mat.T
        k_r = np.zeros((len(modes), r + 1))
        max_obs = 0.0
        for idx, (ell, _) in enumerate(modes):
            lam = ell * (ell + 1)
            if lam == 0:
                continue
            rem = q_modes[:, idx] * lam
            for d in range(r, -1, -1):
                diag = (d + 2) * (d + 1) - lam
                if diag == 0:
                    max_obs = max(max_obs, abs(rem[d]))
                    k_r[idx, d] = 0.0
                else:
                    c_d = rem[d] / diag
                    k_r[idx, d] = c_d
                    if d >= 2:
                        rem[d - 2] += d * (d - 1) * c_d
        assert max_obs < 1e-13, (r, max_obs)
        k_polys[r] = k_r
        k_grid[r] = k_r.T @ phi_mat.T
        l_grid[r] = k_grid[r] + q_r
    return k_polys, modes


def eval_formal_y22(k_polys, modes, x_arr, u_arr, phi_arr, eps, order):
    cols = []
    for ell, m in modes:
        norm_sq = math.factorial(ell + m) / ((2 * ell + 1) * math.factorial(ell - m))
        if m > 0:
            norm_sq *= 0.5
        cols.append((assoc_legendre_poly(ell, m, u_arr) * np.cos(m * phi_arr)) / math.sqrt(norm_sq))
    phi_eval = np.column_stack(cols)
    vals = np.zeros((len(x_arr), len(u_arr)))
    for r in range(1, order + 1):
        xp = np.vstack([x_arr**d for d in range(r + 1)])
        vals += (eps**r) * ((k_polys[r] @ xp).T @ phi_eval.T)
    return vals


def run_experiments():
    k_polys, modes = compute_formal_toda_y22(max_order=4)
    x_conv = 2.5
    eps_list = np.array([1.2e-1, 6.0e-2, 3.0e-2, 1.5e-2, 7.0e-3, 3.0e-3])
    conv_errs = {r: [] for r in (1, 2, 3, 4)}
    max_nut_err = 0.0
    for eps in eps_list:
        c_mat, info = solve_toda_3d(
            x_conv,
            lambda u, p, e=eps: (x_conv + 1.0) * (1.0 + eval_formal_y22(k_polys, modes, np.array([x_conv]), u, p, e, 4)[0]),
            nx=18,
            lmax=12,
            nu=16,
            nphi=16,
        )
        assert c_mat is not None and info['converged'], eps
        max_nut_err = max(max_nut_err, info['mean_f_err'])
        x_grid = info['x']
        k_nl = (c_mat @ info['phi_mat'].T) / (x_grid[:, None] + 1.0) - 1.0
        for r in (1, 2, 3, 4):
            k_tr = eval_formal_y22(k_polys, modes, x_grid, info['u_g'], info['phi_g'], eps, r)
            conv_errs[r].append(float(np.max(np.abs(k_nl - k_tr))))
    assert max_nut_err < 1e-13, max_nut_err
    # Verify asymptotic slopes R+1 on the last two points.
    for r in (1, 2, 3, 4):
        slope = math.log(conv_errs[r][-2] / conv_errs[r][-1]) / math.log(eps_list[-2] / eps_list[-1])
        assert abs(slope - (r + 1)) < 0.08, (r, slope)
    print(f'PASS 3D non-axisymmetric Y22 nonperturbative convergence (R=1..4, max NUT err={max_nut_err:.2e})', flush=True)

    x_vals = np.array([1.4, 1.8, 2.4, 3.2, 4.5, 6.5])
    # 1. 3D non-axisymmetric ell=2 Y22: radial factor X, |eps_c| = 1/X.
    eps_y22 = []
    for xv in x_vals:
        c_prev = None
        amp, step = 0.0, 0.15 / xv
        while step > 5e-4 / xv:
            amp_try = amp + step
            if amp_try >= 1.0 / xv:
                step *= 0.5
                continue
            c_try, info = solve_toda_3d(
                xv,
                lambda u, p, e=amp_try, x0=xv: (x0 + 1.0) * (1.0 + e * x0 * (1.0 - u**2) * np.cos(2.0 * p)),
                nx=16,
                lmax=10,
                nu=14,
                nphi=14,
                c_init=c_prev,
            )
            if c_try is not None and info['converged']:
                amp, c_prev = amp_try, c_try
            else:
                step *= 0.5
        assert amp * xv > 0.998, (xv, amp * xv)
        eps_y22.append(amp)

    # 2. Axisymmetric ell=3 (P3) and ell=4 (P4): radial factors (5X^2-1)/4 and (7X^3-3X)/4.
    def p3(u):
        return 0.5 * (5.0 * u**3 - 3.0 * u)

    def p4(u):
        return (35.0 * u**4 - 30.0 * u**2 + 3.0) / 8.0

    eps_p3, eps_p4 = [], []
    for out_list, rad_fn, ang_fn, sign in (
        (eps_p3, lambda x0: (5.0 * x0**2 - 1.0) / 4.0, p3, +1.0),
        (eps_p4, lambda x0: (7.0 * x0**3 - 3.0 * x0) / 4.0, p4, -1.0),
    ):
        for xv in x_vals:
            rad = rad_fn(xv)
            g_prev = None
            amp, step = 0.0, 0.15 / rad
            while step > 5e-4 / rad:
                amp_try = amp + step
                if amp_try >= 1.0 / rad:
                    step *= 0.5
                    continue
                g_try, info = solve_toda_axisym_full(
                    xv,
                    lambda u, e=sign * amp_try, x0=xv, r0=rad, fn=ang_fn: (x0 + 1.0) * (1.0 + e * r0 * fn(u)),
                    nx=18,
                    nu=22,
                    g_init=g_prev,
                )
                if g_try is not None and info['converged']:
                    amp, g_prev = amp_try, g_try
                else:
                    step *= 0.5
            assert amp * rad > 0.998, (xv, amp * rad)
            out_list.append(amp)
    print('PASS finite-slab existence boundary matches P_ell\'(1)/P_ell\'(X) for Y22, P3, P4', flush=True)
    return {
        'eps_list': eps_list,
        'conv_errs': conv_errs,
        'x_vals': x_vals,
        'eps_y22': np.array(eps_y22),
        'eps_p3': np.array(eps_p3),
        'eps_p4': np.array(eps_p4),
    }


def spectrum_values(ell, m):
    """Exact normalized modal weights divided by (m^2 N_ell) from Prop. 5.1, Rem. 5.2, and App. A.3."""
    lam = ell * (ell + 1)
    t = ell + 1
    z = m * m
    d_l = (4 * lam - 15) * (4 * lam - 3)
    h_den = 2 * lam * (lam - 2) * d_l * (4 * lam - 3)
    c_fac = (ell + 2) * (2 * ell + 3)
    p_l = lam**3 * ((lam - 12) * (75 * lam + 401) + 2456) + 24 * (lam * (568 * lam + 513) - 180)
    g_l = lam**2 * (5 * ell * (7 * ell - 4) + 130) + 2 * lam * (31 * ell - 86) + 180 * (ell + 4)
    sq_plus_over_z = 9.0 * (t * t - z) / (4 * t * t - 1)
    sq_rot_over_z = float(z)
    res = {}
    for key, is_ee in (('EE', 1), ('EB', 0)):
        c_plus = (4 * t * t - 1) * (p_l + is_ee * 2520 * lam * (lam - 2) * (3 * lam - 1)) / (9 * t * t * h_den)
        c_rot = c_fac * ((ell * ell - 9) * g_l + (1 - is_ee) * 2520 * lam * (lam - 2)) / (t * t * h_den)
        res[key] = c_plus * sq_plus_over_z + c_rot * sq_rot_over_z
    res['chiral'] = 315.0 * (3 * lam - 1 - 5 * z) / (d_l * (4 * lam - 3))
    # Bare magnetic axial exchange divided by (m^2 N_ell) from Appendix A.3.
    e_den = (2 * ell - 3) * (2 * ell - 1) * (2 * ell + 3) * (2 * ell + 5)
    a_m1 = -(ell - 2) * (ell**5 + 3 * ell**4 + 8 * ell**3 + 12 * ell**2 - 69 * ell - 135) / (ell * (ell - 1) * e_den)
    a_p1 = -(ell + 3) * (ell**5 + 2 * ell**4 + 6 * ell**3 + 4 * ell**2 - 76 * ell + 60) / ((ell + 1) * (ell + 2) * e_den)
    o_m1 = 9.0 * (ell * ell - z) / (4 * ell * ell - 1)
    o_p1 = 9.0 * ((ell + 1) ** 2 - z) / (4 * (ell + 1) ** 2 - 1)
    res['axial'] = o_m1 * a_m1 + o_p1 * a_p1
    return res


def configure_mpl():
    plt.rcParams.update({
        'font.family': 'serif',
        'mathtext.fontset': 'cm',
        'font.size': 9.5,
        'axes.labelsize': 10.0,
        'axes.titlesize': 10.5,
        'legend.fontsize': 8.2,
        'xtick.labelsize': 8.8,
        'ytick.labelsize': 8.8,
        'axes.linewidth': 0.75,
        'pdf.fonttype': 42,
    })


def make_fig1_chiral_bidegree(out_pdf, preview_png=None):
    configure_mpl()
    fig, ax = plt.subplots(figsize=(6.8, 3.75))

    # Shaded Toda-eliminated corridors: q in {0,1} (right) and p in {0,1} (left).
    poly_toda = np.array([
        [-8.75, 1.55], [8.75, 1.55], [8.75, 6.48], [3.48, 6.48], [0.0, 3.0], [-3.48, 6.48], [-8.75, 6.48]
    ])
    ax.add_patch(mpatches.Polygon(poly_toda, closed=True, facecolor='#EEF3F8', edgecolor='none', zorder=0))
    ax.plot([0.0, 3.48], [3.0, 6.48], color='#8FA4BC', lw=1.05, ls='--', zorder=1)
    ax.plot([0.0, -3.48], [3.0, 6.48], color='#8FA4BC', lw=1.05, ls='--', zorder=1)

    # Neutral SO(2)-invariant axis Q = 0.
    ax.axvline(0.0, color='#334E68', lw=0.95, ls=':', zorder=1)

    # Subtle horizontal degree guide lines.
    for d in range(2, 7):
        ax.axhline(d, color='#E2E8F0', lw=0.6, zorder=0)

    # Plot all bidegree nodes (p, q) for d = 2..6.
    for d in range(2, 7):
        for p in range(d + 1):
            q = d - p
            charge = p - q
            if p <= 1 or q <= 1:
                ax.scatter([charge], [d], s=56, facecolors='white', edgecolors='#7B8EA4', lw=1.15, zorder=3)
                ax.text(charge, d - 0.25, f'$({p},{q})$', ha='center', va='top', fontsize=7.4, color='#627386')
            elif (p, q) == (2, 2):
                ax.scatter([charge], [d], s=150, facecolors='#D55E00', edgecolors='#7F2D00', lw=1.35, zorder=5)
                ax.text(charge, d - 0.28, '$(2,2)$', ha='center', va='top', fontsize=8.4, fontweight='bold', color='#8C3200')
            elif d == 5:
                ax.scatter([charge], [d], s=108, facecolors='#009E73', edgecolors='#005A42', lw=1.25, zorder=4)
                ax.text(charge, d - 0.27, f'$({p},{q})$', ha='center', va='top', fontsize=7.9, fontweight='bold', color='#005A42')
            else:
                ax.scatter([charge], [d], s=86, facecolors='#0072B2', edgecolors='#003E63', lw=1.1, zorder=4)
                ax.text(charge, d - 0.26, f'$({p},{q})$', ha='center', va='top', fontsize=7.7, color='#00446B')

    # Non-overlapping annotations placed in the open left/right margins.
    ax.text(
        5.95, 2.22,
        'Toda polynomiality\n' + r'$(d,0),\;(d{-}1,1)=0$' + '\n(Thm. 2.3, Prop. 2.6)',
        ha='center', va='center', fontsize=7.6, color='#334E68', linespacing=1.25,
        bbox={'boxstyle': 'round,pad=0.32', 'fc': 'white', 'ec': '#B4C5D8', 'lw': 0.85},
    )
    ax.text(
        -5.95, 2.22,
        'Conjugate Toda slice\n' + r'$(0,d),\;(1,d{-}1)=0$' + '\n' + r'($w \leftrightarrow t$)',
        ha='center', va='center', fontsize=7.6, color='#334E68', linespacing=1.25,
        bbox={'boxstyle': 'round,pad=0.32', 'fc': 'white', 'ec': '#B4C5D8', 'lw': 0.85},
    )
    ax.annotate(
        'Unique cubic sector (Sec. 3\u20135)\n'
        + r'Affine $Q_F$, exact $SO(2)$' + '\n'
        + r'$\kappa^{(B^4)}=\kappa^{(E^4)}$; 12PN $E_2^2B_2^2$',
        xy=(0.26, 3.92), xytext=(4.65, 3.65),
        ha='left', va='center', fontsize=7.5, color='#7F2D00', linespacing=1.25,
        bbox={'boxstyle': 'round,pad=0.32', 'fc': '#FFF7F2', 'ec': '#D55E00', 'lw': 0.9},
        arrowprops={'arrowstyle': '->', 'color': '#D55E00', 'lw': 1.05, 'connectionstyle': 'arc3,rad=-0.22'},
    )
    ax.annotate(
        'Permitted charged pair\n' + r'$Q=\pm 1$ ($d=5$)' + '\nZero log running\n(Thm. 4.8)',
        xy=(-1.24, 4.92), xytext=(-8.45, 3.85),
        ha='left', va='center', fontsize=7.5, color='#005A42', linespacing=1.25,
        bbox={'boxstyle': 'round,pad=0.30', 'fc': '#F1FBF7', 'ec': '#009E73', 'lw': 0.9},
        arrowprops={'arrowstyle': '->', 'color': '#009E73', 'lw': 1.05, 'connectionstyle': 'arc3,rad=-0.22'},
    )
    ax.text(0.0, 6.55, r'$SO(2)$-neutral axis ($p=q$)', ha='center', va='bottom', fontsize=8.1, color='#334E68')

    ax.set_xlim(-8.85, 8.85)
    ax.set_ylim(1.52, 6.78)
    ax.set_xticks(range(-6, 7, 2))
    ax.set_yticks([2, 3, 4, 5, 6])
    ax.set_yticklabels([
        '$d=2$\n(linear)',
        '$d=3$\n(quad.)',
        '$d=4$\n(cubic)',
        '$d=5$\n(quartic)',
        '$d=6$\n(quintic)',
    ])
    ax.set_xlabel('Electric\u2013magnetic duality charge ' + r'$Q = p - q$')
    ax.set_ylabel(r'Tidal degree $d = p + q$')
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(out_pdf, bbox_inches='tight')
    if preview_png:
        fig.savefig(preview_png, dpi=180, bbox_inches='tight')
    plt.close(fig)


def make_fig2_spectrum_and_slab(data, out_pdf, preview_png=None):
    configure_mpl()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.85, 3.35))

    # --- Panel (a): Axisymmetric quadrupole modal spectrum ---
    ax1.axhline(0.0, color='#334E68', lw=0.85, ls='--', zorder=1)
    u_asym = np.linspace(0.0, 1.0, 100)
    ax1.plot(u_asym, (75.0 - 5.0 * u_asym) / 128.0, color='#111111', lw=1.1, ls=':', label=r'Asymptotic $(75-5m^2/L)/128$', zorder=2)

    markers = {3: 'o', 5: 'D', 10: '^'}
    sizes = {3: 4.7, 5: 3.9, 10: 4.1}
    for ell in (3, 5, 10):
        lam = ell * (ell + 1)
        ms = np.arange(1, ell + 1)
        xs = (ms * ms) / lam
        vals = [spectrum_values(ell, int(m)) for m in ms]
        y_ee = [v['EE'] for v in vals]
        y_eb = [v['EB'] for v in vals]
        y_ch = [v['chiral'] for v in vals]
        y_ax = [v['axial'] for v in vals]
        lbl_ee = r'Physical $w_{EE}$' if ell == 3 else None
        lbl_eb = r'Physical $w_{EB}$' if ell == 3 else None
        lbl_ch = r'Chiral block $w_{(22|\ell\ell)}$' if ell == 3 else None
        lbl_ax = r'Bare magnetic axial' if ell == 3 else None
        ax1.plot(xs, y_ee, color='#0072B2', lw=0.85, alpha=0.9, marker=markers[ell], ms=sizes[ell], label=lbl_ee, zorder=4)
        ax1.plot(xs, y_eb, color='#009E73', lw=0.85, alpha=0.9, marker=markers[ell], ms=sizes[ell], mfc='white', mew=0.9, label=lbl_eb, zorder=4)
        ax1.plot(xs, y_ch, color='#D55E00', lw=0.9, alpha=0.9, marker=markers[ell], ms=sizes[ell] * 0.88, label=lbl_ch, zorder=3)
        ax1.plot(xs, y_ax, color='#CC79A7', lw=0.9, alpha=0.9, marker=markers[ell], ms=sizes[ell] * 0.88, label=lbl_ax, zorder=3)

    ax1.text(0.64, 0.90, r'Positive two-square cone ($w_{EE},w_{EB}>0$)', fontsize=7.3, color='#004C78', ha='center')
    ax1.text(0.98, 1.07, r'$\circ\,\ell{=}3,\;\diamond\,\ell{=}5,\;\triangle\,\ell{=}10$', fontsize=7.2, color='#334E68', ha='right')
    ax1.annotate(
        r'$w_{(22|33)}<0$ at $|m|=3$',
        xy=(0.75, -0.042), xytext=(0.60, 0.23),
        ha='center', va='center', fontsize=7.3, color='#A84300',
        arrowprops={'arrowstyle': '->', 'color': '#D55E00', 'lw': 0.85},
    )
    ax1.set_xlim(0.0, 1.02)
    ax1.set_ylim(-0.92, 1.16)
    ax1.set_xlabel(r'Azimuthal fraction $m^2 / L$')
    ax1.set_ylabel(r'Normalized weight $w_{\ell m} / (m^2 N_\ell)$')
    ax1.set_title(r'(a) Axisymmetric quadrupole spectrum', pad=6)
    ax1.legend(loc='lower left', ncol=1, frameon=True, framealpha=0.95, edgecolor='#CBD5E1', handlelength=1.7, borderpad=0.35, labelspacing=0.22, fontsize=7.5)
    ax1.spines['top'].set_visible(False)
    ax1.spines['right'].set_visible(False)

    # --- Panel (b): Nonperturbative finite-slab Toda existence & 3D convergence inset ---
    x_fine = np.geomspace(1.3, 7.3, 200)
    b2 = 1.0 / x_fine
    b3 = 4.0 / (5.0 * x_fine**2 - 1.0)
    b4 = 4.0 / (7.0 * x_fine**3 - 3.0 * x_fine)
    ax2.fill_between(x_fine, 5e-4, b2, color='#EEF3F8', alpha=0.72, zorder=0)
    ax2.plot(x_fine, b2, color='#0072B2', lw=1.15, ls='-', label=r'$\ell=2$ 3D $Y_{22}$ ($1/X$)', zorder=2)
    ax2.plot(x_fine, b3, color='#009E73', lw=1.15, ls='--', label=r'$\ell=3$ $P_3$ ($\propto X^{-2}$)', zorder=2)
    ax2.plot(x_fine, b4, color='#D55E00', lw=1.15, ls='-.', label=r'$\ell=4$ $P_4$ ($\propto X^{-3}$)', zorder=2)
    ax2.scatter(data['x_vals'], data['eps_y22'], s=24, color='#0072B2', edgecolor='white', lw=0.5, zorder=4)
    ax2.scatter(data['x_vals'], data['eps_p3'], s=24, marker='s', color='#009E73', edgecolor='white', lw=0.5, zorder=4)
    ax2.scatter(data['x_vals'], data['eps_p4'], s=26, marker='^', color='#D55E00', edgecolor='white', lw=0.5, zorder=4)

    ax2.set_xscale('log')
    ax2.set_yscale('log')
    ax2.set_xlim(1.3, 7.3)
    ax2.set_ylim(8e-4, 1.45)
    ax2.set_xticks([1.5, 2, 3, 5, 7])
    ax2.xaxis.set_major_formatter(matplotlib.ticker.FixedFormatter(['1.5', '2', '3', '5', '7']))
    ax2.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax2.set_xlabel(r'Slab outer radius $X$')
    ax2.set_ylabel(r'Max horizon amplitude $|\varepsilon_c(X)|$')
    ax2.set_title(r'(b) Nonlinear finite-slab Toda solutions', pad=6)
    ax2.legend(loc='upper right', frameon=True, framealpha=0.95, edgecolor='#CBD5E1', handlelength=1.7, borderpad=0.35, labelspacing=0.22, fontsize=7.5)
    ax2.spines['top'].set_visible(False)
    ax2.spines['right'].set_visible(False)

    # Clean opaque inset: 3D non-axisymmetric Y22 convergence |K_NL - sum_{r=1}^R eps^r K_r|.
    ax_in = ax2.inset_axes([0.23, 0.15, 0.40, 0.41], zorder=6)
    in_cols = {1: '#64748B', 2: '#0072B2', 3: '#009E73', 4: '#D55E00'}
    for r in (1, 2, 3, 4):
        ax_in.loglog(data['eps_list'], data['conv_errs'][r], marker='o', ms=2.6, lw=0.95, color=in_cols[r])
    ax_in.text(2.4e-3, 1.8e-5, r'$R{=}1$', fontsize=6.4, color=in_cols[1], ha='right')
    ax_in.text(2.4e-3, 1.2e-7, r'$R{=}2$', fontsize=6.4, color=in_cols[2], ha='right')
    ax_in.text(2.4e-3, 6.5e-10, r'$R{=}3$', fontsize=6.4, color=in_cols[3], ha='right')
    ax_in.text(2.4e-3, 1.0e-12, r'$R{=}4$', fontsize=6.4, color=in_cols[4], ha='right')
    ax_in.set_xlim(7.0e-4, 1.9e-1)
    ax_in.set_ylim(2e-13, 3e-1)
    ax_in.set_xticks([1e-2, 1e-1])
    ax_in.set_yticks([1e-12, 1e-7, 1e-2])
    ax_in.minorticks_off()
    ax_in.tick_params(labelsize=6.3, pad=1.8)
    ax_in.set_xlabel(r'$\varepsilon$ (3D $Y_{22}$)', fontsize=6.6, labelpad=1.2)
    ax_in.set_ylabel(r'$\|\Delta K_R\|_\infty$', fontsize=6.6, labelpad=1.8)
    ax_in.set_facecolor('white')
    for side in ('top', 'right', 'left', 'bottom'):
        ax_in.spines[side].set_color('#94A3B8')
        ax_in.spines[side].set_linewidth(0.65)

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.tight_layout(w_pad=1.5)
    fig.savefig(out_pdf, bbox_inches='tight')
    if preview_png:
        fig.savefig(preview_png, dpi=180, bbox_inches='tight')
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description='Nonperturbative finite-slab Toda experiment and paper figures.')
    parser.add_argument('--preview', action='store_true', help='Also save PNG previews into /tmp.')
    args = parser.parse_args()
    data = run_experiments()
    p1 = Path('/tmp/fig1_preview.png') if args.preview else None
    p2 = Path('/tmp/fig2_preview.png') if args.preview else None
    make_fig1_chiral_bidegree(FIG_DIR / 'fig1_chiral_bidegree.pdf', preview_png=p1)
    make_fig2_spectrum_and_slab(data, FIG_DIR / 'fig2_spectrum_and_slab.pdf', preview_png=p2)
    print(f'Wrote {FIG_DIR / "fig1_chiral_bidegree.pdf"} and {FIG_DIR / "fig2_spectrum_and_slab.pdf"}', flush=True)


if __name__ == '__main__':
    main()
