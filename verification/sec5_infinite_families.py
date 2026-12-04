"""Symbolic Gegenbauer reduction of the electric (2,2,l,l+d) families."""

import sys
from collections import Counter
from functools import cache
from pathlib import Path

import sympy as sp

ELL, U = sp.symbols("ell u", integer=True)
X, H = sp.symbols("x h")
Q = sp.symbols("q:4")
P = sp.symbols("p:4")
RADIAL_GENERATORS = (X, H, *Q, *P)
RADIAL_DOMAIN = sp.QQ.frac_field(ELL, U)



def eigen(n):
    return n * (n + 1)


def contact(ranks):
    a = tuple(map(eigen, ranks[:3]))
    q, p = Q, P
    integral = 0
    for k in range(3):
        i, j = (idx for idx in range(3) if idx != k)
        integral += 8 * a[k] * (a[k] - 2) * X**2 * sp.prod(q)
        integral += (a[k] - 2) * (sum(a) + a[k] - 4) * q[k] * p[i] * p[j] * q[3]
        integral += 2 * X * (2*a[i]*(a[i]-3) + 2*a[j]*(a[j]-3) + a[k]*(a[i]+a[j]-4) + 8) * p[k] * q[i] * q[j] * q[3]
    return contract(ranks, integral * H**2 * 16 / sp.prod(v - 2 for v in a))


def axial(ranks, spin):
    a, b, c, d = map(eigen, ranks)
    u = eigen(spin)
    q, p = Q, P
    w = q[0]*p[1] - p[0]*q[1]
    return contract(ranks, H**2 * 4/(u*(u-2)) * q[3] * (
        (b-a)*H**2*q[0]*q[1]*q[2] + 2*w*(H*p[2] + 2*(u-2)/((c-2)*d)*(p[2]+2*X*q[2]))
    ))


def polar(ranks, spin, radial_modes):
    a, b, c, d = map(eigen, ranks)
    u = eigen(spin)
    q, p = Q, P
    f = tuple(P[i] + 2*X*Q[i] for i in range(4))
    h2 = 4*((a-b)**2 - u*(a+b))/(u*(u-2))*q[0]*q[1]
    s = source(a, b, u, q[0], q[1], p[0], p[1])
    local = H**2 * (
        s * (((c-d)/u - (c-d-2)/(u-2) - 4/(c-2))*p[2]*q[3]
             - (4*(c+d-u)/(d*(d-2)) + 8/(c-2))*X*q[2]*q[3]
             + ((c-d+2)/(u-2) - (c-d)/u - 2*(c+d-u)/(d*(d-2)))*q[2]*p[3])
        + h2 * (2/(u-2)*(4*q[2]*q[3]+p[2]*p[3])
                - ((u-c)**2-d*(u+c))/((c-2)*(d-2)*d)*f[2]*f[3]
                - (c+3*d-u)/d*H*q[2]*q[3] + (c+d-u)/4*H**2*q[2]*q[3] - H*p[2]*p[3])
    )
    local += H*2/(u*(u-2)) * (
        16*u*(a+b-4)/((a-2)*(b-2))*X*q[0]*q[1]
        + ((a-b-u)*H+8*u/(a-2))*p[0]*q[1]
        + ((b-a-u)*H+8*u/(b-2))*q[0]*p[1]
    ) * (
        16*X*q[2]*q[3] - (8+d*H)*p[2]*q[3] - (8+c*H)*q[2]*p[3] + 4*X*p[2]*p[3]
    )
    local += H/(u-2) * (
        2*(a+b-u)*H**2*q[0]*q[1]+16*u/((a-2)*(b-2))*f[0]*f[1]
    ) * (4*q[2]*q[3]+p[2]*p[3])
    result = contract(ranks, local)
    for n in radial_modes:
        left = source_projection(ranks[:2], n, u)
        right = source_projection(ranks[2:], n, u)
        if n == 3:
            assert ranks[:2] == (2, 2)
            result += left * right / (low_norm(3) * (eigen(n)-u))
        else:
            result += left * right / (norm_ratio(n-2) * (eigen(n)-u))
    result = sp.cancel(result)
    if spin == U:
        result = sp.cancel(result.subs(U, 0))
        assert not result.has(sp.nan, sp.zoo, sp.oo), (ranks, radial_modes)
    return sp.factor(result)


def source(a, b, u, q1, q2, p1, p2):
    """The polar source divided by h = x²−1 (paper, Eq. E7)."""
    h2 = 4*((a-b)**2-u*(a+b))/(u*(u-2))
    return (-(h2-8*a/(b-2)-8*b/(a-2))*X*q1*q2
            +(h2/2+6-2*(a-b)/u+4*b/(a-2))*p1*q2
            +(h2/2+6+2*(a-b)/u+4*a/(b-2))*q1*p2)


def source_projection(pair, n, u):
    s = source(*map(eigen, pair), u, Q[0], Q[1], P[0], P[1])
    if pair == (2, 2):
        assert n == 3
        return sp.cancel(s.subs({Q[0]: 1, Q[1]: 1, P[0]: 2*X, P[1]: 2*X}) / X) * low_norm(3)
    return contract((*pair, n, sp.Integer(2)), H**2*s*Q[2]*Q[3])


@cache
def contract(ranks, expr):
    """Integrate a four-profile expression, divided by N_l, using two high slots."""
    high = tuple(i for i, n in enumerate(ranks) if sp.sympify(n).has(ELL))
    assert len(high) == 2, ranks
    low = tuple(i for i in range(4) if i not in high)
    low_polys = {Q[i]: {2: 1, 3: X}[ranks[i]] for i in low}
    low_polys.update({P[i]: 2*X*low_polys[Q[i]]+(X**2-1)*sp.diff(low_polys[Q[i]], X) for i in low})
    expr = radial_polynomial(expr)
    moments = Counter()
    for powers, coeff in expr.terms():
        xp, hp = powers[:2]
        derivatives = powers[6:]
        assert hp >= 1 and all(powers[2+i]+derivatives[i] == 1 for i in range(4)), powers
        low_poly = sp.Poly(X**xp*(X**2-1)**(hp-1 if hp == 1 else hp-2) * sp.prod(
            low_polys[(P if derivatives[i] else Q)[i]] for i in low
        ), X)
        assert low_poly.degree() <= 8
        assert all(r-ELL >= -1 for r in (ranks[i] for i in high))
        for (power,), factor in low_poly.terms():
            moments[power, min(hp, 2), *(derivatives[i] for i in high)] += factor*coeff
    return sp.cancel(sum(
        sp.cancel(coefficient)*moment(ranks[high[0]]-2, ranks[high[1]]-2, *key)
        for key, coefficient in moments.items() if coefficient
    ))


@cache
def moment(a, b, power, weight, pa, pb):
    result = 0
    for i, ai in profile(a, pa):
        for j, bj in profile(b, pb):
            for k, ck in x_steps(i, power):
                result += ai*bj*ck*gram(k, j, weight)
    return sp.cancel(result)


def profile(n, derivative):
    if derivative:
        return ((n+1, n+2), (n-1, -(n+3)*beta(n)))
    return ((n, 1),)


@cache
def x_steps(n, power):
    if not power:
        return ((n, 1),)
    result = Counter()
    for k, c in x_steps(n, power-1):
        result[k+1] += c
        result[k-1] += c*beta(k)
    return tuple((k, sp.cancel(c)) for k, c in result.items())


def beta(n):
    return n*(n+4)/((2*n+3)*(2*n+5))


@cache
def norm_ratio(n):
    offset = int(n-(ELL-2))
    if offset >= 0:
        return sp.prod(beta(ELL-2+i) for i in range(1, offset+1))
    return 1/sp.prod(beta(n+i) for i in range(1, 1-offset))


def low_norm(n):
    assert n == 3
    return sp.Rational(16, 105)


@cache
def gram(a, b, weight):
    delta = int(a-b)
    if weight == 2:
        return norm_ratio(a) if delta == 0 else 0
    assert weight == 1
    if delta % 2:
        return 0
    lo = a if delta <= 0 else b
    # The monic conversion c_lo/c_hi is the product of successive leading-coefficient ratios.
    return -(2*lo+5)/4 * norm_ratio(lo) * sp.prod((lo+i)/(2*lo+2*i+3) for i in range(1, abs(delta)+1))


def radial_family(d):
    direct = (sp.Integer(2), sp.Integer(2), ELL, ELL+d)
    crossed = (sp.Integer(2), ELL, sp.Integer(2), ELL+d)
    js = (0, 2, 4) if d == 0 else (2, 4)
    ks = range(-2, 3) if d == 0 else range(3)
    direct_exchanges = {j: polar(direct, U if j == 0 else sp.Integer(j), (3,)) for j in js}
    crossed_exchanges = {k: (axial(crossed, ELL+k) if k % 2 else polar(
        crossed, ELL+k, (ELL-1, ELL+1) if d == 0 else (ELL+1,),
    )) for k in ks}
    return contact(direct), direct_exchanges, crossed_exchanges


@cache
def crossed_weight(d, j, k):
    """Eq. E5 for (13|24), on the nonvanishing even direct channels."""
    low = 4 if d == 0 else 3
    high = ELL+d
    jp = ELL+k
    axial_pair = k % 2
    axial_direct = j % 2
    ma, mb = (-1, 1) if axial_direct else (0, 0)
    a, b = (-1, 1) if axial_pair else (0, 0)
    symbol_data = (
        (racah_6j(2, 2, j, high, ELL, jp, low), 1),
        (racah_3j(2, ELL, jp, a, b, low), 1),
        (racah_3j(2, high, jp, a, b, low), 1),
        (racah_3j(2, 2, j, ma, mb, low), -1),
        (racah_3j(ELL, high, j, ma, mb, low), -1),
    )
    factors = Counter()
    scalar = sp.Integer(1)
    phase = ELL+2+axial_pair-axial_direct
    for (radicand, tail, sign), exponent in symbol_data:
        assert all(arg.coeff(ELL) >= 0 and arg.subs(ELL, low) >= 0 for arg in radicand)
        for key, count in radicand.items():
            factors[key] += count*exponent
        scalar *= tail**exponent
        phase += sign*exponent
    red_squared = (36*eigen(ELL)*eigen(high))**(axial_pair-axial_direct)
    if (phase- phase.subs(ELL, 0)).coeff(ELL) % 2:
        raise AssertionError((d, j, k, phase))
    return sp.factor((2*jp+1)*(-1)**phase.subs(ELL, 0)*scalar*positive_root(
        factorial_ratio(factors)*red_squared, low,
    ))


def racah_3j(a, b, c, ma, mb, low):
    mc = -ma-mb
    zmin = maximum((0, b-c-ma, a+mb-c), low)
    zmax = minimum((a+b-c, a-ma, b+mb), low)
    base, tail = racah_sum(zmin, zmax, low, lambda z: counts((), (
        z, a+b-c-z, a-ma-z, b+mb-z, c-b+ma+z, c-a-mb+z,
    )))
    radicand = triangle(a, b, c)
    radicand.update(counts((a+ma, a-ma, b+mb, b-mb, c+mc, c-mc), ()))
    radicand.update({key: 2*value for key, value in base.items()})
    return radicand, tail, a-b-mc+zmin


def racah_6j(a, b, c, d, e, f, low):
    triples = ((a, b, c), (a, e, f), (d, b, f), (d, e, c))
    lower = [sum(t) for t in triples]
    upper = [a+b+d+e, a+c+d+f, b+c+e+f]
    zmin = maximum(lower, low)
    zmax = minimum(upper, low)
    base, tail = racah_sum(zmin, zmax, low, lambda z: counts(
        (z+1,), (*[z-t for t in lower], *[t-z for t in upper]),
    ))
    radicand = Counter()
    for t in triples:
        radicand.update(triangle(*t))
    radicand.update({key: 2*value for key, value in base.items()})
    return radicand, tail, zmin


def triangle(a, b, c):
    return counts((a+b-c, a-b+c, -a+b+c), (a+b+c+1,))


def counts(numerator, denominator):
    counts = Counter(map(sp.expand, numerator))
    counts.subtract(map(sp.expand, denominator))
    return counts


def maximum(bounds, low):
    offsets = tuple(map(sp.expand, bounds))
    winner = max(offsets, key=lambda x: (x.coeff(ELL), x.subs(ELL, 0)))
    assert all(winner.subs(ELL, low) >= x.subs(ELL, low) for x in offsets)
    return winner


def minimum(bounds, low):
    return -maximum((-x for x in bounds), low)


def racah_sum(zmin, zmax, low, summand):
    width = int(zmax-zmin)
    assert width >= 0
    base = summand(zmin)
    tail = 0
    for offset in range(width+1):
        term = summand(zmin+offset)
        assert all(arg.coeff(ELL) >= 0 and arg.subs(ELL, low) >= 0 for arg in term)
        term.subtract(base)
        tail += (-1)**offset*factorial_ratio(term)
    return base, sp.factor(tail)


def factorial_ratio(factors):
    groups = {}
    value = sp.Integer(1)
    for arg, count in sorted(factors.items(), key=lambda item: (item[0].coeff(ELL), item[0].subs(ELL, 0))):
        if count == 0:
            continue
        slope = arg.coeff(ELL)
        if slope == 0:
            value *= sp.factorial(arg)**count
            continue
        base, balance = groups.get(slope, (arg, 0))
        groups[slope] = (base, balance+count)
        value *= sp.sympify(sp.prod(base+i for i in range(1, int(arg-base)+1)))**count
    assert all(balance == 0 for _, balance in groups.values()), factors
    return sp.factor(value)


def positive_root(expr, low):
    n, d = sp.fraction(sp.factor(expr))
    p, q = (sp.factor_list(part) for part in (n, d))
    assert all(k % 2 == 0 for _, k in p[1]+q[1]), expr
    scale = sp.sqrt(sp.sympify(p[0])/q[0])
    assert scale.is_Rational, expr
    out = scale*sp.prod(f**(k//2) for f, k in p[1])/sp.prod(f**(k//2) for f, k in q[1])
    for f, _ in p[1]+q[1]:
        assert not sp.Poly(f, ELL).count_roots(low, sp.oo), f
    assert out.subs(ELL, low) != 0
    return out*sp.sign(out.subs(ELL, low))


def electric_braces(d):
    contact_term, direct, crossed = radial_family(d)
    return {j: sp.factor(contact_term + exchange + 2*sum(
        crossed_weight(d, j, k)*term for k, term in crossed.items()
    )) for j, exchange in direct.items()}


def mixed_braces(d):
    """EE|BB, with both quadrupoles electric and both higher ranks magnetic."""
    ranks = (2, 2, ELL, ELL+d)
    ks = (-2, 0, 2) if d == 0 else (0, 2)
    js = (0, 2, 4) if d == 0 else (2, 4)
    radial_modes = (ELL-1, ELL+1) if d == 0 else (ELL+1,)
    return {j: sp.factor(mixed_direct(ranks, j) + 2*sum(
        crossed_weight(d, j, k)*mixed_crossed(ELL, ELL+d, ELL+k, radial_modes)
        for k in ks
    )) for j in js}


def mixed_direct(ranks, j):
    x = X
    h = x**2-1
    u = sp.Integer(eigen(j))
    c, d = map(eigen, ranks[2:])
    h2, phi_prime, k = quadrupole_pair(j, True)
    metric = k-h2/2
    contact = 8*(4*x**2*h+(12-u)/2*h**2-16*x**2)
    # The low quadrupole factors in this polynomial have already been evaluated.
    exchange = H*metric*(P[2]*P[3]+4*Q[2]*Q[3])+H**2*(8*phi_prime+(c+d-u)/4*h2)*Q[2]*Q[3]
    return contract(ranks, (H**2*contact*Q[2]*Q[3]+exchange)*Q[0]*Q[1])


def mixed_crossed(a, b, j, radial_modes):
    return mixed_spectral(a, b, j, radial_modes, (False, False))


def magnetic_braces(d):
    direct = (2, 2, ELL, ELL+d)
    crossed = (2, ELL, 2, ELL+d)
    js = (0, 2, 4) if d == 0 else (2, 4)
    ks = range(-2, 3) if d == 0 else range(3)
    contact_term = contract(direct, 64*H**3*sp.prod(Q))
    crossed_terms = {k: magnetic_exchange(crossed, ELL+k, bool(k % 2)) for k in ks}
    return {j: sp.factor(contact_term + magnetic_exchange(direct, j, False) + 2*sum(
        crossed_weight(d, j, k)*term for k, term in crossed_terms.items()
    )) for j in js}


def magnetic_exchange(ranks, j, axial_pair):
    c, d = map(eigen, ranks[2:])
    u = sp.sympify(eigen(j))
    if axial_pair:
        w12 = Q[0]*P[1]-P[0]*Q[1]
        w34 = Q[2]*P[3]-P[2]*Q[3]
        return contract(ranks, -4/(u*(u-2))*H**3*w12*w34)
    if ranks[1] == 2:
        h2, phi_prime, k = quadrupole_pair(j, False)
        left_factors = Q[0]*Q[1]
    else:
        h2, phi_prime, k = quadrupole_high_pair(ranks[1], u, False)
        left_factors = Q[0]
    metric = k-h2/2
    exchange = H*metric*(P[2]*P[3]+4*Q[2]*Q[3])+H**2*(8*phi_prime+(c+d-u)/4*h2)*Q[2]*Q[3]
    return contract(ranks, exchange*left_factors)


def quadrupole_high_pair(n, u, electric):
    q, p = Q[1], P[1]
    lam = eigen(n)
    hc = 4*((6-lam)**2-u*(6+lam))/(u*(u-2))
    h2 = hc*H**2*q
    a, b = -12-4*(6-lam)/u, hc/2-6+2*(6-lam)/u
    linear_k = -4/(lam-2)*(p+2*X*q)
    if electric:
        a += 24+4*lam+48/(lam-2)
        b += 12+24/(lam-2)
    upper = (a+n*b)/(eigen(n+1)-u)
    lower = (a-(n+1)*b)/(eigen(n-1)-u)
    phi_over_h = (sp.cancel((upper*(n+1)+lower*n)/(2*n+1))*X*q
                  + sp.cancel((upper-lower)/(2*n+1))*p)

    def scaled_derivative(expr):
        return (H*(sp.diff(expr, X)+2*X*sp.diff(expr, H)) + (p-2*X*q)*sp.diff(expr, q)
                + ((lam*H+4)*q-2*X*p)*sp.diff(expr, p))

    sx = -H*((6-lam-u)*2*X*q+(lam-6-u)*p)
    trace = -2*(6+lam-u)*H**2*q
    if electric:
        sx += 2*u*linear_k-8*u*X*q
        trace += 4*u*X*linear_k
    kp = radial_polynomial(X*hc*H*q-4*phi_over_h-2/u*sx).as_expr()
    phi_prime = 2*X*phi_over_h+scaled_derivative(phi_over_h)
    k = radial_polynomial(
        (4*X*kp+scaled_derivative(kp)-X*hc*(4*X*H*q+H*(p-2*X*q))-(u/2+2)*h2-trace)/(u-2),
    ).as_expr()
    assert radial_polynomial((scaled_derivative(k)-H*kp).subs(H, X**2-1)).is_zero
    return h2, phi_prime, k


def radial_polynomial(expr):
    return sp.Poly(expr, *RADIAL_GENERATORS, domain=RADIAL_DOMAIN)


def quadrupole_pair(j, electric):
    x = X
    h = x**2-1
    u = sp.Integer(eigen(j))
    if j == 0:
        h2 = 4*x**4-12*x**2+12
        phi_prime = 18*x**2-4 if electric else 4-6*x**2
        return h2, phi_prime, 0
    hc = -48/(u-2)
    h2 = hc*h**2
    mode_coefficient = (hc+(72 if electric else -24))/(12-u)
    phi_prime = mode_coefficient*(3*x**2-1)
    kp = x*((hc-8)*h+(32 if electric else 0)-4*mode_coefficient)
    trace = -2*(12-u)*h**2-(16*u*x**2 if electric else 0)
    k = (4*x*kp+h*sp.diff(kp, x)-x*sp.diff(h2, x)-(u/2+2)*h2-trace)/(u-2)
    assert sp.expand(sp.diff(k, x)-kp) == 0
    return h2, phi_prime, k


def complementary_mixed_braces(d):
    """The remaining EEBB orderings: BBEE and two EB|EB representatives."""
    ranks = (2, 2, ELL, ELL+d)
    js = (0, 2, 4) if d == 0 else (2, 4)
    ks = range(-2, 3) if d == 0 else range(3)
    modes = (ELL-1, ELL+1) if d == 0 else (ELL+1,)
    high_e = {k: mixed_spectral(ELL, ELL+d, ELL+k, modes, (True, True)) for k in ks if k % 2 == 0}
    alt_pos = tuple(alternating_crossed(a, b, ks, modes) for a, b in ((ELL, ELL+d), (ELL+d, ELL)))

    def combine(direct, crossed, j, factor):
        return sp.factor(direct + factor*sum(crossed_weight(d, j, k)*term for k, term in crossed.items()))

    swapped = {j: combine(high_e_direct(ranks, j), high_e, j, 2) for j in js}
    all_js = range(5) if d == 0 else range(2, 5)
    alternating = []
    for which, (ee, eb) in zip((2, 3), alt_pos, strict=True):
        terms = {}
        for j in all_js:
            if j % 2 == 0:
                direct = eb_direct(ranks, j, which)
                crossed = {k: ee[k]+eb[k] for k in ks}
            else:
                direct = 0
                sign = 1 if which == 2 else -1
                crossed = {k: sign*(ee[k]-eb[k]) for k in ks}
            terms[j] = combine(direct, crossed, j, 1)
        alternating.append(terms)
    return swapped, tuple(alternating)


def alternating_crossed(a, b, offsets, modes):
    ranks = (2, a, 2, b)
    ee, eb = {}, {}
    for offset in offsets:
        j = ELL+offset
        u = eigen(j)
        if offset % 2:
            ee[offset] = magnetic_exchange(ranks, j, True)
            eb[offset] = 0
            continue
        c, d = map(eigen, (2, b))
        h2, phi_prime, k = quadrupole_high_pair(a, u, True)
        metric = k-h2/2
        exchange = H*metric*(P[2]*P[3]+4*Q[2]*Q[3])+H**2*(8*phi_prime+(c+d-u)/4*h2)*Q[2]*Q[3]
        ee[offset] = contract(ranks, exchange*Q[0] + mixed_contact(ranks, u))
        eb[offset] = mixed_spectral(a, b, j, modes, (True, False))
    return ee, eb


def mixed_spectral(a, b, j, modes, electric_high):
    def coefficient(rank, n, high_e):
        lam = eigen(rank)
        xcoef, pcoef = ((8+48/(lam-2), 8+24/(lam-2)) if high_e else (4*lam+16, 4))
        if n-rank == 1:
            return xcoef+rank*pcoef
        assert n-rank == -1
        return beta(rank-2)*(xcoef-(rank+1)*pcoef)

    return sum(coefficient(a, n, electric_high[0])*coefficient(b, n, electric_high[1])*norm_ratio(n-2)
               /(eigen(n)-eigen(j)) for n in modes)


def eb_direct(ranks, j, electric_slot):
    magnetic_slot = 5-electric_slot
    lam_b = eigen(ranks[magnetic_slot])
    q_e, p_e = Q[electric_slot], P[electric_slot]
    q_b, p_b = Q[magnetic_slot], P[magnetic_slot]
    s = -lam_b*linear_k(ranks, electric_slot)*q_b+4*q_e*p_b+8*p_e*q_b
    return 48/(12-sp.Integer(eigen(j)))*contract((3, 2, *ranks[2:]), H**2*Q[0]*Q[1]*s)


def high_e_direct(ranks, j):
    # The electric high-rank pair is placed first; the two magnetic tides are T_2.
    ranks = (*ranks[2:], 2, 2)
    a, b = map(eigen, ranks[:2])
    u = sp.Integer(eigen(j))
    q, p = Q, P
    ka, kb = (linear_k(ranks, i) for i in (0, 1))
    trace = -2*(a+b-u)*H**2*q[0]*q[1]-u*ka*kb
    dprod = -4*(q[0]*kb+ka*q[1])
    if j == 0:
        dxx = H*(-4*p[0]*p[1]+16*q[0]*q[1])-4*((p[0]-2*X*q[0])*kb+ka*(p[1]-2*X*q[1]))+2*X*dprod
        exchange = H**2*(2*dxx-3*trace)
        projection = 0
    else:
        w = 4*H*(X**2+1)
        h2 = 4*((a-b)**2-u*(a+b))/(u*(u-2))*H**2*q[0]*q[1]
        sx = -H*((a-b-u)*p[0]*q[1]+(b-a-u)*q[0]*p[1])-u/2*dprod
        h_coef = (-8*X**2*H+20*X**4-4-(u/2+2)*w)/(u-2)-w/2+(12-u)/4*H**2
        exchange = h_coef*h2+(16/u*X*H**2*sx-w*trace)/(u-2)
        projection = (32/(u-2)-32)*source_projection(ranks[:2], 3, u)/(12-u)
    return contract(ranks, exchange*Q[2]*Q[3]+mixed_contact(ranks, u))+projection


def mixed_contact(ranks, u):
    a, b = map(eigen, ranks[:2])
    return 8*H**2*Q[2]*Q[3]*(
        H*P[0]*P[1]+(a+b-u)/2*H**2*Q[0]*Q[1]
        +linear_k(ranks, 0)*P[1]+linear_k(ranks, 1)*P[0]
    )


def linear_k(ranks, i):
    return -sp.Integer(4)/(eigen(ranks[i])-2)*(P[i]+2*X*Q[i])


def symbolic_target(delta, mixed):
    l = eigen(ELL)
    if delta == 0:
        a, b, c, d = (4188, -7704, -5664, 19224) if mixed else (-3372, 7416, 6936, -5976)
        q = (4*l-15)*(4*l-3)
        return {
            0: 8*(15*l**3-62*l**2+24*l+360)/q,
            2: -2*(165*l**4-818*l**3+a*l**2+b*l-23760)/(l*q),
            4: -8*(5*l**4-4*l**3+c*l**2+d*l+34560)/(27*l*(l-2)*(4*l-3)),
        }
    y = ELL*(ELL+3)
    if mixed:
        j4 = 4*(5*y*y+14*y+368)/(3*(ELL+1)*(ELL+2))
    else:
        j4 = 4*(ELL-2)*(ELL+5)*(5*y*y+64*y+168)/(3*l*(ELL+2)*(ELL+3))
    j4 *= norm_ratio(ELL)
    return {2: -3*y/((2*ELL-1)*(2*ELL+7))*j4, 4: j4}


def alternating_target(delta):
    if delta == 2:
        y = ELL*(ELL+3)
        r = norm_ratio(ELL)
        return {
            2: r*1680/(4*y-7),
            3: -r*4*(2*y**3+7*y*y-4*y-140)/(y*(y+2)*(4*y-7)),
            4: -r*560/y,
        }
    l = eigen(ELL)
    d = (4*l-15)*(4*l-3)
    return {
        0: sp.Integer(0),
        1: -40*(l-6)*(3*l*l+7*l+30)/(3*l*d),
        2: 7560*(l-2)/d,
        3: 20*(13*l**4-44*l**3+24*l*l-216*l+2160)/(9*l*(l-2)*d),
        4: -5600/(3*(4*l-3)),
    }


def verify_symbolic(delta):
    electric, mixed = electric_braces(delta), mixed_braces(delta)
    assert_exact(electric, symbolic_target(delta, False))
    assert_exact(mixed, symbolic_target(delta, True))
    assert_exact(magnetic_braces(delta), electric)
    swapped, alternating = complementary_mixed_braces(delta)
    assert_exact(swapped, mixed)
    assert_exact({j: sum(a[j] for a in alternating)+mixed[j] for j in electric}, electric)
    assert_exact(alternating[0], alternating_target(delta))
    assert_exact(alternating[1], {j: (-1)**j * v for j, v in alternating[0].items()})
    multiplicity = 4 if delta == 0 else 2
    reconstructed = {
        j: (2*electric[j]-2*mixed[j]+2*sum(a[j] for a in alternating))/(32*multiplicity)
        for j in electric
    }
    assert_exact(reconstructed, {j: (electric[j]-mixed[j])/(8*multiplicity) for j in electric})
    print(f"Symbolic pure, all mixed orientations and complex K verified (delta={delta}).", flush=True)


def assert_exact(actual, expected):
    assert actual.keys() == expected.keys(), (actual, expected)
    for j in actual:
        assert not actual[j].has(sp.Float), (j, actual[j])
        assert sp.cancel(actual[j]-expected[j]) == 0, (j, actual[j], expected[j])


def verify_integers():
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
    from general_multipole import channels, complex_channels, crossing
    from multipole_families import complex_family_channels, family_braces

    for ell in (*range(2, 13), 17):
        for delta in (0, 1, 2):
            ranks = (2, 2, ell, ell+delta)
            for species in ("EEEE", "BBBB", "EEBB", "BBEE", "EBEB", "BEEB", "EBBE", "BEBE"):
                assert family_braces(species, ell, delta) == channels(species, ranks), (species, ranks)
            assert complex_family_channels(ell, delta) == complex_channels(ranks), ranks
            if delta != 1 and ell >= (4 if delta == 0 else 3):
                js = range(5) if delta == 0 else range(2, 5)
                ks = range(-2, 3) if delta == 0 else range(3)
                for j in js:
                    for k in ks:
                        assert crossed_weight(delta, j, k).subs(ELL, ell) == crossing(ranks, ell+k, j), (ranks, j, k)
    print("Exact degree-by-degree kernels verified at all l=2…12 and l=17.", flush=True)


if __name__ == "__main__":
    verify_integers()
    for delta in (0, 2):
        verify_symbolic(delta)
