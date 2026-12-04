"""Verify the leading binary insertion of the stationary mixed Schwarzschild EFT.

Exact SymRS curvature from metric derivatives; first-order conservative dynamics;
Cartesian STF contractions via homogeneous harmonic polynomials (G = c = 1).
"""

from functools import cache
from itertools import product
from math import factorial, prod

import symrs as sr

Q = sr.rational
ZERO = sr.integer(0)
ONE = sr.integer(1)
T, X, Y, Z = sr.symbols("t x y z")
XYZ = (X, Y, Z)
COORD = (T, *XYZ)
ORIGIN = dict.fromkeys(COORD, 0)
R2 = sum(q*q for q in XYZ)
D = range(3)
F = range(4)
EPS = tuple((i, j, k, (j-i)*(k-i)*(k-j)//2) for i, j, k in product(D, repeat=3)
            if len({i, j, k}) == 3)


def require(actual, expected, label):
    residual = sr.cancel(sr.expand(actual - expected), conditions=False)
    if residual != ZERO:
        raise AssertionError(f"{label}: residual {residual}")


def metric(h00, shift, spatial):
    return [[h00, *shift],
            *[[shift[i], *(spatial*int(i == j) for j in D)] for i in D]]


class LinearCurvature:
    """All-lowered R_abcd at the origin, linearized about diag(-1,1,1,1)."""

    def __init__(self, h):
        self.h = h
        self._dd_cache = {}

    def _dd(self, a, b, c, d):
        key = (a, b, c, d)
        if key not in self._dd_cache:
            self._dd_cache[key] = sr.diff(sr.diff(self.h[a][b], COORD[c]), COORD[d]).subs(ORIGIN)
        return self._dd_cache[key]

    def __call__(self, a, b, c, d):
        dd = self._dd
        return (dd(a,d,b,c) + dd(b,c,a,d) - dd(a,c,b,d) - dd(b,d,a,c))/2

    def vacuum(self):
        for b, d in product(F, repeat=2):
            require(sum((-1 if a == 0 else 1)*self(a,b,a,d) for a in F), 0, f"Ricci {b}{d}")

    def electric(self, i, j):
        return self(0,i+1,0,j+1)

    def magnetic(self, i, j):
        return sum(s*self(0,j+1,k+1,l+1) for a,k,l,s in EPS if a == i)/2


def harmonic_quadrupole(coefficients):
    a, b, c, d, e = coefficients
    return (a*(X**2-Z**2) + b*(Y**2-Z**2))/2 + c*X*Y + d*X*Z + e*Y*Z


def stationary_normalization():
    phi = harmonic_quadrupole(sr.symbols("e1 e2 e3 e4 e5"))
    beta = harmonic_quadrupole(sr.symbols("b1 b2 b3 b4 b5"))
    a = -2*beta
    # curl(x cross grad a) = -3 grad a for a harmonic homogeneous quadratic.
    shift = [-sum(s*XYZ[j]*sr.diff(a, XYZ[k]) for q,j,k,s in EPS if i == q)/3 for i in D]
    for i in D:
        require(sum(s*sr.diff(shift[k], XYZ[j]) for q,j,k,s in EPS if i == q),
                sr.diff(a, XYZ[i]), "curl A = grad a")
    curvature = LinearCurvature(metric(-2*phi, shift, -2*phi))
    curvature.vacuum()
    for i, j in product(D, repeat=2):
        require(curvature.electric(i,j), sr.diff(sr.diff(phi, XYZ[i]), XYZ[j]), "E = Hess phi")
        require(curvature.magnetic(i,j), -sr.diff(sr.diff(beta, XYZ[i]), XYZ[j]), "B_W = -Hess beta")
    print("PASS stationary metric: Ricci = 0, C_0i0j = phi,ij; (*C)_0i0j = a,ij/2 = -beta,ij")


def companion_jet():
    """U=m/|r e_x+x|, scaled to m=r=1; this two-jet fixes the curvature."""
    u = 1-X+(3*X**2-R2)/2
    residual = sr.expand((1+2*X+R2)*u**2 - 1)
    for i, j in product(D, repeat=2):
        require(sr.diff(sr.diff(residual, XYZ[i]), XYZ[j]).subs(ORIGIN), 0, "Green function 2-jet")
    require(residual.subs(ORIGIN), 0, "Green function constant")
    for i in D:
        require(sr.diff(residual, XYZ[i]).subs(ORIGIN), 0, "Green function gradient")
    return u


def boosted_metric(u, velocity):
    """Pull back h_rest at first order in the bookkeeping parameter multiplying the source speed."""
    eta = sr.symbols("boost_parameter")

    def jac(a, b):
        if a == b:
            return ONE
        if a == 0 or b == 0:
            return -eta*velocity[max(a,b)-1]
        return ZERO

    adv = T*sum(velocity[i]*sr.diff(u, XYZ[i]) for i in D)
    def component(a, b):
        hab = 2*(u-eta*adv)*sum(jac(i,a)*jac(i,b) for i in F)
        return (hab+sr.diff(hab,eta)).subs({eta:0})

    h = [[component(a,b) for b in F] for a in F]
    expected = metric(2*(u-adv),[-4*v*u for v in velocity],2*(u-adv))
    for a,b in product(F,repeat=2):
        require(h[a][b],expected[a][b],"boosted linear Schwarzschild metric")
    return h


def binary_curvature():
    u = companion_jet()
    source = sr.symbols("sx sy sz")
    observer = sr.symbols("ox oy oz")
    c = LinearCurvature(boosted_metric(u, source))
    c0 = LinearCurvature(metric(2*u, [ZERO]*3, 2*u))
    c.vacuum()
    # Transport every index to the observer tetrad e'_0=e_0+o^i e_i, e'_k=e_k+o_k e_0.
    def transformed(j, k, l):
        return (c(0,j+1,k+1,l+1) + sum(observer[a]*c0(a+1,j+1,k+1,l+1) for a in D)
                + observer[k]*c0(0,j+1,0,l+1) + observer[l]*c0(0,j+1,k+1,0))

    n = (1, 0, 0)
    v = [source[i]-observer[i] for i in D]
    cross = [sum(s*n[j]*v[k] for a,j,k,s in EPS if i == a) for i in D]
    e, b = {}, {}
    for i, j in product(D, repeat=2):
        e[i,j] = c.electric(i,j)
        bw = sum(s*transformed(j,k,l) for a,k,l,s in EPS if i == a)/2
        b[i,j] = sr.expand(-bw)  # Cartesian moment in beta, not the oriented left-dual Weyl.
        require(e[i,j], int(i == j)-3*n[i]*n[j], "electric binary tide")
        require(bw, -3*(n[i]*cross[j]+n[j]*cross[i]), "magnetic binary tide")
    print("PASS boosted moving companion and observer: B_W = -6(m/r^3)n_(i(n cross v)_j)")
    return e, b, v


def invariants(e, b):
    def dot(a, c):
        return sum(a[i,j]*c[i,j] for i,j in product(D, repeat=2))

    def square(a):
        return {(i,j): sum(a[i,k]*a[k,j] for k in D) for i,j in product(D, repeat=2)}

    return dot(e,e)*dot(b,b), dot(e,b)**2, dot(square(e),square(b))


def quadrupolar_operator(e, b):
    a, c, d = invariants(e, b)
    return Q(32,42525)*(49*a+8*c-114*d)


def binary_lagrangian():
    e, b, v = binary_curvature()
    transverse = v[1]**2+v[2]**2
    actual = invariants(e, b)
    for i, k in enumerate((108, 0, 45)):
        require(actual[i], k*transverse, f"binary invariant {i}")
    require(quadrupolar_operator(e,b), Q(64,525)*transverse, "12PN binary Lagrangian")
    print("PASS operator = +(64/525) (m^4/r^12) v_perp^2 per unit deformability mass^9")


def circular_dynamics():
    # eps isolates strictly first order in the tidal coupling K (including both bodies).
    eps, k, r, m, mu, vr, vt, pr, pt, w2 = sr.symbols("eps K r M mu vr vt pr pt w2")
    ln = mu*(vr**2+vt**2)/2 + mu*m/r
    lag = ln + eps*k*vt**2/r**12
    vr_p = pr/mu
    vt_p = pt/(mu+2*eps*k/r**12)
    require(sr.diff(lag,vr).subs({vr:vr_p}), pr, "radial momentum")
    require(sr.diff(lag,vt).subs({vt:vt_p}), pt, "transverse momentum")
    h = (pr*vr_p + pt*vt_p - lag.subs({vr:vr_p,vt:vt_p}))
    require(sr.diff(h,eps).subs({eps:0}), -k*pt**2/(mu**2*r**12), "Legendre transform")

    lc = mu*r*r*w2/2 + mu*m/r + eps*k*w2/r**10
    radial = sr.diff(lc,r)
    om2 = (mu*m/r**2)/(mu*r - 10*eps*k/r**11)
    require(radial.subs({w2:om2}), 0, "circular force")
    require(sr.diff(om2,eps).subs({eps:0}), 10*m*k/(mu*r**15), "Kepler shift")
    dr = -(sr.diff(radial,eps)/sr.diff(radial,r)).subs({eps:0,w2:m/r**3})
    require(dr, 10*k/(3*mu*r**11), "radius at fixed frequency")
    e = 2*w2*sr.diff(lc,w2)-lc
    de = (sr.diff(e,eps)+dr*sr.diff(e,r)).subs({eps:0,w2:m/r**3})
    require(de, 23*k*m/(3*r**13), "on-shell energy at fixed frequency")
    require(sr.diff(e.subs({w2:om2}),eps).subs({eps:0}), 6*k*m/r**13, "on-shell energy at fixed radius")
    print("PASS Legendre, Kepler, radius elimination: delta H < 0 at fixed p; delta E(Omega) = +(23/3) KM/r0^13")

    x1, nu, u, s = sr.symbols("X1 nu u Sx")  # u=sqrt(x_PN), Omega=u^3/M
    x2 = 1-x1
    require(x1**9*x2**4+x2**9*x1**4, (nu**4*(1-5*nu+5*nu**2)).subs({nu:x1*x2}), "mass sum")
    energy = Q(1472,1575)*m*s*u**26
    require(de.subs({r:m/u**2,k:Q(64,525)*m**13*s}), energy, "invariant energy")
    flux = Q(32,5)*nu**2*u**10

    def d_omega(expr):
        return m*sr.diff(expr,u)/(3*u**2)

    for energy_piece, phase in ((-m*nu*u**2/2, Q(3,128)/(nu*u**5)),
                                (energy, -Q(299,3990)*s*u**19/nu**2)):
        require(d_omega(d_omega(phase)), -2*d_omega(energy_piece)/flux, "TaylorF2 curvature")
    print("PASS mass sum = nu^4(1-5nu+5nu^2); fixed-Newtonian-flux phase = -(299/3990) Sx x^(19/2)/nu^2")


def laplacian(f):
    return sr.expand(sum(sr.diff(f, x, 2) for x in XYZ))


def harmonic(f, degree):
    """STF projection of T_L x^L in three dimensions by subtracting traces."""
    term = sr.expand(f)
    result, weight = term, ONE
    for j in range(1, degree//2 + 1):
        term = laplacian(term)
        weight = -weight/(2*j*(2*degree-2*j+1))
        result += weight*R2**j*term
    return sr.expand(result)


@cache
def partial(f, axes):
    return sr.diff(partial(f, axes[:-1]), XYZ[axes[-1]]) if axes else f


def multi_indices(count):
    for i in range(count+1):
        for j in range(count-i+1):
            k = count-i-j
            yield (0,)*i+(1,)*j+(2,)*k, factorial(count)//(factorial(i)*factorial(j)*factorial(k))


def spin_pair(a, b, j):
    """[A B]_j as a single solid harmonic, including the Levi-Civita for odd coupling."""
    p, e = a
    q, f = b
    odd = (p+q-j)%2
    pairs = (p+q-j-odd)//2
    used = pairs+odd
    result = ZERO
    for axes, multiplicity in multi_indices(pairs):
        de, df = partial(e,axes), partial(f,axes)
        term = sum(s*XYZ[k]*sr.diff(de, XYZ[i])*sr.diff(df, XYZ[h]) for i,h,k,s in EPS) if odd else de*df
        result += multiplicity*term
    norm = Q(factorial(p-used)*factorial(q-used), factorial(p)*factorial(q))
    return harmonic(norm*result, j)


def inner(p, q, j):
    return sum(k*partial(p,axes)*partial(q,axes) for axes,k in multi_indices(j))/factorial(j)**2


def crossed_norm(e, b, j):
    p = spin_pair(e,b,j)
    return inner(p,p,j)


def circular_multipoles():
    # n=e_x points from source to field point; v=e_y and n cross v=e_z.
    # A dummy displacement h=(X,Y,Z) gives the Green function along n+s h.
    # G=(1+2sX+s²R²)^(-1/2), G(0)=1; the recurrence is obtained from its ODE.
    g = [ONE, -X]
    for l in (2,3,4):
        g.append(sr.expand(-((2*l-1)*X*g[l-1]+(l-1)*R2*g[l-2])/l))
    e, b = {}, {}
    for l in (2,3,4):
        d = prod(range(1,2*l,2))
        e[l] = (l, -factorial(l)*g[l])
        # B_beta,ij h^i h^j = 6 Z (X+sR²) G^5 = -2 Z d_s G^3.
        cube_lm1 = sum(g[i]*g[j]*g[l-1-i-j] for i in range(l) for j in range(l-i))
        b[l] = (l, harmonic(-2*Z*factorial(l-1)*cube_lm1,l))
        require(e[l][1], (-1)**(l+1)*d*harmonic(X**l,l), f"E{l} from differentiated Green function")
        require(b[l][1], 2*(-1)**l*d*harmonic(Z*X**(l-1),l), f"B{l} from differentiated Weyl field")
    return e,b


def mixed_circular_contacts(e, b):
    # Cartesian Wilson coefficients C_J from the paper; all mass/r/velocity factors removed.
    catalog = {
        (2,2,2,4): ((2,4), (-Q(256,4584195),Q(256,3274425)), -Q(512,24255)),
        (2,4,2,2): ((2,4), (-Q(256,4584195),Q(256,3274425)), -Q(1024,24255)),
        (2,2,3,3): ((0,2,4), (Q(32,334125),-Q(16,19845),Q(32,467775)), Q(256,10395)),
        (3,3,2,2): ((0,2,4), (Q(32,334125),-Q(16,19845),Q(32,467775)), Q(64,1155)),
        (2,3,2,3): ((1,2,3,4,5), (Q(3968,16372125),-Q(608,3274425),-Q(136,66825),
                                  Q(17056,35083125),Q(32,212625)), Q(256,17325)),
    }
    total = ZERO
    for ranks, (spins, weights, expected) in catalog.items():
        i,j,k,l = ranks
        value = sum(weight*inner(spin_pair(e[i],e[j],s),spin_pair(b[k],b[l],s),s)
                    for s,weight in zip(spins,weights,strict=True))
        require(value, expected, f"circular 14PN contact {ranks}")
        total += value
    require(total,Q(11456,363825),"sum of five leading 14PN contacts")
    print("PASS circular 14PN contacts 22|24, 24|22, 22|33, 33|22, 23|23: all five nonzero")


def sign_cones(e, b):
    def verify(e2, bl, low, high, coeff_lo, coeff_hi, expected):
        a, c = crossed_norm(e2,bl,low), crossed_norm(e2,bl,high)
        require(coeff_hi*c-coeff_lo*a,expected,"sign-cone witness")
        return a,c

    e2, b2 = e[2], b[2]
    ca, cb = Q(64,6075), Q(128,2835)
    require(ca/cb,Q(7,30),"12PN cone threshold")
    v2, m3 = verify(e2,b2,1,3,ca,cb,Q(64,525))
    require(v2,81,"circular V squared")
    require(m3,Q(108,5),"circular M3 squared")
    triax = (2,X**2-Y**2)
    verify(triax,(2,X**2+Y**2-2*Z**2),1,3,ca,cb,Q(256,945))
    verify(triax,(2,2*X*Y),1,3,ca,cb,-Q(1024,42525))
    # Nonzero null balance for amplitudes 2 and 3 sqrt(5), without radicals.
    for s in (1,3):
        p = spin_pair(triax,(2,X**2+Y**2-2*Z**2),s)
        q = spin_pair(triax,(2,2*X*Y),s)
        require(inner(p,q,s),0,"quadrupole null cross term")
    require(4*Q(256,945)-45*Q(1024,42525),0,"active quadrupole null balance")
    verify(e2,e2,1,3,ca,cb,0)
    b11,b22,b12,b13,b23 = sr.symbols("d11 d22 d12 d13 d23")
    b33 = -b11-b22
    h = ((b11,b12,b13),(b12,b22,b23),(b13,b23,b33))
    em = {(i,j): int(i == j)*(1-3*int(i == 0)) for i,j in product(D,repeat=2)}
    bm = {(i,j): h[i][j] for i,j in product(D,repeat=2)}
    require(quadrupolar_operator(em,bm), Q(32,42525)*(18*(b12**2+b13**2)
            +90*(b22-b33)**2 +360*b23**2), "axisymmetric quadrupolar sum of squares")
    ca,cb = Q(128,654885),Q(1472,2338875)
    require(ca/cb,Q(50,161),"14PN cone threshold")
    verify(e2,b[3],2,4,ca,cb,Q(256,10395))
    axis2 = (2, Z**2-R2/3)
    axis3 = (3, Z**3-3*Z*R2/5)
    m1 = (3, X*(Z**2-R2/5))
    tilted = (2,2*X*Z)
    for moment, value, s2, s4 in ((axis2,Q(64,21049875),Q(8,225),Q(1,63)),
                                  (tilted,-Q(32,3007125),Q(2,25),Q(1,126))):
        aa, cc = verify(moment,m1,2,4,ca,cb,value)
        require(aa,s2,"octupole spin-2 norm")
        require(cc,s4,"octupole spin-4 norm")
    verify(axis2,axis3,2,4,ca,cb,0)
    verify(axis2,(3,(X**2-Y**2)*Z),2,4,ca,cb,Q(256,7016625))
    verify(axis2,(3,X**3-3*X*Y**2),2,4,ca,cb,Q(1472,2338875))
    # Nontrivial null cone, with both spin norms nonzero. Reflection kills the cross terms.
    for s,target in ((2,Q(184,25)), (4,Q(16,7))):
        x, y = spin_pair(tilted,axis3,s), spin_pair(tilted,m1,s)
        require(inner(x,y,s),0,"opposite-parity cone cross term")
        require(14*inner(x,x,s)+36*inner(y,y,s),target,"active null spin norm")
    require(cb*Q(16,7)-ca*Q(184,25),0,"active two-channel null cone")
    print("PASS real sign cones: thresholds 7/30 and 50/161, positive, negative and null witnesses")


def main():
    stationary_normalization()
    binary_lagrangian()
    circular_dynamics()
    e, b = circular_multipoles()
    mixed_circular_contacts(e, b)
    sign_cones(e, b)
    print("ALL CHECKS PASS")


if __name__ == "__main__":
    main()
