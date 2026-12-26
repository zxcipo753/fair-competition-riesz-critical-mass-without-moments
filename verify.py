#!/usr/bin/env python3
"""Finite rational checks for the accompanying paper, Python >=3.8.

The ball, interval, finite entropy duality, Newtonian deformation and graph
routines adapt two earlier companion scripts. Equation numbers refer to
main.pdf. No sibling files, network or third-party modules are needed.
The checks concern finite identities and signs. The PDE arguments are analytic.
"""
from fractions import Fraction as F
from itertools import product
from math import isqrt

counts = {}


def check(kind, truth):
    if not truth:
        raise ArithmeticError("failed: " + kind)
    counts[kind] = counts.get(kind, 0) + 1


def check_spherical_series(d, a):
    """Compare Laplacian moments against the beta expansion in (31)."""
    n, p = d + 2, a + 2
    A, b = a / 2, (d - a) / 2
    assert A + 1 + b == F(n, 2)
    assert a + 2 == 2 * (A + 1)
    # d E[Z phi(Z)] after raising the spherical dimension by two.
    assert F(d, d - 1) * a * (1 - F(1, d)) == a
    spherical, beta_moment, binomial = F(1), F(1), F(1)
    for j in range(20):
        spherical *= (p + 2*j) * (p + 2*j + 2 - n) / (2 * (j + 1) * (n + 2*j))
        beta_moment *= (A + 1 + j) / (A + 1 + b + j)
        binomial *= (1 - b + j) / (j + 1)
        assert spherical == beta_moment * binomial


def half_power(x, exponent, radicand):
    """Exact rational value of x**exponent divided by sqrt(radicand)."""
    n = 2 * exponent
    assert n.denominator == 1
    if n % 2 == 0:
        assert radicand == 1
        return x ** int(n / 2)
    y = x / radicand
    root = F(isqrt(y.numerator), isqrt(y.denominator))
    assert root * root == y
    return root * x**int((n-1)/2)


def ball_data(r, a):
    """Independent 3D integrations for balls of radii 1 and r <= 1.

    Integrate the overlap volume of two balls against 4*pi*z**(2-a) dz.
    On [1-r,1+r] the overlap divided by pi is
    (1+r-z)**2 * (z**2 + 2*z*(1+r) - 3*(1-r)**2) / (12*z).
    Independently integrate the angular kernel to get Psi(r). After
    restoring the common factor sqrt(c0), m1 and m2 are q_i times the
    two partials in the supporting plane.
    """
    lo, hi = 1 - r, 1 + r
    assert 0 < r <= 1 and 0 < a < 3 and a != 2
    # At equal radii the half-integer formulas share a factor sqrt(2).
    c0 = F(2) if r == 1 and a.denominator == 2 else F(1)

    def power(x, e):
        return half_power(x, e, c0)

    def integral(n):
        e = n - a
        return (power(hi, e) - power(lo, e)) / e

    inner = F(4, 3) * r**3 * power(lo, 3 - a) / (3 - a)
    lens = F(0)
    for j, c in enumerate((hi**2, -2*hi, F(1))):
        for k, b in enumerate((-3*lo**2, 2*hi, F(1))):
            if c * b:
                lens += c * b * integral(2 + j + k) / 12
    pair = 9 * (inner + lens) / (4 * r**3)
    edge = 3 * (integral(4) - r * (power(hi, 3-a) + power(lo, 3-a))
                / (3-a)) / (2 * r * (2-a))
    if a == 1:  # Newtonian unit-ball potential and its average on the r-ball.
        assert edge == (3 - r*r) / 2
        assert pair == F(3, 2) - F(3, 10) * r*r
    m1 = (pair - edge) * 3 / a
    m2 = pair - m1
    assert m1 > 0 and m2 > 0
    if r == 1:
        assert m1 == m2
    return pair, m1, m2, c0


def check_balls():
    # Away from r=1, 1+r and 1-r are squares. Lens integrals are rational even
    # at a=5/2, where the equal-shell average diverges in dimension three.
    radii = {F(1)}
    for n in range(3, 18):
        t = F(1, n)
        radii.add(4*t*(1-t*t)/(1+t*t)**2)
    tests = 0
    for a in (F(1, 2), F(1), F(3, 2), F(5, 2)):
        data = {r: ball_data(r, a) for r in radii}
        for r, (_, m1, m2, cr) in data.items():
            for s, (value, _, _, cs) in data.items():
                # sqrt(cs/cr)*value <= m1*(r/s)^a + m2. Square positive sides.
                factor = (r/s)**int(2*a)
                gap = cs/cr * value**2 - m1**2 * factor - m2**2
                sign = 4*(m1*m2)**2 * factor - gap**2 if gap > 0 else F(1)
                if r == s:
                    assert sign == 0
                else:
                    assert sign > 0
                tests += 1
    return tests


def check_intervals():
    """Integrate x times each linear piece of the paired trapezoid in (28)."""
    tests = 0
    for l in (F(1, 3), F(1), F(3)):
        for r in (F(1, 2), F(1), F(2)):
            for v in (F(0), F(1, 7), abs(l-r), l+r, F(8)):
                def density(x):
                    return max(F(0), min(2*l, 2*r, l+r-abs(x))) / (4*l*r)

                def diff(x):
                    return density(x-v) - density(x+v)

                cuts = {F(0), v+l+r}
                for knot in (l+r, l-r, r-l, -l-r):
                    cuts.update(x for x in (knot-v, knot+v) if 0 < x < v+l+r)
                cuts = sorted(cuts)
                assert all(diff(x) >= 0 for x in cuts)
                integral = sum((y-x) * ((2*x+y)*diff(x)+(x+2*y)*diff(y))/6
                               for x, y in zip(cuts, cuts[1:]))
                assert integral == v
                tests += 1
    return tests


def level_checks():
    # All lists, sets (including non-top sets) and levels. Unequal lists,
    # ties and a zero tail are allowed.
    for values in product(range(4), repeat=4):
        ordered = sorted(values, reverse=True)
        for size in range(5):
            direct = max(sum(x*b for x, b in zip(values, mask))
                         for mask in product((0, 1), repeat=4) if sum(mask) == size)
            costs = [sum(max(x-h, 0) for x in values) + h*size for h in range(5)]
            check("finite concentration duality", direct == min(costs)
                  == sum(ordered[:size]) == costs[(ordered+[0])[size]])
    # z optimization, including values on both sides of the minimizer.
    for P, curvature, trial in product(range(1, 8), range(1, 8), range(10)):
        curv = F(curvature, 3)
        z0 = P/curv
        z = F(trial, 4)
        cost = lambda x: x*x*curv - 2*x*P
        check("contact square identities", cost(z0) == -P*P/curv and
              cost(z)-cost(z0) == curv*(z-z0)**2 >= 0)


# First-order dual numbers at rational test points. Real powers in the
# deformation are taken only at base 1, so differentiation is exact.
class Jet:
    def __init__(self, x, dx=0):
        self.x, self.dx = F(x), F(dx)

    @staticmethod
    def cast(x):
        return x if isinstance(x, Jet) else Jet(x)

    def __add__(self, other):
        b = Jet.cast(other)
        return Jet(self.x+b.x, self.dx+b.dx)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.x, -self.dx)

    def __sub__(self, b):
        return self + (-Jet.cast(b))

    def __mul__(self, other):
        b = Jet.cast(other)
        return Jet(self.x*b.x, self.dx*b.x+self.x*b.dx)

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = Jet.cast(other)
        return self * Jet(1/b.x, -b.dx/b.x**2)

    def __pow__(self, exponent):
        if self.x != 1:
            raise ArithmeticError("unexpected fractional power")
        return Jet(1, exponent*self.dx)

    def exp(self):
        if self.x != 0:
            raise ArithmeticError("unexpected exponential")
        return Jet(1, self.dx)


def deformation():
    eps = Jet(0, 1)
    for d, y, i, drop, variation in product((3, 4, 5, 8, 17, 103),
            (F(1, 97), F(1), F(7, 3)), range(3), range(4), (-3, 0, 2)):
        m = 2 - F(2, d)
        # Sample independent values and slopes, including incoming plateaus.
        U = [F(3), F(7, 2), F(6)]
        v = [F(j+1, 10) if j < drop else F(0) for j in range(3)]
        chi = [F(2), F(1, 2), F(5, 4)]
        h = [F(1, 4), F(2), F(7, 9)]
        hp, hpp = F(variation, 5), F(variation+1, 6)
        z = [y*(eps*a).exp() for a in h]
        zp = (eps*h[i]).exp()*(1 + eps*y*hp)
        zpp = (eps*h[i]).exp()*(2*eps*hp + eps*y*hpp + y*(eps*hp)*(eps*hp))
        interp = lambda j, t: U[j]+v[j]*(t-y)
        incoming = sum(chi[j]*interp(j, z[j]) for j in range(3))
        shifted = sum(chi[j]*interp(j, z[i]) for j in range(3))
        base = sum(c*x for c, x in zip(chi, U))
        # a(z) abbreviates D K m y^m q_i(z)^theta, with arbitrary first jet.
        a = Jet(F(2, 5) if i < drop else 0, variation)
        test = (incoming - (y*zp/z[i])**m*shifted + a*zp**(m-2)*zpp)/y
        expected = (a.x*hpp + (2*a.x/y-m*base)*hp
                    + sum(chi[j]*v[j]*(h[j]-h[i]) for j in range(3)))
        check("directed first variations", test.x == 0 and test.dx == expected)
    # (46) sign at and outside the core with A/y >= sum chi q.
    for d, y, p, a, c, extra in product((3, 4, 12), (1, 2, 11), (4, 5, 9),
                                        (0, 1, 3), (0, 2), (0, 1, 10)):
        if c+extra == 0:
            continue
        m = 2 - F(2, d)
        A = y*(c+extra)
        val = F(p*a, (1+y)**2)*(p+1-2*F(1+y, y)) + m*p*A/(1+y)-c
        check("outer deformation signs", val > 0)


def graph_checks():
    # All loop-free strongly connected labelled graphs through four vertices,
    # and the one-vertex loop. Rows receive the outgoing signal from columns.
    # Normalize the example core budget to e=1, C=10, c=1.
    for n in range(1, 5):
        vertices = range(n)
        edges = [(j, i) for j in vertices for i in vertices if i != j or n == 1]
        total = 0
        for mask in range(1, 1 << len(edges)):
            incoming = [set() for _ in vertices]
            for k, (j, i) in enumerate(edges):
                if mask >> k & 1:
                    incoming[i].add(j)
            distances = []
            for root in vertices:
                dist = {root: 0}
                for depth in range(1, n):
                    new = {i for i in vertices if i not in dist and
                           not incoming[i].isdisjoint(dist)}
                    if not new:
                        break
                    dist.update({i: depth for i in new})
                if len(dist) != n:
                    break
                distances.append(dist)
            if len(distances) != n:
                continue
            total += 1
            for root, dist in enumerate(distances):
                g = [F(1, 20**(1+dist[i])) for i in vertices]
                margins = [int(i == root) - 10*g[i] + sum(g[j] for j in incoming[i])
                           for i in vertices]
                check("directed graph and root margins", min(margins) > 0)
        check("graph counts", total == (1, 1, 18, 1606)[n-1])


def cutoff_checks():
    # Test indicator truncations of an odd coordinate exactly. Decreasing
    # radial cutoffs on a slice are mixtures of these truncations.
    for c, a, L, B in product(range(-8, 9), range(1, 8), range(11), range(1, 5)):
        left, right = max(c-a, -L), min(c+a, L)
        mean = F(right**2-left**2, 4*a) if right >= left else F(0)
        clip = max(-B, min(c, B))
        check("bounded interval tests", clip*mean >= 0
              and (abs(c)+a > L or mean == c))
    # Two radii r1 <= r2, cutoff fractions t1 >= t2. Test the one-sided
    # defect in (25) and the confinement sign in Section 7.4.
    for r1, r2, k, j, z in product(range(6), range(6), range(5), range(5),
                                    range(-4, 5)):
        if r1 > r2 or k < j:
            continue
        u, v = F(k, 4), F(j, 4)
        corr = ((u-1)*r1*r1 + (v-1)*r2*r2 - (u+v-2)*r1*r2*F(z, 4))
        check("pair and trap signs", corr <= 0 and u*u <= u and v*v <= v)
    # A nontrivial finite set of square completions including negative
    # cross terms. xg denotes sum X.sqrt(f)g.
    for d, x, g, X, E in product((3, 4, 9), range(-3, 4), range(-3, 4),
                                  range(-3, 4), (-2, 0, 3)):
        lhs = (d-2)*E - g*g - X*g - x*X
        rhs = -(g+X)**2 + (d-2)*E + X*g + X**2 - x*X
        check("energy completions", lhs == rhs)


def parameters():
    for d in (2, 3, 4, 5, 7, 8, 13, 31, 64):
        for a in sorted({F(1, 1000), F(d, 7), F(d, 2), F(2*d, 3),
                         d-F(5, 2), F(d-2), d-F(7, 4), F(d-1),
                         d-F(1, 3), d-F(1, 1000)}):
            if 0 < a < d:
                yield d, a


def powers(d, a):
    th, delta, gamma = a/d, d-a, (a+2)/d
    m, al = 1+th, F(1, 2)+th
    b = 2/(2-th)
    # Space, time, energy, integrated flux and far field in (5)-(13).
    check("space-time powers", 1 < b < m and 1/b == (1-th)/2+F(1, 2)
          and d*m+2 == d+a+2 and d*gamma == a+2 and d*(m-1) == a
          and 2*(d*al+1)-d == 2*a+2 and a+2-a == 2
          and a+2-(a+1) == 1 and d-2*a-2+(a+2) == delta
          and (th <= F(1, 2) or 2*(a+1) > d))
    # Geometric exponents in local detection, squared levels with gap 2^(-n*k/2).
    k = min(F(1), delta)/2
    rho = F(2, d+2)
    check("height iteration", 1-2/(2+F(4, d)) == rho
          and -2*k + rho*(k-2*k) < -2*k and 0 < k < min(1, delta))
    # Local space-time interpolation, near-field gain and vacuum iteration.
    q = 2+F(2, d)
    sigma0 = F(2, d+2)
    sigma1 = sigma0/4*min(1, delta)
    sigma2 = min(th*sigma0, sigma1+sigma0/2)
    check("vacuum exponents", 1+(q-2)/(q-1) == 1+sigma0
          and 1+th*(q-2)/(q-1) == 1+th*sigma0
          and min(delta*sigma0/4, sigma0/2-sigma0/4) == sigma1
          and 0 < sigma2 <= th*sigma0)
    N = 2*a+10
    K2 = (N+1)/sigma2 + a+1
    check("moving cutoff induction", K2 > a+1 and K2*sigma2 > N)
    for z, A, B in product((F(0), F(1, 8), F(4)), (a, 2*a), (F(1), F(7, 3))):
        # z=sqrt(t), A=a*c_0*r^(-a), B=C*sqrt(I_*).
        check("forced virial maximum", -A*z*z+B*z <= B*B/(4*A)
              and B*B/(4*A)+A*z*z-B*z == A*(z-B/(2*A))**2)
    # Local Young kernel in Section 4 and free-energy ODE.
    r = m/(2*m-2)
    exponent = (2*a+2)/a
    check("local kernel and energy", 2/m+1/r == 2 and a*r == d*m/2 < d
          and 1/(exponent-1) == a/(a+2) and gamma/th == exponent-1)
    for den in (1, 3, 7, 43, 1000):
        p = 1+F(1, (d-1)*den+1)
        qinv = 1-th+th/(m*p)
        weight = p*th/(m*p-1)
        beta = weight/2
        eta = m*(1-weight)+beta
        gain = eta+beta-1
        check("pressure and HLS", p/(p-1) > d and 1-th < qinv < 1
              and qinv-delta/d+1/(m*p) == 1/p
              and 1/m == 1-weight+weight/(m*p) and 0 < weight < 1
              and gain == th*(1-weight) > 0 and eta > 0
              and 0 < beta < F(1, 2))
        N = 2*(a+2)
        check("exterior and annulus gains", (1-beta)/beta > 1
              and a/(1-beta) < N and (a+beta)/(1-beta) < N
              and a+(a+1)*beta < N and (a+2)/gain > a+1
              and (1-beta)/beta*beta == 1-beta)
    # The contact comparison of two dilated layer profiles.
    check("layer powers", d-a/th == 0 and (1-th)*d == delta
          and (d+2)*F(d, d+2) == d and (1+2/a)*a == a+2
          and al/th > 1 and a*m/(2*m-2) < d)
    n = 2-F(2, d)
    check("directed dilation powers", n-m == 1-gamma
          and n+F(2, d)-1 == 1 and (1-gamma)+gamma == 1
          and d-2-a == d*(1-gamma) and th-1 == -delta/d)
    # A shrinking radial source at unit distance. Positive means that spreading
    # the source increases the inward force, contrary to cumulative order.
    coefficient = 3*a*(a+2)*(a+2-d)/(2*d)
    check("field reversal signs", (coefficient > 0) == (a > d-2)
          and (coefficient < 0) == (a < d-2))
    # For a rational test exponent a=p/q choose b_i = k_i^(d*q).
    # Check row identities without floating-point roots or kernel normalization.
    for k_i in (1, 2, 3):
        q = a.denominator
        b_i = k_i**(d*q)
        b_th = k_i**a.numerator
        D_i = F(1, b_th)
        check("synchronized cycle scalings", D_i*b_i*b_th == b_i
              and F(b_i, b_i) == 1 and (b_th <= b_i))
    if gamma < 1:
        # At zero take q_j(s)=(1-s)^2 on [0,1] and G=s*q_j.
        # Compare the convolution against G' with its integrated by parts form.
        central = 1/(1-gamma)-4/(2-gamma)+3/(3-gamma)
        alt = gamma*(1/(1-gamma)-2/(2-gamma)+1/(3-gamma))
        check("positive nonlocal input at zero", central == alt > 0)
        # First variations in (44) on positive Stieltjes sums, with source
        # plateau samples and linear combination of off-diagonal inputs.
        for y, h, j in product((F(1, 2), F(3, 2), F(5)), (1, 3, 6), (2, 3, 4)):
            samples = [(F(1, 5), 2), (F(3, 4), 7), (F(2), 4)]
            eps = Jet(0, 1)
            total = Jet(0)
            direct = 0
            for z, wt in samples:
                def primitive(x):
                    return x-x*x+x*x*x/3 if x.x < 1 else Jet(F(1, 3))

                diff = primitive(z*(eps*j).exp())-primitive(z*(eps*h).exp())
                total = total+wt*diff/y
                direct += wt*z*max(0, 1-z)**2*(j-h)/y
            check("nonlocal graph first variation", total.x == 0
                  and total.dx == direct and direct*(j-h) >= 0)
    if gamma <= 1:
        for radius, speed, rate, w, mix in product(
                (1, 13), (F(1, 2), F(4)), (F(1, 9), F(2), F(7, 2)),
                (F(0), F(1, 7), F(3, 4)), (F(0), F(1, 3), F(1))):
            # radius denotes R^gamma in Section 10.3.
            b = rate*speed/radius
            dw = -speed*w/((a+2)*radius)
            corr = -rate*(a+2)*dw
            actual = b*(1-w*mix)
            check("matching growth comparisons", corr == b*w
                  and 0 < b-corr <= actual <= b)
    # Appendix B. Raise the density ratio to 1/(d*q) before testing.
    for x in (F(1, 2), F(2, 3), F(1), F(3, 2)):
        z = x**a.denominator
        ua = x**a.numerator
        check("transport pressure signs", ua*(1-z)+1-1/z
              == (1-z)*(ua-1/z) <= 0)


def annulus():
    # Separation in Section 11.5, on both sides of the ring. Also check
    # a finite version of the first-failure argument independent of its data.
    for j in range(30):
        h = F(1, 2**(j+1))
        for k in range(j):
            gap = F(1, 2**(k+1))-F(1, 2**j)+h/3
            check("separated annuli", gap >= F(1, 12*2**k))
        for k in range(1, 8):
            width = F(1, 2**(k*j))
            for stop in range(12):
                cost = F(1, 2**(k*stop+4))
                check("annulus stopping bound", (cost <= width/16) == (j <= stop)
                      and (j <= stop or width < 16*cost))


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    profile_checks()
    entropy_repairs()
    tail_repair()
    matrix_cap()
    dynamics()
    for d, a in parameters():
        check_spherical_series(d, a)
        powers(d, a)
    print("PASS", len(list(parameters())), "parameter pairs, 20 spherical coefficients each")
    print("PASS", check_intervals(), "paired interval computations")
    print("PASS", check_balls(), "exact two-ball tangent comparisons in dimension 3")
    level_checks()
    deformation()
    graph_checks()
    cutoff_checks()
    annulus()
    for name, count in counts.items():
        print("PASS", count, name)
    print("Only finite arithmetic was checked. No PDE theorem is machine-verified.")


def profile_checks():
    # All four-step nondecreasing paths on this increment grid in (55).
    radii = (F(0), F(1, 4), F(1, 2), F(1), F(2))
    for steps in product(range(4), repeat=4):
        G = [F(0)]
        for step in steps:
            G.append(G[-1]+step)
        for lam, tau in product((F(1, 5), F(1), F(7, 2)),
                                (F(0), F(1, 10), F(1), F(13))):
            X = [lam*g/2-tau*r*r/2 for r, g in zip(radii, G)]
            H = [lam*g/2+max(X[:i+1]) for i, g in enumerate(G)]
            for i in range(1, len(G)):
                for k in range(i):
                    diff = lam*(G[i]-G[k])
                    check("pressure drop increments",
                          diff/2 <= H[i]-H[k] <= diff)
                if all(X[j] <= X[j+1] for j in range(i)):
                    check("inactive profile modification",
                          H[i] == lam*G[i]-tau*radii[i]**2/2)
    # The moving scale obeys R'=b*R^(-a-1).
    for d, a in parameters():
        th = a/d
        m = 1+th
        check("self-similar length and amplitude", -d-1-a-1 == -d*m-2
              and th+1 == m and 1+(1-th)+th == 2
              and (1-th)*(1/(1-th)) == 1)
        # Use c=x^(d q) to avoid any approximation of rational powers.
        for x in (F(1, 2), F(1), F(2)):
            c, ct = x**(d*a.denominator), x**a.numerator
            lam = c/ct
            check("mass-ray rescaling", lam*c*ct == c*c
                  and (lam-1)*(c-1) >= 0)
    for L, gap, target in product((F(1), F(5)), (F(1, 8), F(3, 2)),
                                  (F(1, 2), F(4), F(17))):
        project = lambda x: max(F(0), min(L, x))
        check("fixed-point endpoint signs",
              project(target-(target-gap)) > 0
              and project(L+target-(target+gap)) < L
              and project(target+gap-target) > 0
              and project(L+target-gap-target) < L)


def entropy_repairs():
    """Test (5a),(6a),(56), including the lost factor at small densities."""
    for k in (1, 2, 4, 8, 16):
        z, zth = F(1, 2**(4*k)), F(1, 2**(3*k))
        parallel = z/zth
        old = (parallel*parallel/2)/(z*z/zth)
        check("excluded Young cost", old == F(2**(3*k-1)) and old > 1
              and z*z/(zth*zth) == parallel*parallel)
    for den, num in ((2, 1), (3, 1), (3, 2), (4, 3), (7, 1),
                     (7, 6), (20, 19), (40, 1), (40, 39)):
        th = F(num, den)
        for x, t, mix in product((F(1, 8), F(1, 2), F(1)),
                               (F(1), F(2)), (F(0), F(1))):
            # Choose positive rational powers for the entropy test:
            # z+ell=a^den and ell=b^den via the ratio b/a.
            # Here x controls b/a. The t variable fixes the outer scale.
            a, b = 1/t, x/t
            z, ell = a**den-b**den, b**den
            v = a+(1-a)*mix
            de = (a**(den-num)-b**(den-num))/(1-th)
            e = ((a**(2*den-num)-b**(2*den-num))/(2-th)
                 - z*b**(den-num))/(1-th)
            h = z*de-e
            d2 = a**(-num)
            ap = v**num  # A'/(m D), z+epsilon=v^den
            check("regularized entropy and cutoff", 0 <= e and 0 <= h
                  and 0 <= de <= z*d2/(1-th)
                  and ap*de*de/d2 <= ap*z/(1-th)**2
                  and 0 <= v**den-z <= 1
                  and (z*z*d2/ap)**den <= z**(2*den-2*num)
                  and z*de-h == e and z+ell == a**den)
        # Independent exact integrations of (6a) on [0,1] for z=x^den,
        # ell=0, xi=1-x and separated field x^k. H=x^b/(2-th).
        b = 2*den-num
        for k in range(8):
            r = b+k
            bulk = F(1, r)-F(2, r+1)+F(1, r+2)
            edge = -F(2, r+1)+F(2, r+2)
            left = den*bulk+edge/(1-th)
            right = -F(k, 2-th)*bulk+edge/((1-th)*(2-th))
            check("far-field integration by parts", left == right)
    for d, a in parameters():
        N, delta = 2*a+4, d-a
        # c=2^(-p), coefficient C_B=8. Check the powers with no floats.
        p = 4+(N+5)/(2*delta)
        check("linear vacuum absorption", 3-2*p*delta+N < 0
              and 1+(a+1) == a+2 <= N and 2 <= N
              and d+2-a-2 == delta)
        for r, e, chi, slope in product((F(1), F(3, 2), F(2)), (0, 1, 5),
                                         (F(0), F(1, 3), F(1)), (-1, 0)):
            # Remove the common factor -a*(r^2+e^2)^(-a/2-1).
            radial = r*r+e*e
            by_product = (1-chi)*(d-(a+2)*r*r/radial)-r*slope
            by_parts = (1-chi)*(d-1)+(1-chi)*(1-(a+2)*r*r/radial)-r*slope
            check("separated kernel derivative", by_product == by_parts
                  and abs(by_parts) <= d+a+4)


def tail_repair():
    """Small y0, separate rho and R. The model constants are C=w_min=1."""
    for d, a, p in ((3, F(2), F(4, 3)), (2, F(3, 2), F(3, 2)),
                    (4, F(1), F(6, 5)), (5, F(4), F(11, 10))):
        m = 1+a/d
        beta = p*(m-1)/(2*(m*p-1))
        eta = m*(1-2*beta)+beta
        zeta = eta+beta-1
        ps = (1-beta)/beta

        def power2(x):
            assert x.denominator == 1
            return F(2)**int(x)
        # A fixed small tail can swamp a much smaller energy.
        fixed = 5*zeta.denominator
        term = power2(-fixed*(1+zeta))
        check("fixed tail not absorbable", term > a*(term/16))
        for j in (1, 10, 70):
            # Powers of two with integral powers throughout.
            k = j*ps.denominator
            y0 = power2(F(-k))
            bound = power2(k*(ps-1))/(ps-1)
            step = eta.denominator*zeta.denominator
            l = ((2*k+16+step-1)//step)*step
            rho = power2(F(-l))
            small = power2(-l*(1+zeta))
            mixed = power2(-l*eta)
            h = a.denominator*(l+k+6)
            # A model initial cap J_R(0)=R, whose ratio to R^2 vanishes.
            while (power2(-h*a) > a*y0/8 or
                   2**h+mixed*bound >= rho*2**(2*h)/4):
                h *= 2
            far = power2(-h*a)
            check("rho before radius", small <= a*y0/8 < 1
                  and far <= a*y0/8 and mixed <= a/4 and ps > 1
                  and 2**h+mixed*bound < rho*2**(2*h)/4)
            for yexp, v in product((-k, 0, k), (-4, 0, 5)):
                y = power2(F(yexp))
                ratio = power2(F(v*beta.denominator))
                D = ratio*power2(F(yexp)/beta)
                mix = mixed*power2((F(yexp)/beta+v*beta.denominator)*beta)
                cost = D/power2(yexp*ps)
                primitive = (power2(k*(ps-1))-power2(yexp*(1-ps)))/(ps-1)
                check("tail Young and primitive", y >= y0 and cost == ratio*y
                      and -a*y+small+far+mix <= -a*y/2+mixed*cost
                      and 0 <= primitive <= bound)


def matrix_cap():
    """Nonuniform invariant measures, two Gram features and a skew spatial map."""
    indices = range(3)
    for pi0, gap, sign in product(((1, 1, 1), (2, 3, 5), (1, 7, 4)),
                                  (F(1, 4), F(1, 2), F(1)), (-1, 1)):
        pi = [F(t, sum(pi0)) for t in pi0]
        tau = sign*gap*min(pi)**2/2
        flow = [[gap*pi[i]*pi[j]+(1-gap)*pi[i]*int(i == j) +
                 tau*((j-i+1) % 3-1) for j in indices] for i in indices]
        P = [[flow[i][j]/pi[i] for j in indices] for i in indices]
        A = [[(flow[i][j]-flow[j][i])/2 for j in indices] for i in indices]
        H = [[flow[i][j]-A[i][j] for j in indices] for i in indices]
        check("stationarity and current", all(sum(P[i]) == 1 and min(P[i]) >= 0
              and sum(flow[j][i] for j in indices) == pi[i]
              and sum(A[i]) == sum(A[j][i] for j in indices) == 0
              for i in indices) and A[0][1] != 0)
        for vals in product(range(1, 4), repeat=3):
            # m=3/2. Square nonnegative sides for the mean raised to 3/2.
            f = [[F(vals[(i+j) % 3], 3)**2 for j in indices] for i in indices]
            mean = [sum(pi[i]*f[i][k] for i in indices) for k in indices]
            z = [[x-y for x, y in zip(row, mean)] for row in f]
            for k in indices:
                var = sum(pi[i]*z[i][k]**2 for i in indices)
                cube = sum(pi[i]*F(vals[(i+k) % 3], 3)**3 for i in indices)
                lhs = cube-F(3, 8)*var
                check("uniform Jensen gap", lhs >= 0 and lhs*lhs >= mean[k]**3)

            def gram(v, w):
                return (v[0]+v[1])*(w[0]+w[1])+(v[1]-v[2])*(w[1]-w[2])

            def form(q, test):
                return sum(A[i][j]*test(q[i], q[j]) for i in indices for j in indices)

            exp = sum(H[i][j]*gram(f[i], f[j]) for i in indices for j in indices)
            err = sum(pi[i]*gram(f[i], f[i]) for i in indices)-exp
            ref = gap*sum(pi[i]*gram(z[i], z[i]) for i in indices)
            check("Gram dissipation", err == ref >= 0 and form(f, gram) == 0)

            def vir(v, w):
                return sum((k+1)*v[k]*(w[(k+1) % 3]-w[(k-1) % 3])
                           for k in indices)
            check("centered skew virial", form(f, vir) == form(z, vir))


def dynamics():
    for d, a in parameters():
        th = a/d
        delta = d-a
        # The two factors on a dilated profile are l^(-a) and l^2.
        check("shape and far-field powers", d*th == a
              and d+2-d*(1-th) == a+2 and d-a-1 == delta-1
              and (a <= d-2 or 2*(a+1) > d)
              and (a > d-1) == (0 < delta < 1))
        check("critical clock and cap errors", 2*(a+1)-(a+2) == a > 0
              and (a+2)/d-2*F(1, d) == th and th/((a+2)/d) < 1
              and (d/(a+2))*((a+2)/d) == 1)
        m = 1+th
        eps = (1-th)*(1-1/m)/3
        b = 1/m
        # The reciprocal exponent map from (75) is affine. Check the
        # one-step decrement, including parameters very close to theta=1.
        next_b = (b-(1-th)+eps)/th
        check("well bootstrap exponent", eps > 0 and th+eps < 1
              and b-next_b == 2*eps/th and th*next_b+1-th-eps == b)
        for k in range(1, 5):
            r = F(k, 4)
            # An exact inequality r^m-r^2 <= 1-r via r^m <= r.
            check("moment lower-bound scaling", 1 < m < 2 and
                  r-r*r <= 1-r and r-r*r == r*(1-r))
        if delta < 1:
            lam = (1-delta)/4
            check("oscillation integrability and growth", -1 < delta-1 < 0
                  and delta-2 < -1 and d-1-a-1 == delta-2
                  and 1-delta-2*lam > 0)
    for N in range(2, 10):
        for k in range(1, 4*(N-1)):
            r = 1+F(k, 4)
            check("supercritical total and subcritical wells",
                  1 < r < N and 0 < r/N < 1 and N*(r/N) == r)
    for i, j, k in product(range(1, 6), repeat=3):
        p = (F(i), F(-j, 2), F(k, 2))
        q = (F(-k), F(i, 3), F(j))
        x, y = (F(1, 7), F(2, 7), F(4, 7)), (F(1, 5), F(3, 5), F(1, 5))
        u = sum(h*w for h, w in zip(p, x))
        v = sum(h*w for h, w in zip(q, y))
        pair = sum(x[s]*y[t]*(p[s]-q[t])**2 for s in range(3) for t in range(3))
        var = sum(x[s]*(p[s]-u)**2+y[s]*(q[s]-v)**2 for s in range(3))
        check("two-center moment cost", pair-var == (u-v)**2)
        vel = tuple(y[s]*p[s] for s in range(3))
        avg = sum(x[s]*vel[s] for s in range(3))
        check("moving center cancellation", sum(x[s]*(vel[s]-avg)*q[s] for s in range(3))
              == sum(x[s]*(vel[s]-avg)*(q[s]-q[0]) for s in range(3)))
    for d, n in product((2, 3, 4, 9, 64), (2, 3, 20, 100, 1000)):
        a = d-2+F(1, n)
        theta, delta, gamma = a/d, d-a, (a+2)/d
        check("varying-power detection", 1 <= gamma <= F(5, 4)
              and 0 < theta < 1 and F(1, 2) < delta
              and gamma-2*F(1, d) == theta
              and (d != 2 or a == F(1, n)))
    # Discrete phase averages for the principal symbol after division by
    # its positive modulus. The sign changes on interchanging the two waves.
    c, s = (1, 0, -1, 0), (0, 1, 0, -1)
    for a, b, sign in product(range(6), range(6), (-1, 1)):
        if a == b:
            continue
        vals = [a*x*(sign*x)+b*(sign*y)*(-y) for x, y in zip(c, s)]
        check("opposite phase coefficients", F(sum(vals), 4) == sign*F(a-b, 2)
              and sum(x*y for x, y in zip(c, s)) == 0)


if __name__ == "__main__":
    main()
