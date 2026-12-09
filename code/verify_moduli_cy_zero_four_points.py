"""Ordinary CY components at four reduced basepoints and at the double cover."""
import sympy as s

from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_full_shared_invertible_reduction import normal
from verify_moduli_nil22_retwists import theta_ranks


def chart(lam, x, g, p, h, eta):
    i = s.I
    def point(entries, volume=s.Rational(1, 8)):
        return {**dict.fromkeys(x, 0), **{x[j]: v for j, v in entries.items()}, g: volume}
    H = point({0: 1, 1: 1, 2: p, 5: 1, 9: (lam**2-1)/16, 14: lam**2/(16*(p-1)),
               19: -lam/(16*(p-1)), 20: p/(16*(p-1))})
    R = point({0: 1, 1: 1, 2: 1, 5: 1, 9: (lam**2-1)/16,
               10: -i*lam**2/(4*(lam+1)), 16: -i/(4*(lam+1)),
               15: i*lam/(4*(lam+1)), 11: i*lam/(4*(lam+1)),
               14: lam**4/(16*(lam+1)**2), 19: lam**2/(16*(lam+1)**2),
               20: 1/(16*(lam+1)**2)})
    J = point({0: 1, 1: 1, 2: 1, 5: 1, 10: eta*(1-i)/8, 11: -eta*(1+i)/8,
               12: h, 13: -eta*(1+i)*h/4, 14: h**2+i/32, 15: eta*(1+i)/8,
               16: eta*(1-i)/8, 17: i*h, 18: eta*(1-i)*h/4,
               19: i*(h**2-s.Rational(1,32)), 20: -h**2+i/32}, i/8)
    return H, R, J


def four_points():
    l, x, g, U, K, A, B, C, vol, residual, relations = setup()
    p, h, t = s.symbols("p h t")
    H, R, _ = chart(l, x, g, p, h, 1)
    r = s.Symbol("r")
    P = normal(l, r, x, g, 1)
    for values, params, rank in [(H, {l: 2, p: 5}, 43), (R, {l: 2}, 44),
                                  (P, {l: 2, r: 3}, 43)]:
        assert residual.xreplace(values).subs(params).applyfunc(s.cancel).is_zero_matrix
        matrix = relations.xreplace(values).subs(params)
        assert theta_ranks(matrix.to_DM().convert_to(s.QQ_I)) == (44, rank)

    # Both embeddings of sqrt(1/32) and both signs of J, in a residue field.
    def residue(a):
        re, im = s.expand_complex(a).as_real_imag()
        def mod(q):
            num, den = s.fraction(q)
            return int(num)*pow(int(den), -1, 97)
        return (mod(re)+22*mod(im)) % 97
    assert (22**2+1) % 97 == 0
    roots = [v for v in range(97) if (32*v*v-1) % 97 == 0]
    assert len(roots) == 2
    for eta in (1, -1):
        J = chart(l, x, g, p, h, eta)[2]
        for root in roots:
            M = relations.xreplace(J).subs({l: s.I, h: root})
            assert theta_ranks(M.applyfunc(residue).to_DM().convert_to(s.GF(97))) == (44, 43)

    b = (l*l-1)/16
    Hl = dict(H)
    Hl[x[5]], Hl[x[9]] = b, 1
    diag = {**dict.fromkeys(x, 0), g: t/8, x[0]: t/16, x[20]: 1, x[2]: 1,
            x[5]: 1, x[9]: (l+1)*(l-t)/16, x[14]: l*(l+1-t)/16}
    for values in (Hl, diag):
        assert residual.xreplace(values).applyfunc(s.cancel).is_zero_matrix
    z = s.Symbol("z", nonzero=True)
    det = s.diag(1, z, z, 1)
    action = s.kronecker_product(det, det)
    edge = (U.T*U).inv()*U.T*action*U
    new = action*relations.xreplace(H)*edge.inv()
    assert (new-relations.xreplace(Hl)).applyfunc(
        lambda v: s.cancel(v).subs(z**2, 1/b).cancel()).is_zero_matrix

    perm = s.eye(4)[:, [3, 2, 1, 0]]
    T = s.kronecker_product(perm, perm)
    S = (U.T*U).inv()*U.T*T*U
    E = (K.T*K).inv()*K.T*T*K
    for values in (H, R):
        transformed = S*B.xreplace(values)*E.T/(2*(S*A*S.T)[0, 5])
        b0, beta, b5 = transformed[0, 0], transformed[0, 1], transformed[2, 2]
        M = s.diag(1, z*beta/b0, z, beta)*perm
        assert s.cancel(b5+1) == 0
        assert (M*M-beta*s.diag(1,-1,-1,1)).applyfunc(
            lambda v: s.cancel(v.subs(z**2,b0*b5))).is_zero_matrix


def double_cover():
    i, h = s.I, s.Integer(2)
    a,b,c,d = list(s.eye(4).columnspace())
    def xy(x,y):
        return s.kronecker_product(x,y)
    def sq(x):
        return xy(x,x)
    def com(x,y):
        return xy(x,y)-xy(y,x)
    def rows(a,b,c,d,h):
        return [xy(b,a)-i*xy(a,b),xy(d,c)-i*xy(c,d)]
    def II(a,b,c,d,h):
        return rows(a,b,c,d,h) + [sq(a)+2*h*com(b,c),sq(b)+2*com(a,d),
                                 sq(c)-2*h*com(a,d),sq(d)+2*com(b,c)]
    I = rows(a,b,c,d,h) + [sq(a)+2*h*com(b,d),sq(b)+2*com(a,c),
                            sq(c)-2*h*com(b,d),sq(d)+2*com(a,c)]
    for data in [I, II(a,b,c,d,h)]:
        assert theta_ranks(s.Matrix.hstack(*data).to_DM().convert_to(s.QQ_I)) == (44, 44)
    # DCC1(II) in the S2B1 presentation over the full Laurent parameter ring.
    h = s.Symbol('h', nonzero=True)
    rho, D = s.symbols('rho D', nonzero=True)
    A,C,k = -2*h/D,rho*h,4*i*h
    def reduce(val):
        frac = s.cancel(val)
        numerator, denominator = s.fraction(frac)
        return s.rem(s.rem(numerator, D**2-rho/2, D), rho**2+4*i,rho).expand()
    x,y,p,q = a,b,c,d
    known = [xy(x,y)-i*xy(y,x),xy(p,q)-i*xy(q,p),sq(x)-k*sq(q),sq(p)-k*sq(y),
             com(x,q)+i*sq(y),com(y,p)-i*sq(q)]
    original = s.Matrix.hstack(*known)
    basis = list(original.T.rref()[1])
    target = s.Matrix.hstack(*II(A*y,x,C*q,D*p,h))
    change = original[basis,:].inv()*target[basis,:]
    assert (original*change-target).applyfunc(reduce).is_zero_matrix
    assert all(s.cancel(v) != 0 for v in [A,C,D])
    F = s.diag(i,1,-i,-1)
    T = s.diag(1,1,-1,1)*s.eye(4)[:,[2,3,0,1]]
    assert T*T == F**2 and T*F == -F*T


if __name__ == '__main__':
    four_points()
    double_cover()
    print('four reduced points and both double covers: verified')
