"""Square coupling with invertible second form: two positions of its polar line."""
import sympy as sp

from exact_multivariate_hilbert import FractionField, hilbert
from verify_scalar_minus_one_odd_star_horizontal_complete import native, x, y, z, m, n, o


def tangent(u, lam):
    return [
        {'xt':1,'tx':-1,'xx':-1,'tt':-lam}, {'xy':1,'yx':-1,'ty':-1,'yt':-1},
        {'ty':1,'yt':1,'xt':-u,'tx':u}, {'yz':1,'zy':-1,'tx':-1,'xt':-1},
        {'zx':1,'xz':-1,'tz':-1,'zt':-1,'xt':-1,'tx':1},
        {'yz':1,'zy':1,'xx':1,'tt':1}]


def transverse(p, K):
    return [
        {'yz':1,'zy':-1,'tx':1,'xt':1}, {'zx':1,'xz':-1,'ty':1,'yt':1},
        {'xy':1,'yx':-1,'xt':p*K,'tx':-p*K}, {'tz':1,'zt':1,'xt':p,'tx':-p},
        {'ty':1,'yt':1,'xx':p,'tt':p*K-1/p}, {'xx':1,'yy':1,'zz':1,'tt':K}]


def check_columns(S, v, k, j, gamma, mu, change, rows, pivot_words):
    Q = x*x.T
    V = (v*y).row_join(sp.zeros(3, 1))
    cur, source = native(Q, S, V, (gamma+mu*j)*Q+o*k*S, k, j)
    a = (v*y).cross(x)
    expected = (-o*S.adjugate()).row_join(a*x.T).col_join((x*a.T).row_join(gamma*Q))
    assert (cur.subs({m:mu, n:0})-expected).applyfunc(sp.factor).is_zero_matrix
    image = sp.kronecker_product(change, change)*source.subs({m:mu, n:0})
    words = [a+b for a in 'xyzt' for b in 'xyzt']
    rel = sp.Matrix([[row.get(w, 0) for row in rows] for w in words])
    pivots = [words.index(w) for w in pivot_words]
    minor = rel[pivots, :]
    assert minor.det() in (-2, 1)
    assert (image-rel*minor.inv()*image[pivots, :]).applyfunc(sp.factor).is_zero_matrix


def native_identifications():
    A, v, u, lam, r, K = sp.symbols('A v u lam r K', nonzero=True)
    Q = x*x.T
    S = A*Q+y*z.T+z*y.T
    for mu, j in [(0, lam/(o*A)**2), (-u*o*A**2, 1/(o*A)**2)]:
        check_columns(S, v, 1/(o**2*A), j, -mu/(o*A)**2, mu, sp.diag(1,A/v,v,o*A),
                      tangent(-mu/(o*A**2), j*(o*A)**2), ['xt','xy','ty','zy','zx','yz'])
    A = r**2
    S = A*Q+y*y.T+z*z.T
    k = K/(o**2*A)
    h = o*k+1/(o*A)
    check_columns(S, v, k, k/A-A*h**2/v**2, -v**2*k/(A*h), v**2/h,
                  sp.diag(1/r,1,1,o*r), transverse(v/(o*r**3*h), K),
                  ['yz','zx','xy','tz','ty','zz'])


def hilbert_obstructions():
    s = sp.Symbol('s')
    field = FractionField([s])
    for relations, expected in [(tangent(0,s), [1,4,10,20,36]),
                                (tangent(s,1), [1,4,10,20,35,59]),
                                (transverse(s,1/s**2), [1,4,10,20,35,59])]:
        rows = [[('xyzt'.index(w[0]), 'xyzt'.index(w[1]), field.from_sympy(sp.sympify(v)))
                 for w,v in row.items() if v != 0] for row in relations]
        assert hilbert(rows, field, len(expected)-1)[0] == expected


if __name__ == '__main__':
    native_identifications()
    hilbert_obstructions()
    print('PASS native relations in both positions and both tangent obstructions and the transverse zero-square coefficient divisor')
