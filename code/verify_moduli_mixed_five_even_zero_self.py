"""Rank-five zero-self and pure-complement charts. Witnesses over QQ and QQ(i)."""
import sympy as sp

from moduli_tangent import build_tangent_data, relation_matrix
from verify_scalar_minus_zero_rank_five_complement_pure import J


r, xi, alpha, beta, y, z, v = sp.symbols('r xi alpha beta y z v', nonzero=True)
D = sp.diag(1, -1)
E = sp.Matrix([[0, 1], [0, 0]])


def chart(kind):
    X = xi*D
    Y = Z = sp.zeros(2)
    m = xi-r/xi
    if kind == 'pure diagonal':
        m = 0
    if kind == 'pure opposite':
        m = 0
        X = sp.Matrix([[0,1],[y*z-1,0]])
        Y, Z = y*D, z*D
    if kind == 'off':
        Y = sp.Matrix([[0, y], [z, 0]])
    if kind == 'opposite':
        m = 2*xi
        Y, Z = y*D, (1-xi**2)*D/y
    M = sp.kronecker_product(X,D)+sp.kronecker_product(Y,E)+sp.kronecker_product(Z,E.T)
    G = J*(M-m*sp.kronecker_product(D,D))*(sp.diag(1,r,1,r)*J).inv()
    if kind == 'diagonal':
        assert (G-sp.diag(r/xi,-1/xi,-r/xi,1/xi)).applyfunc(sp.factor).is_zero_matrix
        ell, v0 = (r-xi)/(r+xi), (1-xi)/(1+xi)
        assert [sp.factor((u-1)/(u+1)-q) for u,q in zip(G.diagonal(),(ell,1/v0,1/ell,v0))] == [0]*4
    if kind == 'opposite':
        H = G[:2,:2].subs(r,-1)
        T = -(sp.eye(2)-H)*(sp.eye(2)+H).inv()
        assert (T-sp.Matrix([[0,-(xi+1)/y],[-y/(xi-1),0]])).applyfunc(sp.factor).is_zero_matrix
    relations = []
    upper, lower = sp.eye(4)+G, sp.eye(4)-G
    for col in range(4):
        relation = {}
        for row in range(4):
            u, w = row//2, 2+row%2
            relation[u,w], relation[w,u] = upper[row,col], lower[row,col]
        relations.append(relation)
    c = m/(1-r)
    tail = 1 if kind.startswith('pure') else c
    relations.extend([{(2,3):1,(3,2):1}, {(0,1):1+c,(1,0):c-1,(2,2):tail*alpha,(3,3):tail*beta}])
    mat = relation_matrix(relations)
    if kind == 'pure diagonal':
        return mat.subs(r,xi**2), [xi,alpha,beta], {xi:2,alpha:1,beta:2}
    if kind == 'pure opposite':
        return mat.subs(r,-1), [y,z,alpha,beta], {y:2,z:3,alpha:1,beta:2}
    if kind == 'off':
        return mat.subs(xi,sp.I), [r,y,z,alpha,beta], {r:2,y:1,z:1,alpha:1,beta:2}
    if kind == 'opposite':
        mat = sp.kronecker_product(sp.eye(4),sp.diag(1/v,v,1,1))*mat.subs(r,-1)
        return mat, [xi,y,alpha,beta,v], {xi:3,y:1,alpha:1,beta:2,v:1}
    return mat, [r,xi,alpha,beta], {r:2,xi:3,alpha:1,beta:1}


if __name__ == '__main__':
    for kind, expected in [('diagonal',(44,43,14,4,16)),('off',(44,43,15,5,17)),
                           ('opposite',(44,43,14,4,16,17)),('pure diagonal',(44,43,14,3,15)),
                           ('pure opposite',(44,43,15,4,17))]:
        matrix, parameters, point = chart(kind)
        data = build_tangent_data(matrix.subs(point), [matrix.diff(s).subs(point) for s in parameters],
                                  coefficient_domain=sp.QQ.algebraic_field(sp.I) if kind=='off' else sp.QQ)
        orbit, par = data['orbit'], data['parameters']
        assert (data['theta']*orbit.row_join(par)).applyfunc(sp.simplify).is_zero_matrix
        ordinary = par[:,:4] if kind=='opposite' else par
        matrices = [data['mu'], data['theta'], orbit, ordinary, orbit.row_join(ordinary)]
        if kind == 'opposite':
            matrices.append(orbit.row_join(par))
        ranks = tuple(m.to_DM().rank() for m in matrices)
        assert ranks == expected, ranks
        print(kind, ranks)
