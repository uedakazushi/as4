"""A rank-five even generalized Weyl family and its one-torus twists over QQ(i)."""
import sympy as sp

from moduli_tangent import build_tangent_data, relation_matrix


def twisted_relations(T, F, other, v):
    assert (F-T*other*T.T).applyfunc(sp.factor).is_zero_matrix
    relations = []
    for letter, action in enumerate((T,T.inv())):
        for col in range(2):
            relation = {(letter,2+col):1}
            relation.update({(2+row,letter):-action[row,col] for row in range(2)})
            relations.append(relation)
    for letter, form in enumerate((F,other)):
        relation = {(letter,1-letter):1}
        relation.update({(2+row,2+col):-form[row,col] for row in range(2) for col in range(2)})
        relations.append(relation)
    return sp.kronecker_product(sp.eye(4),sp.diag(1/v,v,1,1))*relation_matrix(relations)


def certify():
    r, kappa, n, b, v = sp.symbols("r kappa n b v", nonzero=True)
    delta = 1-r
    a = sp.I*r*(1-kappa)/(kappa*delta)
    c = (r/kappa-a**2)/b
    m = (1-kappa)*a
    beta = -(1-r*kappa)*c/n
    gamma = (1-kappa/r)*b/n
    assert sp.factor(m**2-beta*gamma*n**2+delta**2) == 0
    X = sp.Matrix([[a,b],[c,-a]])
    H = kappa*sp.diag(1,1/r)*X.T
    T = (-(sp.eye(2)-H)*(sp.eye(2)+H).inv()).applyfunc(sp.factor)

    F = -sp.Matrix([[beta,(m+delta)/n],[(m+delta)/n,gamma]])/2
    other = -sp.Matrix([[beta,(m-delta)/n],[(m-delta)/n,gamma]])/2
    matrix = twisted_relations(T, F, other, v)
    point = {r:2,kappa:3,b:1,n:1,v:1}
    ordinary = T.subs(point).applyfunc(sp.simplify)
    assert all(sp.simplify(z) != 0 for z in [ordinary[0,1],ordinary[1,0],ordinary[0,0]-ordinary[1,1]])
    assert sp.simplify(ordinary.det()) != 0
    data = build_tangent_data(matrix.subs(point),
                              [matrix.diff(x).subs(point) for x in (r,kappa,b,n,v)],
                              coefficient_domain=sp.QQ.algebraic_field(sp.I))
    orbit, par = data["orbit"], data["parameters"]
    assert (data["theta"]*orbit.row_join(par)).applyfunc(sp.simplify).is_zero_matrix
    matrices = (data["mu"],data["theta"],orbit,par[:,:4],orbit.row_join(par[:,:4]),orbit.row_join(par))
    ranks = tuple(matrix.to_DM().rank() for matrix in matrices)
    assert ranks == (44,43,14,4,16,17), ranks
    print("QQ(i), (r,kappa,b,n,v)=(2,3,1,1,1):", ranks)


def jordan_complement():
    eta, v = sp.symbols('eta v', nonzero=True)
    u = eta**2/(sp.I*(1-eta))
    E = sp.Matrix([[0,1],[0,0]])
    eps = E-E.T
    H = -eps*(sp.I*sp.Matrix([[1,eta],[1-2/eta,-1]])-u*E)*eps.inv()*(sp.eye(2)+E).inv()
    T = (-(sp.eye(2)-H)*(sp.eye(2)+H).inv()).applyfunc(sp.factor)
    R = twisted_relations(T, sp.diag(1/u,-sp.S.Half), sp.diag(-1/u,-sp.S.Half), v)
    point = {eta:3,v:1}
    data = build_tangent_data(R.subs(point), [R.diff(z).subs(point) for z in (eta,v)],
                              coefficient_domain=sp.QQ.algebraic_field(sp.I))
    orbit, par = data['orbit'], data['parameters']
    assert (data['theta']*orbit.row_join(par)).applyfunc(sp.simplify).is_zero_matrix
    ranks = tuple(m.to_DM().rank() for m in (data['mu'],data['theta'],orbit,par,
                                              orbit.row_join(par[:,:1]),orbit.row_join(par)))
    assert ranks == (44,43,14,2,15,16)
    print('Jordan complement, QQ(i), (eta,v)=(3,1):', ranks)


if __name__ == "__main__":
    certify()
    jordan_complement()
