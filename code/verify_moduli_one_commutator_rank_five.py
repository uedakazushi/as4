"""Exact mixed-rank-five witnesses and Jordan collisions with one commutator."""
import sympy as sp

from moduli_tangent import build_tangent_data, quotient_projection, relation_matrix
from verify_moduli_central_binary_component import mu_matrix, vectorize
from verify_scalar_minus_zero_rank_five_complement_pure import J

I = sp.I
E = sp.Matrix([[0,1],[0,0]])
D = sp.diag(1,-1)
r, h, t, y, z, a, b, v = sp.symbols('r h t y z a b v', nonzero=True)


def graph(r,h,X,Y,Z):
    M = sp.kronecker_product(X,D)+sp.kronecker_product(Y,E)+sp.kronecker_product(Z,E.T)
    return J*(M-h*sp.eye(4))*(sp.diag(1,r,1,r)*J).inv()


def native(r,h,t,X,Y,Z):
    G = graph(r,h,X,Y,Z)
    upper, lower = sp.eye(4)+G, sp.eye(4)-G
    rows = []
    for col in range(4):
        relation = {}
        for row in range(4):
            u, p = row//2, 2+row%2
            relation[u,p], relation[p,u] = upper[row,col], lower[row,col]
        rows.append(relation)
    rows.extend([{(2,3):1-r-2*h,(3,2):1-r+2*h},
                 {(0,1):1-r,(1,0):r-1,(2,3):t,(3,2):t}])
    return relation_matrix(rows)


def orbit_check(name, matrix, parameters, point, ordinary_count, expected, domain):
    data = build_tangent_data(matrix.subs(point),[matrix.diff(p).subs(point) for p in parameters],
                              coefficient_domain=domain)
    orb, pars = data['orbit'],data['parameters']
    assert (data['theta']*orb.row_join(pars)).applyfunc(sp.simplify).is_zero_matrix
    ordpar = pars[:,:ordinary_count]
    matrices = [data['mu'],data['theta'],orb,ordpar,orb.row_join(ordpar)]
    if ordinary_count < len(parameters):
        matrices.append(orb.row_join(pars))
    ranks = tuple(m.to_DM().rank() for m in matrices)
    assert ranks == expected, (name,ranks)
    print(name,ranks)


def rank_witnesses():
    o = sp.zeros(2)
    field = sp.QQ.algebraic_field(I)
    quantum = native(a*a-h*h,h,0,a*D,o,o)
    orbit_check('quantum',quantum,[a,h],{a:3,h:1},2,(44,42,12,2,14),sp.QQ)
    # a^2=r-(1-r)^2/4 on the line a=1+b(r-1) through (1,1).
    rr = 1+(1-2*b)/(b*b+sp.Rational(1,4))
    aa = 1+b*(rr-1)
    assert sp.cancel(aa**2-rr+(1-rr)**2/4) == 0
    tail = native(rr,I*(1-rr)/2,t,aa*D,o,o)
    orbit_check('tail',tail,[b,t],{b:2,t:1},2,(44,43,13,2,14),field)
    res = native(r,I*(1+r)/2,0,I*(1-r)*D/2,y*E,z*E)
    res = sp.kronecker_product(sp.eye(4),sp.diag(1/v,1/v,1,1))*res
    orbit_check('resonance',res,[r,y,z,v],{r:2,y:1,z:2,v:1},3,(44,44,14,3,15,16),field)
    opp = native(-1,0,0,sp.Matrix([[0,1],[y*z-1,0]]),y*D,z*D)
    orbit_check('opposite',opp,[y,z],{y:2,z:3},2,(44,42,14,2,15),sp.QQ)

    A, B, q, d = sp.symbols('A B q d',nonzero=True)
    universal_tail = relation_matrix([
        {(3,2):1,(2,3):-q}, {(0,2):1,(2,0):-A}, {(0,3):1,(3,0):-B},
        {(1,2):1,(2,1):-q/A}, {(1,3):1,(3,1):-1/(q*B)},
        {(1,0):1,(0,1):-d,(2,3):-1},
    ])
    orbit_check('four-letter tail',universal_tail,[A,B,q,d],{A:2,B:3,q:5,d:7},4,(44,43,13,4,17),sp.QQ)


def opposite_branches():
    alpha, beta = sp.symbols('alpha beta')
    R = native(-1,0,0,sp.Matrix([[0,1],[y*z-1,0]]),y*D,z*D)
    R[10,5] += 2*alpha
    R[15,5] += 2*beta
    R = sp.kronecker_product(sp.eye(4),sp.diag(1/v,1/v,1,1))*R
    point = {y:2,z:3,v:1,alpha:0,beta:0}
    orbit_check('opposite twist', R, [y,z,v], point | {v:2},2,(44,44,14,2,15,16),sp.QQ)

    derivatives = [R.diff(p).subs(point) for p in (y,z,alpha,beta,v)]
    data = build_tangent_data(R.subs(point), derivatives)
    orbit, par = data['orbit'], data['parameters']
    assert orbit.row_join(par).to_DM().rank() == 18
    assert (data['theta']*orbit.row_join(par)).is_zero_matrix
    mu = data['mu']
    cols = mu.to_DM().rref()[1]
    rows = mu[:,cols].T.to_DM().rref()[1]
    inverse = mu.extract(rows,cols).inv()
    normal, _ = quotient_projection(data['theta'])
    twist = mu_matrix(derivatives[-1])
    mixed_obstructions = []
    for derivative in derivatives[2:4]:
        square = mu_matrix(derivative)
        mixed = square[:,cols]*inverse*twist[rows,:]+twist[:,cols]*inverse*square[rows,:]
        obstruction = data['quotient3']*mixed*data['syzygies']
        mixed_obstructions.append(normal*vectorize(obstruction))
    certificate = sp.Matrix.hstack(*mixed_obstructions)[[11,16],:]
    assert certificate == sp.diag(-4,-4)
    print('opposite transverse Schur minor:', certificate.det())


def basis_changes():
    k = (r-I)/(r+I)
    for sign,rr,yy,zz,factor in ((1,r,y,z,1),(-1,1/r,y/r,z/r,-1)):
        hh = sign*I*(1+rr)/2
        G = graph(rr,hh,sign*I*(1-rr)*D/2,yy*E,zz*E)
        mixed = -(sp.eye(4)-G)*(sp.eye(4)+G).inv()
        target = sp.diag(k,-1/k,-I,-I)
        target[2,1], target[3,0] = z*(1+I)/(r-I), y*(-1+I)/(r+I)
        assert (mixed-factor*target).applyfunc(sp.factor).is_zero_matrix
        pp = -(1-rr-2*hh)/(1-rr+2*hh)
        assert sp.factor(pp+(1-r-I*(1+r))/(1-r+I*(1+r))) == 0

    e = sp.symbols('e',nonzero=True)
    rr = 1+e
    C = sp.eye(2)+E/e
    assert (C*sp.diag(1,rr)*C.inv()-sp.Matrix([[1,1],[0,rr]])).applyfunc(sp.cancel).is_zero_matrix
    for x0,y0,z0,Xend,Yend in ((0,e,1/e,E,sp.zeros(2)),(-1/e,1,-1/e**2,sp.zeros(2),E)):
        X, Y, Z = -I*e*D/2+x0*E, y0*E, z0*E
        M = sp.kronecker_product(X,D)+sp.kronecker_product(Y,E)+sp.kronecker_product(Z,E.T)
        B = sp.kronecker_product(sp.eye(2),C.T)
        end = (B.inv()*M*B).applyfunc(sp.cancel).subs(e,0)
        target = sp.kronecker_product(Xend,D)+sp.kronecker_product(Yend,E)+sp.kronecker_product(I*D,E.T)
        assert end == target


if __name__ == '__main__':
    rank_witnesses()
    basis_changes()
    opposite_branches()
    print('PASS: both resonance signs and Jordan collisions')
