"""Two ordinary components cover the double-split three- and four-cross supports."""
import sympy as sp
from sympy.polys.fields import field
from sympy.polys.matrices import DomainMatrix

from verify_cy_one_commutator_double_split_cross_triple_reduction import R, g, x
from verify_cy_one_commutator_double_split_full_symmetric_candidates import W, normal, r
from verify_cy_one_commutator_double_split_full_zero_external import normal as zero_normal, y, z
from verify_cy_one_commutator_double_split_triple_decomposable import normal as triple, ss, u, w
from verify_cy_one_commutator_double_split_triple_eighth_nonisotropic import normal as nondecomposable
from verify_moduli_central_binary_component import mu_matrix, vectorize
from verify_moduli_cy_full_cross_component import coefficients


def check_specialization(source, values, target):
    for variable, expression in zip(x, source):
        reduced = sp.cancel(sp.sympify(expression).subs(values, simultaneous=True))
        assert sp.cancel(reduced - target[variable]) == 0, variable


def boundary():
    ring, p0, m0, z0, v0 = field("p,m,z,v", sp.QQ)
    coeffs, _ = coefficients(p0, m0, z0, v0)
    frac = [ring(c).as_expr() for c in coeffs]
    p, m, zz, v = sp.symbols("p m z v")
    check_specialization(frac, {p: 2*ss-1/sp.Integer(4), m: sp.Rational(1,4),
                                zz: u*w, v: u*w**2}, triple())
    # Restrict before substituting the coordinates of the one-external chart.
    tt, sig, qq = sp.symbols("t sigma q")
    h = sp.Rational(1,64)-tt**2/4
    C = 1/tt+32*qq+256*tt**2*sig*qq**2
    delta = 16*tt*sig*qq
    B, A = C+delta, C+2*delta+sig
    V = qq-h*C+2*h/tt
    one = dict(zip(x, [A,B,C,V+tt-h*(A-C),h*h*A,V-h*(B-C),V,h*h*B,h*h*C,
                       0,1,1,h,h,tt]))
    check_specialization([sp.cancel(f.subs(m, -p)) for f in frac],
                         {p: tt, zz: V, v: h*h*C}, one)
    zero_arc = {sig: 8192*(y-z), qq: -1/(32*tt)+64*(y+z)}
    zero_coeffs = [sp.cancel(sp.sympify(one[a]).subs(zero_arc)) for a in x]
    check_specialization(zero_coeffs, {tt: 0}, zero_normal())

    fsc = normal()
    xx = [fsc[a] for a in x]
    hh, kk = xx[12], xx[13]
    # Generator swap P of (FBO); it is invertible on the punctured curve.
    transform = [-xx[4]/hh**2, -xx[7]/(hh*kk), -xx[8]/kk**2, -kk*xx[3]/hh,
                 -kk**2*xx[0], xx[9]-xx[5], -hh*xx[6]/kk, -hh*kk*xx[1],
                 -hh**2*xx[2], xx[9], 1, 1, kk, hh, -xx[14]]
    amp = sp.Symbol("alpha")
    arc = [sp.cancel(sp.sympify(a).subs(W, 2+r+amp*r*r)) for a in transform]
    check_specialization(arc, {r: 0}, nondecomposable(amplitude=-8*sp.I*amp))
    print("PASS: FDC3 -> TD1 and FO1 -> FZ1; FSC1--2 -> TN1.")



def diagonal():
    from verify_cy_one_commutator_double_split_external_both import F
    from verify_cy_one_commutator_double_split_eighth_decomposable import normal as eb2, zz
    from verify_cy_one_commutator_double_split_eighth_nonisotropic import (
        normal as en2, boundary as en3, z as en_parameter,
    )
    lam = sp.Symbol("lambda", nonzero=True)
    weights = (0,1,2,-1,-2,0,1,-1,0,0,0,1,-1,0,0)
    basis = sp.diag(lam, 1, 1, lam)
    action = sp.kronecker_product(basis, basis)
    scaled = {a: a*lam**j for a,j in zip(x, weights)}
    assert all(sp.expand(c) == 0 for c in action*F*action.T - lam**2*F.xreplace(scaled))

    ring, S, B, A, E = field("s,b,a,e", sp.QQ)
    p, m = ring(1)/4+A*E**2, 2*S-ring(1)/4
    k = S*(ring(1)/4-S)
    q = ring(1)/4+k*B
    values, _ = coefficients(p, m, k*q/E, k*(S+k*B))
    expressions = [(ring(a)*E**j).as_expr() for a,j in zip(values, weights)]
    s, b, e = sp.symbols("s b e")
    check_specialization(expressions, {e:0, s:ss, b:zz}, eb2())

    fsc = normal()
    arc = [sp.cancel(fsc[a]*r**j) for a,j in zip(x,weights)]
    check_specialization(arc, {r:0, W:2-512*sp.I*en_parameter}, en2())
    for eps in (0, 1):
        arc = [sp.cancel(sp.sympify(fsc[a]).subs(
            {r:e**2,W:2+(1-512*sp.I*eps)*e**2}, simultaneous=True)*e**(3*j))
               for a,j in zip(x,weights)]
        check_specialization(arc, {e:0}, en3(eps))
    print("PASS: diagonal-torus covariance and all decomposable/nondecomposable 1/8-volume diagonal points.")


def tangent():
    def exact(matrix):
        return DomainMatrix.from_Matrix(matrix).convert_to(sp.QQ_I).to_sparse()
    coeff = R.subs(normal(), simultaneous=True)
    point = {r: 3, W: 4}
    relation = coeff.subs(point)
    M = exact(mu_matrix(relation))
    K = M.nullspace().transpose()
    Q = M.transpose().nullspace()
    Q2 = exact(relation.T).nullspace()
    free = [j for j in range(16) if j not in exact(relation.T).rref()[1]]
    def flatten(matrix):
        return exact(vectorize(matrix.to_Matrix()))
    derivatives = []
    for j in range(6):
        for word in free:
            delta = sp.zeros(16, 6)
            delta[word, j] = 1
            derivatives.append(flatten(Q*exact(mu_matrix(delta))*K))
    theta = DomainMatrix.hstack(*derivatives)
    assert M.rank() == 44 and theta.rank() == 43
    orbit = []
    for a in range(4):
        for b in range(4):
            E = sp.zeros(4)
            E[a, b] = 1
            action = sp.kronecker_product(E, sp.eye(4)) + sp.kronecker_product(sp.eye(4), E)
            orbit.append(flatten(Q2*exact(action*relation)))
    params = [flatten(Q2*exact(coeff.diff(z).subs(point))) for z in (r, W)]
    orbit = DomainMatrix.hstack(*orbit)
    params = DomainMatrix.hstack(*params)
    assert (orbit.rank(), params.rank(), orbit.hstack(params).rank()) == (15, 2, 17)
    print("PASS: FSC Gaussian rational ranks (44,43,15,2,17).")


if __name__ == "__main__":
    boundary()
    diagonal()
    tangent()
