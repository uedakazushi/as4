"""Primitive scalar finite-projective points with a pure commutator."""
from itertools import combinations, product

import sympy as sp

from verify_cy_three_commutators_reduction import Y, tensor_quad
from verify_moduli_nil22_retwists import theta_ranks
from verify_moduli_primitive_length_two import compression, orbit, top as double_top
from verify_moduli_scalar_sections import cyclic_basis
from verify_scalar_large_commutators import K, cyclic

I = sp.I
E = sp.eye(16)


def pair(i,j,coefficient=1):
    return E[:,4*i+j]+coefficient*E[:,4*j+i]


def unique_top(R):
    left = sp.Matrix.hstack(*R.T.nullspace()).T
    forms = [sp.SparseMatrix(16,16,{(4*a+b,4*c+d):v for (a,b,c,d),v in basis.items()})
             for basis in cyclic_basis(I)]
    equations = sp.Matrix.hstack(*[(left*f).reshape(160,1) for f in forms]).applyfunc(sp.expand)
    coefficients = equations.to_DM().convert_to(sp.QQ_I).nullspace().to_Matrix()
    assert coefficients.rows == 1
    m = sum((c*f for c,f in zip(coefficients,forms)),sp.zeros(16)).applyfunc(sp.expand)
    assert m.rank() == 6
    return m


def six_edges(x):
    # Reconstruct the two exact linear kernels used to define the seven coordinates in QSL1.
    a,b,c,d = Y
    quadrics = list(map(tensor_quad,(a*b,a*c,a*d,b*c,b*d,c*d)))+K
    Z = sp.Matrix.hstack(*quadrics)
    pairs = list(combinations(range(12),2))
    columns = [sp.kronecker_product(quadrics[i],quadrics[j])-sp.kronecker_product(quadrics[j],quadrics[i])
               for i,j in pairs]
    N = sp.Matrix.hstack(*sp.Matrix.hstack(*[cyclic(v,I) for v in columns]).nullspace())
    assert N.cols == 18
    sym_null = sp.Matrix([[1,1,1,1,x,x+1]+[0]*6])
    matrices = []
    for p in range(N.cols):
        M = sp.zeros(12)
        for (i,j),v in zip(pairs,N[:,p]):
            M[i,j],M[j,i] = v,-v
        matrices.append(M)
    kernel = sp.Matrix.hstack(*sp.Matrix.hstack(*[(sym_null*M).T for M in matrices]).nullspace())
    coeff = sp.Matrix([1,-1,0,-1/x,-1/x,1/x,1/x])/4
    M = sum((v*m for v,m in zip(kernel*coeff,matrices)),sp.zeros(12))
    return (Z*M*Z.T).applyfunc(sp.expand)


def six_relations(name):
    if name == 'Q1':
        return sp.Matrix.hstack(pair(1,2),E[:,0]+I*E[:,6],
                               E[:,1]+E[:,2]-I*(E[:,4]+E[:,8]),pair(3,0,-1),
                               E[:,13]+I*E[:,11]-I*E[:,8],E[:,14]+I*E[:,7]-E[:,2])
    if name == 'conic':
        return sp.Matrix.hstack(pair(0,1,I),pair(0,2,I),pair(0,3,-I),pair(1,2)-2*E[:,15],
                               pair(2,3,-1)+2*I*E[:,0],pair(1,3,-1)+2*I*E[:,0])
    x = sp.Integer(3)
    sym = sp.Matrix.hstack(E[:,0]-E[:,15],E[:,5]+E[:,15]/x,E[:,10]-E[:,15]/x,
                          pair(0,1)-pair(2,3),pair(0,3)-pair(2,3),pair(1,2)-pair(2,3)/x)
    G = sp.zeros(4)
    G[2,0],G[3,1],G[0,2],G[1,3] = I*x,1,I,x
    return sp.kronecker_product(sp.eye(4),G.inv()*sp.diag(1,-1,1,-1))*sym


def pair_certificate(name):
    R = six_relations(name)
    assert theta_ranks(R.to_DM().convert_to(sp.QQ_I)) == (44,42)
    w = unique_top(R)
    U,T = ((0,2),(1,3)) if name == 'cycle' else ((0,3),(1,2))
    sign = sp.diag(*[-1 if i in U else 1 for i in range(4)])
    action = sp.kronecker_product(sign,sign)
    assert action*w*action == -w
    u,v = U
    base = (E[:,5*u],E[:,5*v]) if name == 'cycle' else (E[:,5*v],pair(u,v))
    assert all(w*b == sp.zeros(16,1) for b in base)
    cols = [4*j+k for j in U for k in T]+[4*k+j for j in U for k in T]
    ur = [4*j+k for j,k in product(U,repeat=2)]
    tr = [4*j+k for j,k in product(T,repeat=2)]
    P = w[ur,cols]
    assert P.rank() == 2
    null = sp.Matrix.hstack(*P.nullspace())
    reduced = (w[tr,cols]*null).applyfunc(sp.expand)
    Q = (0,1,1,0)
    assert reduced.rank() == reduced.row_join(sp.Matrix(Q)).rank() == 1
    forms = [orbit((j,)+word) for j in U for word in product(T,repeat=3)]
    assert compression(forms,tr,cols,null,Q).rank() == 13


def conic_certificate():
    R = six_relations('conic')
    assert theta_ranks(R.to_DM().convert_to(sp.QQ_I)) == (44,44)
    s = sp.Symbol('s', nonzero=True)
    top = double_top('W',0,0,0)+I*s**2*(orbit('1233')-orbit('1323')+orbit('1332'))
    transform = sp.Matrix([[s,0,0,1],[-s,0,0,1],[0,1,0,0],[0,0,1,0]])
    X = sp.kronecker_product(transform,transform)
    curve = (X*top*X.T).applyfunc(sp.expand)
    q = sp.Symbol('q',nonzero=True)
    # q tends to zero and s=v/q^2 tends to infinity.
    scale = sp.diag(q**3,q**3,1,q)
    D = sp.kronecker_product(scale,scale)
    # v^2=i/4 is the constant matching the two nonzero coefficient scales.
    # Use a formal separate coefficient to avoid choosing a fourth root in the base field.
    v = sp.Symbol('v', nonzero=True)
    limit = (D*curve.subs(s,v/q**2)*D/q**3).applyfunc(sp.cancel).subs(q,0)
    assert all(sp.degree(entry,v) in (sp.S.NegativeInfinity,0,2) for entry in limit)
    limit = limit.subs(v**2,I/4)
    reorder = sp.Matrix([[0,1,0,0],[0,0,1,0],[1,0,0,0],[0,0,0,1]])
    target = sp.kronecker_product(reorder,reorder)*R
    assert limit.rank() == target.row_join(limit).rank() == 6


if __name__ == '__main__':
    top = six_edges(sp.Integer(3))
    rel = top[:,top.rref()[1]]
    assert theta_ranks(rel.to_DM().convert_to(sp.QQ_I)) == (44,44)
    for name in ('cycle','Q1'):
        pair_certificate(name)
    conic_certificate()
    print("PASS: four finite-projective rows, the pair-kernel ranks, and the full W-to-conic specialization.")
