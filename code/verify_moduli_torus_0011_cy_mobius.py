"""Balanced CY nonparabolic components, orthogonal forms, and intrinsic comparisons."""
from itertools import permutations, product

import sympy as sp

from verify_moduli_cy_external_components import check_tangent
from verify_moduli_one_commutator_rank_five import native, D, E
from verify_moduli_semisimple_two_two_torus import torus_family
from verify_cy_one_commutator_double_split_diagonal_exceptional_volume import RR


J = sp.Matrix([[0,1],[-1,0]])
K = sp.kronecker_product(J,J)
I = sp.I
a,v = sp.symbols('a v', nonzero=True)
UU, VV, UV, VU = (0,1,4,5),(10,11,14,15),(2,3,6,7),(8,12,9,13)


def factor_tensor(matrix):
    rearranged = sp.Matrix(4,4,lambda i,j: matrix[2*(i//2)+j//2,2*(i%2)+j%2])
    assert rearranged.rank() == 1
    i,j = next((i,j) for i in range(4) for j in range(4) if rearranged[i,j])
    return rearranged[:,j].reshape(2,2),rearranged[i,:].reshape(2,2)/rearranged[i,j]


def relation_matrix(m,l):
    left,right = factor_tensor(l)
    q,p = (left*J).T,right*J
    z = m.trace()/4
    assert (m.T*K-K*m).applyfunc(sp.simplify).is_zero_matrix and l.det() == 1
    assert (l.T*K*l-K).applyfunc(sp.simplify).is_zero_matrix
    assert (l.inv()*m*l+(m-2*z*sp.eye(4)).inv()).applyfunc(sp.simplify).is_zero_matrix
    mixed,adjacent = m*K,-l*K
    relation = sp.zeros(16,6)
    for i in range(4):
        relation[UU[i],0] = q[i]
        relation[VV[i],1] = p[i]
        relation[UV[i],2:] = mixed[i,:]
        relation[VU[i],2:] = adjacent.T[i,:]
    return sp.kronecker_product(sp.eye(4),sp.diag(1,1,1/v,1/v))*relation


def orthogonal_pair(name,sign=1):
    if name == 'Jordan pair':
        m = sp.diag(a,1/a,1/a,a)
        m[0,3] = m[1,2] = 1
        return m,sp.diag(1/a,sign*a,sign/a,a)
    e = sp.eye(4)
    transform = sp.Matrix.hstack(e[:,0]+e[:,3],I*(e[:,0]-e[:,3]),
                                 e[:,1]-e[:,2],I*(e[:,1]+e[:,2]))
    swap = sp.Matrix([[0,sign],[1,0]])
    if name == 'two cycles':
        diagonal,permutation = (a,-1/a,-a,1/a),sp.diag(swap,swap)
    elif name == 'one 2-cycle':
        diagonal,permutation = (1,-1,I,-I),sp.diag(swap,1,-sign)
    else:
        assert name == 'four cycle'
        diagonal = (-1,sp.sqrt(2)-1,1,sp.sqrt(2)+1)
        permutation = sp.Matrix([[0,0,0,-1],[1,0,0,0],[0,1,0,0],[0,0,1,0]])
    return tuple(transform*x*transform.inv() for x in (sp.diag(*diagonal),permutation))


def recover(relation,order,minus):
    """Recover BM from the mixed graph even when the original six columns are changed."""
    perm = sp.eye(4)[:,order].T
    relation = sp.kronecker_product(perm,perm)*relation
    if minus:
        relation = sp.kronecker_product(sp.eye(4),sp.diag(1,1,-I,-I))*relation
    forms = []
    for rows in [UU,VV]:
        other = [i for i in range(16) if i not in rows]
        kernel = relation[other,:].nullspace()
        assert len(kernel) == 1
        forms.append((relation[rows,:]*kernel[0]).reshape(2,2))
    q,p = forms
    mixed = sp.Matrix.hstack(*relation[UU+VV,:].nullspace())
    graph = (relation[UV,:]*mixed)*(relation[VU,:]*mixed).inv()
    delta = q.det()*p.det()
    m = (-graph*sp.kronecker_product(q,p.T)*K).applyfunc(sp.simplify)
    z_squared = sp.simplify((m.trace()/4)**2/delta)
    traces = [sp.simplify((b.inv()*b.T).trace()) for b in forms]
    char = m.charpoly().as_poly()
    distinct = char.degree()-sp.gcd(char,char.diff()).degree()
    krylov = sp.Matrix.hstack(*[(m**i).reshape(16,1) for i in range(4)])
    return z_squared,distinct,krylov.rank(),traces


def signed_centralizer(name):
    """After fixing the distinct eigenlines, retain the common top sign and SO determinant."""
    eye = sp.eye(4)
    basis = sp.Matrix.hstack(eye[:,0]+eye[:,3],I*(eye[:,0]-eye[:,3]),
                             eye[:,1]-eye[:,2],I*(eye[:,1]+eye[:,2]))
    m,l = orthogonal_pair(name)
    m = (basis.inv()*m*basis).diagonal()
    l = basis.inv()*l*basis
    allowed = set()
    for sign in (1,-1):
        for perm in permutations(range(4)):
            if any(sp.simplify(m[j]-sign*m[perm[j]]) != 0 for j in range(4)):
                continue
            permutation = eye[:,perm]
            for signs in product((1,-1),repeat=4):
                signed = permutation*sp.diag(*signs)
                if signed.det() == 1 and signed*l == sign*l*signed:
                    allowed.add(sp.ImmutableMatrix(basis*signed*basis.inv()))
    if name == 'four cycle':
        assert len(allowed) == 2
        return
    h = sp.diag(1,-1)
    x = sp.Matrix([[0,1],[1,0]])
    first = sp.kronecker_product(h,h)
    second = (sp.kronecker_product(x,h) if name == 'two cycles'
              else I*sp.kronecker_product(h,sp.eye(2)))
    lifts = {sp.ImmutableMatrix(sign*first**b*second**c)
             for sign,b,c in product((1,-1),range(2),range(2))}
    assert allowed == lifts



def old_components():
    resonance = native(2,3*I/2,0,-I*D/2,E,2*E)
    opposite = native(-1,0,0,sp.Matrix([[0,1],[5,0]]),2*D,3*D)
    cases = [
        (resonance,range(4),True,(sp.Rational(9,10),2,4,[-2,-sp.Rational(8,5)])),
        (opposite,range(4),True,(0,4,4,[-2,2])),
        (torus_family(1),(0,2,1,3),True,(0,4,4,[0,0])),
        (RR,(0,3,1,2),False,(sp.Rational(1,4),4,4,[1,1])),
    ]
    for relation,order,minus,expected in cases:
        assert recover(relation,order,minus) == expected
    print('Four existing components recovered from their published six relation columns.')


if __name__ == '__main__':
    old_components()
    for chart in ('two cycles','one 2-cycle','four cycle'):
        signed_centralizer(chart)
    print('Exact generic signed stabilizers on the four simple eigenlines.')
    for name,sign in [('Jordan pair',-1),('two cycles',1),('one 2-cycle',1),('four cycle',1)]:
        matrix = relation_matrix(*orthogonal_pair(name,sign))
        field = sp.QQ.algebraic_field((1+I)/sp.sqrt(2)) if name == 'four cycle' else sp.QQ_I
        point = {a:2,v:2} if a in matrix.free_symbols else {v:2}
        ranks = (44,44,14,2,16) if len(point)==2 else (44,45,14,1,15)
        check_tangent(name,matrix,point,ranks,field=field)
    print('PASS: four new balanced CY twist components.')
