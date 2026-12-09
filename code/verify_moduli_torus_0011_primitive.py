"""Primitive scalar Nakayama with a balanced two-plane marking.

Symbolic skew-block identities and generic cubic obstructions on both irreducible
singular incidence sources are checked over Q(i), hence also for the conjugate
phase. The last test checks the double-transposition source at a regular point.
"""
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_moduli_cy_external_components import check_tangent
from verify_moduli_central_binary_component import mu_matrix


J = sp.Matrix([[0,1],[-1,0]])
K = sp.kronecker_product(J,J)
phase = sp.I
I2 = sp.eye(2)


def partial_transpose(matrix):
    return sp.Matrix(4,4,lambda i,j: matrix[2*(i//2)+j%2,2*(j//2)+i%2])


def mixed_blocks(x,y,q,p):
    matrix = sp.kronecker_product(x,I2)+sp.kronecker_product(I2,y)
    a = matrix*K
    b = phase*sp.kronecker_product(q.T,p)
    opposite = partial_transpose(a)/phase
    return a.row_join(b).col_join((-b.T).row_join(opposite))


def relation_plane(q,p,mixed):
    pivots = mixed.rref()[1]
    assert len(pivots) == 4
    relation = sp.zeros(16,6)
    for i in range(2):
        for j in range(2):
            relation[4*i+j,0] = q[i,j]
            relation[4*(i+2)+j+2,1] = p[i,j]
            idx = 2*i+j
            relation[4*i+j+2,2:] = mixed[idx,pivots]
            relation[4*(2+j)+i,2:] = mixed[idx+4,pivots]
    return relation


def skew_blocks():
    a,b,c,d,e,f = sp.symbols('a b c d e f')
    x,y = sp.Matrix([[a,b],[c,-a]]),sp.Matrix([[d,e],[f,-d]])
    left,right = sp.kronecker_product(x,I2),sp.kronecker_product(I2,y)
    matrix = left+right
    alternating = matrix*K
    assert (alternating+alternating.T).is_zero_matrix
    assert partial_transpose(alternating)*K == right-left
    assert ((right-left)*matrix-(d*d+e*f-a*a-b*c)*sp.eye(4)).applyfunc(sp.expand).is_zero_matrix


def singular_incidence():
    p,q,k = sp.symbols('p q k')
    field = sp.QQ_I.frac_field(p,q,k)
    x,y = sp.eye(2)[:,0],sp.eye(2)[:,1]
    for left,right in [((p*x+y)*x.T,k*x*(q*x+y).T),
                       (y*x.T,sp.Matrix([[p,q],[k,0]]))]:
        mixed = mixed_blocks(sp.diag(1,-1),sp.diag(1,-1),left,right)
        relations = relation_plane(left,right,mixed)
        assert DomainMatrix.from_Matrix(mu_matrix(relations)).convert_to(field).rank() == 42
    print('Both singular incidence strata: generic cubic dimension 22.')


def opposite_chart():
    k,v = sp.symbols('k v')
    left = right = sp.Matrix([[0,1],[1,0]])
    x = sp.Matrix([[0,1],[k,0]])
    y = sp.Matrix([[0,1],[k-phase,0]])
    mixed = mixed_blocks(x,y,left,right)
    relations = relation_plane(left,right,mixed)
    twist = sp.diag(1,1,1/v,1/v)
    relations = sp.kronecker_product(sp.eye(4),twist)*relations
    check_tangent('opposite crossing chart', relations, {k:2,v:2}, (44,44,14,2,16))


if __name__ == '__main__':
    skew_blocks()
    singular_incidence()
    opposite_chart()
    print('PASS: primitive balanced quartics.')
