"""Frobenius rank certificates on the entire invertible RP1 secant plane."""
from itertools import product
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from verify_semisimple_direct345_secant_axis import relations
from verify_semisimple_direct348_diagonal_secant_filtration import compressed

k,a,c = sp.symbols("k a c")
D = 2*(k+1)*a*a+k
equation = c*c-(2*k+1)*(2*a*a-1/(k+1))


def reduce_value(value):
    n,d = sp.fraction(sp.cancel(value))
    # All special-fiber denominators come from the original admissible chart.
    assert not d.has(c)
    return sp.factor(sp.rem(n,equation,c)/d)


def blocks():
    r = relations(k,a,c)
    even,odd = [0,1,4,5,10,11,14,15], [2,3,6,7,8,12,9,13]
    L,F = r[even,:4],r[even[:4],:4]
    det = reduce_value(F.det())
    assert sp.cancel(det+D/(k+1))==0
    pivot = [10,11,14,15,2,7]
    assert sp.factor(r[pivot,:].det()) in [k*(k+1),-k*(k+1)]
    coeff = (r*r[pivot,:].inv()).applyfunc(reduce_value)
    odd_columns = r[odd,4:]
    dual_flat = sp.zeros(16)
    for ids, block in [
        (even,(L*F.adjugate()*L.T/det).applyfunc(reduce_value)),
        (odd,odd_columns*sp.Matrix([[0,1],[-1,0]])*odd_columns.T),
    ]:
        for i,j in product(range(8),repeat=2):
            dual_flat[ids[i],ids[j]] = block[i,j]
    for i,j,l,m in product(range(4),repeat=4):
        assert reduce_value(dual_flat[4*i+j,4*l+m]-(1 if m>=2 else -1)*dual_flat[4*m+i,4*j+l])==0
    assert (dual_flat-coeff*dual_flat[pivot,:]).applyfunc(reduce_value)==sp.zeros(16)
    rules = [[(i,1)]+[(p,-coeff[i,j]) for j,p in enumerate(pivot) if coeff[i,j]]
             for i in range(16) if i not in pivot]
    m2 = [coeff[[4*i+j for i in range(4)],:] for j in range(4)]
    m3 = [dual_flat[pivot,list(range(4*j,4*j+4))] for j in range(4)]
    return [compressed(m2,rules).applyfunc(reduce_value),
            compressed(m3,rules).applyfunc(reduce_value)]


def verify():
    minors = [
        [([6,19,24,30,2,15,7,23,8,12],[16,21,17,20,11,6,10,14,2,7],-a*a*k/(k+1)**2),
         ([29,36,26,39,25,37,4,38,13,27],[5,8,0,13,22,9,1,12,4,19],-k)],
        [([5,32,12,25,43,44,50,51],[2,7,3,6,12,13,8,9],k*(k+1)),
         ([46,49,47,48,45,52,57],[4,1,5,0,14,11,10],k+1)],
    ]
    for matrix,pair in zip(blocks(),minors):
        for rows,cols,value in pair:
            minor = DomainMatrix.from_Matrix(matrix[rows,cols])
            assert reduce_value(minor.domain.to_sympy(minor.det())-value)==0
        (r0,c0,_),(r1,c1,_) = pair
        assert matrix[r0,c1].is_zero_matrix and matrix[r1,c0].is_zero_matrix
    print("PASS secant a!=0: 20 cubic and 15 quartic pivots on every admissible fiber; axis covered separately")


def verify_split_incidence():
    k,a,c,u,v = sp.symbols('k a c u v')
    r = relations(k,a,c)
    w = sp.Matrix([[1,u,0,0],[0,0,1,v]])
    # Columns use xx,xy,yx,yy in the even relation basis.
    left = (sp.kronecker_product(w,sp.eye(4))*r)[:,:4]
    right = (sp.kronecker_product(sp.eye(4),w)*r)[:,:4]
    left_det = left[[0,1,6,7],:].det()
    right_det = right[[0,2,5,7],:].det()
    assert sp.expand(left_det-right_det-
                     ((k+1)*u*u-1)*(c*(k*v*v+1)-2*a*(2*k+1)*v))==0
    print("PASS secant split planes: two-by-two bidegree determinant difference factors")


if __name__ == "__main__":
    verify()
    verify_split_incidence()
