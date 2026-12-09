"""Exclude the third-form lambda parent with all finite, noncorner second directions."""
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_scalar_quarter_form_III_reflection_free import zero_matrix
from verify_scalar_quarter_form_III_transverse_open_and_axes import sources
from verify_scalar_quarter_form_III_transverse_parents import determinant, pfaffian, primitive, reduced


def check():
    L,t,p,k,j,v,C,rb,rc,_ = sources()
    R = rb.subs(t,L).col_join(rc).applyfunc(sp.factor)
    T = reduced(R,v,L,p,k,j)
    ghost = sp.Matrix([0,2,0,0,-2*L**2,L**3,0,0])
    assert zero_matrix(T*ghost)
    keep = [i for i in range(8) if i != 1]
    upper = (p*T[:,keep]).applyfunc(sp.cancel)
    allowed = [p,L,p-L,p-1]
    a = primitive(determinant(upper[(0,1,2,5,7,8,9),:],[L,p,k,j]),allowed)
    b = primitive(determinant(upper[(2,3,4,5,6,7,9),:].subs(k,1),[L,p,j]),allowed)
    assert sp.cancel(a/(j*(k-1)**2)) in (1,-1)
    assert sp.cancel(b/(j**2*(j-1))) in (1,-1)
    # The single c-parent row reflected from the b side excludes j=1 on this chart.
    cols = [i for i in range(12) if i not in (3,11)]
    rr = R.subs(j,0)
    rows = (1,2,3,4,7,8,11,12,13,14)
    field = sp.QQ.frac_field(L,p,k)
    H = DomainMatrix.from_Matrix(rr[rows,cols]).convert_to(field)
    assert H.det() == field.from_sympy(-2*L**2*p*(p-L)*(k-1)**2*(k+1)**2)
    rhs = DomainMatrix.from_Matrix(-rr[rows,[3,11]]).convert_to(field)
    solution = H.inv().matmul(rhs).to_Matrix().applyfunc(sp.factor)
    assert all(not x.has(k) for x in solution)
    for f in solution:
        den = sp.denom(f)
        assert all(x in (L,p,p-L,L-p) for x,n in sp.factor_list(den)[1])
    z = sp.Matrix(v)
    z[3] = 1
    for row,i in enumerate(cols):
        z[i] = solution[row,0]+solution[row,1]*v[11]
    assert zero_matrix(rr*z)
    assert pfaffian(C.subs(dict(zip(v,z)),simultaneous=True).applyfunc(sp.factor))(tuple(range(6))) == 0
    for value,rows,expected in (
        (1,(1,2,7,8,11,12,13,14,17,20),-8*L**2*p**2*(p-L)**2),
        (-1,(1,3,4,7,8,9,12,13,14,17),-16*L**2*p*(p-L)),
    ):
        assert sp.cancel(determinant(rr[rows,cols].subs(k,value),[L,p])-expected) == 0
    print("PASS third form lambda parent: all finite second directions outside 0,1,lambda excluded, all ratios")


if __name__ == "__main__":
    check()
