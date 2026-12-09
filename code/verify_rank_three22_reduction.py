"""Binary quadratic hyperplanes, all cubic intersections and symmetric-plane exclusion."""
from itertools import product
import json
from pathlib import Path
import sympy as sp
from verify_double_jordan22 import candidates


def main():
    root=Path(__file__).resolve().parents[1]
    p=sp.symbols('p');v=sp.symbols('v:8');words=list(product(range(2),repeat=3))
    eye=sp.eye(8)
    quantum=[eye[:,0],sp.Matrix([0,p*p,p,0,1,0,0,0]),sp.Matrix([0,0,0,p*p,0,p,1,0]),eye[:,7]]
    cases=[('square',sp.Matrix([[1,0],[0,0]]),[eye[:,j] for j in (2,3,5,6,7)],[0,1,4]),
           ('quantum',sp.Matrix([[0,1],[-p,0]]),quantum,[1,2,3,5]),
           ('Jordan',sp.Matrix([[1,1],[-1,0]]),[sp.Matrix([1,-2,-1,2,0,0,0,0]),
             sp.Matrix([-1,1,0,0,-1,1,0,0]),sp.Matrix([1,0,1,0,2,0,2,0]),eye[:,7]],[0,1,2,4])]
    reports=[]
    for name,Q,basis,pivot in cases:
        equations=[]
        for k in range(2):
            equations.append(sum(Q[i,j]*v[words.index((i,j,k))] for i,j in product(range(2),repeat=2)))
            equations.append(sum(Q[i,j]*v[words.index((k,i,j))] for i,j in product(range(2),repeat=2)))
        E=sp.Matrix(equations).jacobian(v);B=sp.Matrix.hstack(*basis)
        assert E*B==sp.zeros(4,len(basis)) and B.rank()==len(basis)
        rows=list(E[:,pivot].T.rref()[1]);minor=sp.factor(E[rows,pivot].det())
        assert minor in (1,-1,2,-2) and len(rows)==8-len(basis)
        reports.append({'quadratic_type':name,'Q':str(Q),'cubic_constraint_matrix':str(E),
                        'cubic_basis':str(B),'dimension':len(basis),'unit_minor':str(minor)})
    # The omitted p=1 is the alternating annihilator, hence K_U=Sym² U.
    a,u,w,F,M,_=candidates(0,0);c=sp.symbols('c:8')
    first=sum((c[j]*quantum[j].subs(p,1) for j in range(4)),sp.zeros(8,1))
    second=sum((c[j+4]*quantum[j].subs(p,1) for j in range(4)),sp.zeros(8,1))
    values={u[2*j]:first[j] for j in range(8)}|{u[2*j+1]:second[j] for j in range(8)}
    def red(value):return sp.rem(sp.expand(value),a**4+1,a)
    top=M.subs(values)[:4,:]
    assert (top[:,[4,6,5,7]]-a**3*top[:,:4]).applyfunc(red)==sp.zeros(4)
    bottom=M[4:,:]
    difference=(bottom[:,[4,6,5,7]]-a**3*bottom[:,:4]).applyfunc(red)
    coefficient=sp.Matrix(list(difference)).jacobian(u[16:])
    determinant=sp.factor(coefficient.det())
    assert determinant==a**16*(a*a+1)**8*(a**4-a*a+1)**4 and red(determinant)==16
    report={'status':'PASS','scope':'Necessary normal forms for rank-three projections and exclusion of Sym²(U).',
            'hyperplane_normal_forms':['x²','xy-p yx, p!=1 (p=0 included)','x²+xy-yx'],
            'parameter_equivalence':'For nonzero p, p and p^-1 describe the same hyperplane orbit; p=0 is the nonsymmetric rank-one orbit.',
            'cubic_intersections':reports,'symmetric_plane_top_identity':'M_U[:,(4,6,5,7)] = a³ M_U[:,(0,1,2,3)]',
            'all_B_coefficient_matrix':str(coefficient),'determinant':str(determinant),'determinant_mod_a4_plus1':16,
            'obstruction':'Rank(M_U)=rank(M)=3 forces the same column identity on every B row, hence B=0, contradicting the other projection rank.',
            'remaining':'All rank-three orbit compatibility, regularity and global coverage; this is not a rank-(3,3) classification.'}
    (root/'certificates/rank_three22_reduction_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: all binary hyperplane cubic bases and exact symmetric rank-three exclusion')


if __name__=='__main__':main()
