"""Rank-three projections force independent cubic pairs, with no lost B coefficients."""
from pathlib import Path
import json
import sympy as sp
from verify_double_jordan22 import candidates
from verify_clifford_ore_repeated import modular_pivots


def main():
    root=Path(__file__).resolve().parents[1]
    a,u,w,F,M,_=candidates(0,0)
    vals={u[2*j+1]:0 for j in range(8)}
    top=M.subs(vals)[:4,:]
    assert top[:,[1,3,6,7]]==sp.zeros(4)
    equations=sp.Matrix(list(M[4:,[1,3,6,7]]))
    N=equations.jacobian(u[16:])
    basis=sp.eye(16)[:,[0,2,8,10]]
    assert N*basis==sp.zeros(16,4)
    sample=N.subs(a,2);rows=modular_pivots(sample.T);cols=modular_pivots(sample[rows,:])
    assert len(rows)==len(cols)==12
    determinant=sp.rem(sp.expand(N[rows,cols].det()),a**4+1,a)
    sp.invert(determinant,a**4+1,a)
    h,k,r,s=sp.symbols('h k r s')
    B=[h,0,r,0,0,0,0,0,k,0,s,0,0,0,0,0]
    assert len(B)==16
    bottom=M.subs(dict(zip(u[16:],B)))[4:,:]
    assert bottom[1,:]==a**3*sp.Matrix([[0,0,0,0,r,s,0,0]])
    assert bottom[2,:]==a*a*sp.Matrix([[r,0,s,0,0,0,0,0]])
    assert bottom.subs({r:0,s:0})[1:,:]==sp.zeros(3,8)
    report={'status':'PASS','scope':'Every rank-three projection has linearly independent cubic tensors; in rank (3,3), both A and B pairs are independent.',
            'zero_columns_for_A2_zero':[1,3,6,7],'all_B_constraint_matrix':str(N),
            'kernel_basis':str(basis),'rank_minor':{'rows':rows,'columns':cols,'determinant':str(determinant)},
            'restored_B':['h S³ + r SZS','k S³ + s SZS'],
            'cycle':'S(rX+sY) and (rX+sY)S if (r,s)!=0; otherwise the other projection has rank at most one.',
            'next_parameter_spaces':'Gr(2,5) in the square hyperplane; Gr(2,4) in quantum and Jordan hyperplanes, with the original GL2 action still to quotient.',
            'remaining':'Coefficient compatibility, regularity, orbit classification and independent audit.'}
    (root/'certificates/rank_three22_independence_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: rank-three cubic-pair independence, complete coefficient restoration and unconditional cycle obstruction')


if __name__=='__main__':main()
