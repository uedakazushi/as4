"""Finite pencil condition giving the full diagonal Clifford Hilbert series."""
from pathlib import Path
from itertools import combinations
import json
import sympy as sp
from verify_cy_rankthree_biform import coefficient_matrices
from verify_cy_rankthree_apolar_obstruction import third_catalecticant
from verify_cy_rankthree_central_pencil import pencil_quadrics,universal_segre_relations
from verify_cy_rankthree_quadratic_center import quotient,commutator_coordinates
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import S
from verify_triple31_subregular import normalizer,add,scale,mul

U,V=sp.symbols('u v')


def commutator_matrix(left):
    rows=[]
    for i in range(2):
        a,b,c=[left[i,2*j]*U+left[i,2*j+1]*V for j in range(3)]
        rows.extend([[b/2,-c],[-a,b/2]])
    return sp.Matrix(rows)


def cubic_minor_matrix(matrix):
    minors=[sp.expand(matrix[list(rows),:].det()) for rows in combinations(range(4),2)]
    mons=[U**3,U*U*V,U*V*V,V**3]
    return sp.Matrix([[sp.Poly(m*q,U,V).coeff_monomial(w) for q in minors for m in [U,V]] for w in mons]),minors


def main():
    root=Path(__file__).resolve().parents[1]
    a,b,c=sp.symbols('alpha beta gamma');x={(0,):1};y={(1,):1}
    bracket=lambda p,q:add(mul(p,q),scale(mul(q,p),-1))
    C=bracket(mul(x,x),y);D=bracket(mul(y,y),x)
    F=add(scale(mul(x,x),a),scale(add(mul(x,y),mul(y,x)),b/2),scale(mul(y,y),c))
    assert bracket(x,F)==add(scale(C,b/2),scale(D,-c))
    assert bracket(y,F)==add(scale(C,-a),scale(D,b/2))
    z0,z1,z2=sp.symbols('z0 z1 z2')
    rules={(0,0):{():z0},(1,0):{():2*z1,(0,1):-1},(1,1):{():z2}}
    normal,reduce_at=normalizer(rules)
    for word in [(0,0,0),(1,0,0),(1,1,0),(1,1,1)]:
        assert add(reduce_at(word,0),scale(reduce_at(word,1),-1))=={}
    # Full diagonal coefficient formulas, with the small endpoints handled separately.
    r=sp.Symbol('r',integer=True,positive=True)
    choose2=lambda x:x*(x-1)/2
    even=(2*r+1)*(choose2(r+2)+choose2(r+1))-4*r*(choose2(r+1)+choose2(r))+(2*r-1)*(choose2(r)+choose2(r-1))
    odd=2*((2*r+2)*choose2(r+2)-2*(2*r+1)*choose2(r+1)+2*r*choose2(r))
    assert sp.expand(even-8*r)==0 and sp.expand(odd-4*(2*r+1))==0
    reports=[]
    examples=[('generic_witness',[(-1)**i*(i+1) for i in range(15)]),('failure94',[1,1,1,1,1,0,1,1,1,0,1,0,0,1,0]),
              ('regular_Ore97',[0,1,0,0,1,0,0,0,0,1,0,0,1,0,0]),('late_failure98',[1,1,2,0,7,11,0,2,0,1,3,5,0,5,3])]
    for name,values in examples:
        T=third_catalecticant(coefficient_matrices(values));left=sp.Matrix.vstack(*[v.T for v in T.T.nullspace()])
        M=commutator_matrix(left);Q,minors=cubic_minor_matrix(M);rank=Q.rank()
        assert (rank==4)==(name!='failure94')
        relations=sp.Matrix.hstack(*universal_segre_relations(),*[tensor_quad(q) for q in pencil_quadrics(left)])
        C3,_,_=quotient(relations,3)
        op=sp.Matrix.vstack(*[sp.Matrix.hstack(*[commutator_coordinates(C3,z,i) for z in S]) for i in range(4)])
        assert (op.rank()==0)==(rank==4)
        entry={'name':name,'commutator_matrix':[[str(x) for x in row] for row in M.tolist()],
               'minor_cubic_matrix_rank':rank,'D3_dimension':C3.cols,'symmetric_commutator_rank':op.rank()}
        if rank==4:
            _,pivots=Q.rref();minor=Q[:,list(pivots)];assert minor.det()!=0
            # This exact inverse expresses every binary cubic in the minor ideal.
            assert minor*minor.inv()==sp.eye(4)
            entry.update(cubic_minor_columns=list(pivots),cubic_minor_determinant=str(minor.det()),
                         cubic_identity_coefficients=[[str(x) for x in row] for row in minor.inv().tolist()],
                         all_degree_Hilbert_series='(1+t)^2/(1-t)^2',symmetric_quadratic_center_dimension=5)
        reports.append(entry)
    report={'status':'PASS','scope':'Finite sufficient criterion for the full Hilbert series and centrality of all symmetric quadratic products of D; no Koszulity conclusion.',
            'condition':'The4x2 commutator matrix has rank2 at every point ofP1, equivalently its six2x2 minors generate all binary cubics after multiplication byu,v.',
            'annihilation':'Each maximal minor annihilates both[s²,t] and[t²,s]; all row cubics do so. Hence the entire diagonal agrees with the two-generator Clifford quotient.',
            'Clifford_base':'S=k[u,v,z0,z1,z2]/(L1(u,v) dot z,L2(u,v) dot z), deg u,v=(1,0), deg z=(0,2).',
            'Clifford_basis':['1','s','t','st'],'bigraded_Hilbert_series':'(1-x*y²)^2*(1+y)^2/((1-x)^2*(1-y²)^3)',
            'all_degree_diagonal_Hilbert_series':'(1+t)^2/(1-t)^2','examples':reports,
            'late_counterexample':'Example98 satisfies the finite criterion and has the exact full Hilbert series, but is not Koszul by verifier99.',
            'limitations':['Criterion is stated as sufficient; necessity is not asserted.','Koszulity remains a separate problem.','Independent audit and novelty search pending.']}
    (root/'certificates/cy_rankthree_dual_clifford_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: commutator identities, four Clifford overlaps, all-degree diagonal formulas and finite cubic-minor certificates')


if __name__=='__main__':main()
