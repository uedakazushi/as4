"""Five concise symmetric-projection candidates at scalar quarter Nakayama c=3."""
from pathlib import Path
from itertools import product,combinations,combinations_with_replacement
import json,sympy as s
from verify_scalar_large_commutators import K,cyclic,WORDS,INDEX
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_three_commutators_projections'
a,b,c,d=Y
CASES={'common_factor':[a*b,a*c,a*d],
 'twisted_cubic':[a*c-b*b,a*d-b*c,b*d-c*c],
 'conic_line':[a*c-b*b,a*d,b*d],
 'chain_lines':[a*b,b*c,c*d],
 'double_structure':[a*a,a*b,a*d-b*c]}

def main():
    # General conciseness lemma: enforce antisymmetry for a pair involving d,
    # then cyclicity; all remaining words involving d vanish for lambda !=1.
    active=[w for w in WORDS if 3 in w];lookup={w:j for j,w in enumerate(active)}
    conciseness=[]
    for lam in [-1,s.I,-s.I]:
        rows=[]
        for w in active:
            row=[0]*len(active);row[lookup[w[-1:]+w[:-1]]]+=1;row[lookup[w]]+=lam;rows.append(row)
            if 3 in w[:2]:
                row=[0]*len(active);row[lookup[w]]+=1;row[lookup[(w[1],w[0],w[2],w[3])]]+=1;rows.append(row)
        rank=s.Matrix(rows).rank();assert rank==len(active)
        conciseness.append({'lambda':str(lam),'words_with_d':len(active),'equation_rank':rank})
    # All four concise primitive minor nets and their dual two-planes.
    u,v=s.symbols('u v');Ms={
     'twisted_cubic':s.Matrix([[a,b,c],[b,c,d]]),
     'conic_line':s.Matrix([[a,b,0],[b,c,d]]),
     'chain_lines':s.Matrix([[b,d,0],[0,a,c]]),
     'double_structure':s.Matrix([[a,b,0],[c,d,a]])}
    Ps={'twisted_cubic':s.Matrix([[0,u,v],[-u,-v,0]]),
        'conic_line':s.Matrix([[0,u,v],[-u,0,0]]),
        'chain_lines':s.Matrix([[0,0,u],[v,0,0]]),
        'double_structure':s.Matrix([[u,0,v],[0,0,-u]])}
    expected_gcd={'twisted_cubic':0,'conic_line':1,'chain_lines':2,'double_structure':2}
    minor_records=[]
    for name,M in Ms.items():
        P=Ps[name];assert s.expand(sum(M[i,j]*P[i,j] for i in range(2) for j in range(3)))==0
        coeff=M.reshape(6,1).jacobian(Y);assert coeff.rank()==4
        pcoeff=P.reshape(6,1).jacobian([u,v]);assert pcoeff.rank()==2 and coeff.T*pcoeff==s.zeros(4,2)
        minors=[s.expand(M.extract([0,1],ij).det()) for ij in combinations(range(3),2)]
        mon2=[s.prod(Y[j] for j in ij) for ij in combinations_with_replacement(range(4),2)]
        A=s.Matrix([[s.Poly(q,*Y).coeff_monomial(mm) for mm in mon2] for q in minors]);B=s.Matrix([[s.Poly(q,*Y).coeff_monomial(mm) for mm in mon2] for q in CASES[name]])
        assert A.rank()==B.rank()==A.col_join(B).rank()==3
        pm=[s.expand(P.extract([0,1],ij).det()) for ij in combinations(range(3),2)]
        gcd=s.gcd_list(pm);assert s.Poly(gcd,u,v).total_degree()==expected_gcd[name]
        minor_records.append({'case':name,'matrix':M.tolist(),'dual_pencil':P.tolist(),'dual_minor_gcd':str(gcd)})
    # Normal-rank-one pencil alternatives have fewer than three independent minors.
    degenerate=[s.Matrix([[0,0,a],[b,c,d]]),s.Matrix([[0,a,b],[0,c,d]])]
    assert [s.Matrix.hstack(*[tensor_quad(M.extract([0,1],ij).det()) for ij in combinations(range(3),2)]).rank() for M in degenerate]==[2,1]
    # Exact full cyclic kernels, retaining every SS coefficient and homogeneous direction.
    C=[s.kronecker_product(K[i],K[j])-s.kronecker_product(K[j],K[i]) for i,j in combinations(range(6),2)]
    reports=[]
    for name,qs in CASES.items():
        U=list(map(tensor_quad,qs));AA=[s.kronecker_product(U[i],U[j])-s.kronecker_product(U[j],U[i]) for i,j in combinations(range(3),2)]
        mixed=[s.kronecker_product(q,k)-s.kronecker_product(k,q) for q in U for k in K];basis=s.Matrix.hstack(*(AA+mixed+C))
        M=s.Matrix.hstack(*[cyclic(basis[:,j],s.I) for j in range(36)]);ns=M.nullspace();N=s.Matrix.hstack(*ns)
        expected=4 if name=='common_factor' else 3;assert len(ns)==expected and N[:3,:].rank()==3
        assert (M*N).applyfunc(s.expand)==s.zeros(256,expected)
        sy=s.symbols('l:12');eq=sum(qs[j]*sum(sy[4*j+k]*Y[k] for k in range(4)) for j in range(3));L,_=s.linear_eq_to_matrix(s.Poly(s.expand(eq),*Y).coeffs(),sy)
        assert 12-L.rank()==(3 if name=='common_factor' else 2)
        # Concise quadrics themselves: no common contraction direction.
        contraction=s.Matrix.vstack(*[s.hessian(q,Y) for q in qs]);assert contraction.rank()==4
        reports.append({'case':name,'quadrics':list(map(str,qs)),'cyclic_kernel_dimension':expected,'SS_projection_rank':3,'kernel_coordinates':[list(map(str,n)) for n in ns],'linear_syzygy_dimension':12-L.rank()})
    report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Five projection candidates only; no regularity or full algebra orbit claim.',
       'scalar_nonidentity_symmetric_conciseness':conciseness,'primitive_minor_nets':minor_records,'full_cyclic_kernels':reports,
       'limitations':['Exhaustive syzygy and pencil-normalization arguments are proved in the manuscript.','Rank6, all-specialization regularity and full coefficient orbits inside these five candidates remain.']}
    (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2,default=str)+'\n');print('PASS: nonidentity-scalar conciseness; all4 primitive minor nets plus common factor; full cyclic kernels')
if __name__=='__main__':main()
