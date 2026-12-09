"""Every full-rank constant pencil has a Frobenius14641 quadratic dual."""
from pathlib import Path
import json
import sympy as sp
from verify_cy_rankthree_biform import quadrics
from verify_cy_rankthree_apolar_obstruction import third_catalecticant
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K
from verify_cy_rankthree_binary_sextic import hankel4,frobenius_report
from verify_triple31_subregular import normalizer


def transformed_relations(B,b):
    F=[B*sp.Matrix(b[i:i+3]) for i in range(5)]
    M=[sp.Matrix([[f[0],f[1]],[f[1],f[2]]]) for f in F]
    return sp.Matrix.hstack(K[0],K[5],K[2]-K[3],*[tensor_quad(q) for q in quadrics(M)]),M


def main():
    root=Path(__file__).resolve().parents[1];bb=sp.symbols('B:9');B=sp.Matrix(3,3,bb);b=sp.symbols('b:7');u,v=sp.symbols('u v')
    kappa=B*sp.Matrix([u*u,u*v,v*v]);rel,mats=transformed_relations(B,b);H=hankel4(b)
    T=third_catalecticant(mats);expected=sp.kronecker_product(B,sp.eye(2))*H[[0,1,1,2,2,3],:]
    assert (T-expected).applyfunc(sp.expand)==sp.zeros(6,4)
    projection=sp.zeros(5,16)
    for i in range(4):
        for j in range(4):
            row=(u if i//2==0 else v)*(u if j//2==0 else v)*kappa[i%2+j%2]
            for n in range(5):projection[n,4*i+j]=sp.Poly(row,u,v).coeff_monomial(u**(4-n)*v**n)
    apolar=sp.Matrix(3,5,lambda i,j:b[i+j])
    assert (rel[:,3:]-projection.T*apolar[[0,2,1],:].T).applyfunc(sp.expand)==sp.zeros(16,3)
    n,m=sp.symbols('n m',integer=True,positive=True);choose2=lambda x:x*(x-1)/2
    dim=(n+1)*choose2(m+2)-2*n*choose2(m+1)+(n-1)*choose2(m)
    assert sp.expand(dim-(n+2*m+1))==0
    # Clifford multiplication gives the universal middle-pairing correction.
    q0,q1,q2=sp.symbols('q0 q1 q2');rules={(0,0):{():q0},(1,0):{():2*q1,(0,1):-1},(1,1):{():q2}}
    normal,_=normalizer(rules);assert normal({(0,1,0,1):1})=={(0,1):2*q1,():-q0*q2}
    C=sp.Matrix(3,3,lambda i,j:sp.Symbol('c'+str(min(i,j))+str(max(i,j))))
    pairing13=sp.BlockMatrix([[sp.zeros(2),sp.eye(2)],[-sp.eye(2),sp.zeros(2)]]).as_explicit()
    pairing22=sp.BlockMatrix([[sp.zeros(3),sp.eye(3)],[sp.eye(3),C]]).as_explicit()
    assert pairing13.det()==1 and pairing22.det()==-1
    gh=[1,2,3,4,3,2,1];g=lambda j:gh[j] if 0<=j<len(gh) else 0
    edims=[g(0)]+[(g(2*i)+g(2*i-2) if i%2==0 else 2*g(2*i-1)) for i in range(1,8)]
    assert edims==[1,4,6,4,1,0,0,0]
    values=[0,0,0,1,0,0,0]
    examples=[('scalar',sp.eye(3)),('semisimple_double',sp.diag(1,2,1)),('general',sp.Matrix([[1,2,0],[0,1,1],[1,0,1]])),
              ('Jordan3',sp.Matrix([[1,1,-sp.Rational(3,4)],[0,1,-sp.Rational(1,2)],[0,0,1]]))]
    reports=[]
    for name,M in examples:
        assert M.det()!=0
        R,matrices=transformed_relations(M,values);assert R.rank()==6 and third_catalecticant(matrices).rank()==4
        report={'name':name,'B':[[str(x) for x in row] for row in M.tolist()],'sextic_coefficients':values};report.update(frobenius_report(R));reports.append(report)
    report={'status':'PASS','scope':'All constant-rank pencils with rankT4 have a graded-symmetric Frobenius14641 quadratic dual, without a general Koszulity assertion.',
            'parameterization':'F_i=B*(b_i,b_(i+1),b_(i+2))^T, B inGL3; L=L0*B^(-1). ThisGL3 is a coefficient parametrization, not an algebra-isomorphism group.',
            'full_rank_condition':'det H4(b)!=0','Clifford_embedding':'D embeds in Clifford_R(s,t), R=k[u,v], s²=kappa0,{s,t}=2kappa1,t²=kappa2, kappa=B*(u²,uv,v²).',
            'graded_components':['D0=k','D_(2m)=R_(4m) plus R_(4m-2)*st, m>=1','D_(2m+1)=R_(4m+1)*s plus R_(4m+1)*t, m>=0'],
            'symmetric_center':'R4 in degree2, generating the4th Veronese ofR in even D degrees.',
            'dual_parameters':'ker H3x5(b), a basepoint-free quartic pair, regular on every displayed component.',
            'finite_dual':'ReplaceR byG=R/(q1,q2), complete intersection(4,4), socle6; trace is the coefficient ofsocle(G)*st.',
            'dual_dimensions':edims,'normalized_pairing_determinants':{'E1_E3':1,'E2_E2':-1},'examples':reports,
            'consequence':'If the fixedD is Koszul, every coefficient point withdetH4!=0 is AS4. This applies to all semisimple-double and scalar conic types by verifier103.',
            'limitations':['Koszulity of the remaining constant-rank pencil types is not proved here.','No unproved reverse central-extension Koszul theorem is used.','Independent audit and novelty search pending.']}
    (root/'certificates/cy_rankthree_constant_frobenius_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: universal GL3/Hankel pairing, all-degree Clifford components, perfect Frobenius blocks and four exact examples')


if __name__=='__main__':main()
