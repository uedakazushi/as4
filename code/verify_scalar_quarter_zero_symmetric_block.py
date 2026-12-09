"""Scalar Nakayama +/-i, vanishing symmetric-symmetric top block."""
from pathlib import Path
from itertools import combinations
import json,sympy as s
from verify_scalar_large_commutators import volume,S,K,cyclic
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_zero_symmetric_block'

def main():
    I=s.eye(4);Omega=volume();SM=s.Matrix.hstack(*S);KM=s.Matrix.hstack(*K);Z=SM.row_join(KM);ZI=Z.inv()
    def tensor(T):
        out=s.zeros(256,1)
        for j in range(4):
            matrices=[I]*4;matrices[j]=T;out+=s.I**j*s.kronecker_product(*matrices)*Omega
        return out
    # The full A=0 ambient skew space has60 mixed and15 alternating coefficients.
    ambient=s.Matrix.hstack(*[s.kronecker_product(q,k)-s.kronecker_product(k,q) for q in S for k in K],
        *[s.kronecker_product(K[i],K[j])-s.kronecker_product(K[j],K[i]) for i,j in combinations(range(6),2)])
    equations=s.Matrix.hstack(*[cyclic(ambient[:,j],s.I) for j in range(75)])
    rank=equations.rank();assert rank==60
    E=[]
    for i in range(4):
        for j in range(4):
            T=s.zeros(4);T[i,j]=1;E.append(tensor(T))
    image=s.Matrix.hstack(*E);assert image.rank()==15
    assert sum((E[5*j] for j in range(4)),s.zeros(256,1))==s.zeros(256,1)
    for w in E:
        assert cyclic(w,s.I).applyfunc(s.expand)==s.zeros(256,1)
        F=s.Matrix(16,16,list(w));assert (F.T+F).applyfunc(s.expand)==s.zeros(16) and (ZI*F*ZI.T)[:10,:10].applyfunc(s.expand)==s.zeros(10)
    # All four-distinct and multiplicity211/22 spectra are excluded uniformly.
    z=s.symbols('z:4');F=s.Matrix(16,16,list(tensor(s.diag(*z))))
    blocks=[]
    for ij,kl in [((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))]:
        rows=[4*ij[0]+ij[1],4*ij[1]+ij[0]];cols=[4*kl[0]+kl[1],4*kl[1]+kl[0]]
        determinant=s.factor(F.extract(rows,cols).det());factor=s.simplify(determinant/((z[ij[0]]-z[ij[1]])*(z[kl[0]]-z[kl[1]])))
        assert factor!=0 and not factor.free_symbols
        blocks.append({'pairs':[ij,kl],'determinant':str(determinant)})
    matrices={
        'semisimple31':s.diag(0,0,0,1),
        'Jordan21_on_triple':s.Matrix([[0,1,0,0],[0,0,0,0],[0,0,0,0],[0,0,0,1]]),
        'Jordan3_on_triple':s.Matrix([[0,1,0,0],[0,0,1,0],[0,0,0,0],[0,0,0,1]]),
        'nilpotent4':s.Matrix([[0,1,0,0],[0,0,1,0],[0,0,0,1],[0,0,0,0]]),
        'nilpotent31':s.Matrix([[0,1,0,0],[0,0,1,0],[0,0,0,0],[0,0,0,0]]),
        'nilpotent22':s.Matrix([[0,1,0,0],[0,0,0,0],[0,0,0,1],[0,0,0,0]]),
        'nilpotent211':s.Matrix([[0,1,0,0],[0,0,0,0],[0,0,0,0],[0,0,0,0]])}
    expected=[6,10,12,12,10,8,6];records=[]
    for (name,T),r in zip(matrices.items(),expected):
        w=tensor(T);F=s.Matrix(16,16,list(w));assert F.rank()==r
        first=s.Matrix(4,64,list(w)).rank();assert first==(3 if name=='nilpotent211' else 4)
        records.append({'type':name,'matrix':T.tolist(),'flat_rank':r,'first_contraction_rank':first})
    # Actual six relations of the surviving representative.
    w=tensor(matrices['semisimple31']);F=s.Matrix(16,16,list(w));relations=[]
    for i,j in combinations(range(3),2):
        v=s.zeros(16,1);v[4*i+j]=1;v[4*j+i]=-1;relations.append(v)
    for i in range(3):
        v=s.zeros(16,1);v[12+i]=1;v[4*i+3]=-s.I;relations.append(v)
    R=s.Matrix.hstack(*relations);assert R.rank()==6 and R.row_join(F).rank()==6
    # Row-product Nakayama convention: x_i*x_j=q_ij*x_j*x_i.
    q=s.ones(4)
    for i in range(3):q[i,3]=-s.I;q[3,i]=s.I
    assert all(s.prod(q[j,i] for j in range(4))==s.I for i in range(4))
    report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched',
      'scope':'Scalar Nakayama +/-i with zero Sym2V tensor Sym2V block only',
      'ambient_dimension':75,'cyclic_equation_rank':rank,'endomorphism_image_dimension':15,
      'semisimple_complementary_block_determinants':blocks,'Jordan_cases':records,
      'surviving_relations':'a,b,c commute; d*x=i*x*d for x=a,b,c (negative sign by coefficient conjugation)',
      'automorphisms':'GL3 on span(a,b,c) times Gm on d; no shear',
      'limitations':['Nonzero symmetric-symmetric block, other scalar and non-scalar Nakayama strata, independent audit and novelty remain open.']}
    (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2,default=str)+'\n')
    print('PASS: full15-dimensional kernel, uniform semisimple blocks, all remaining Jordan types, unique quantum representative and Nakayama')
if __name__=='__main__':main()
