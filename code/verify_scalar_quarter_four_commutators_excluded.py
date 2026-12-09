"""Exclude scalar +/-i with four actual commutators; general cubic syzygy first."""
from pathlib import Path
from itertools import combinations,product
import sympy as s,json
from verify_scalar_large_commutators import S,K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_four_commutators_excluded'

def main():
    x=s.Matrix(Y);qcoef=s.symbols('q:20');ocoef=s.symbols('o:12')
    Q=[sum((qcoef[10*j+k]*s.Matrix(4,4,list(S[k])) for k in range(10)),s.zeros(4)) for j in range(2)]
    O=[sum((ocoef[6*j+k]*s.Matrix(4,4,list(K[k])) for k in range(6)),s.zeros(4)) for j in range(2)]
    q=[(x.T*A*x)[0] for A in Q]
    # Contract three equal arguments in the two possible positions. KK contributes zero.
    avec=q[1]*Q[0]*x-q[0]*Q[1]*x;ovec=q[0]*O[0]*x+q[1]*O[1]*x
    F=avec-ovec;G=-avec-ovec
    syzygy=q[0]*(O[0]-s.I*Q[1])*x+q[1]*(O[1]+s.I*Q[0])*x
    assert (G-s.I*F+(1-s.I)*syzygy).applyfunc(s.expand)==s.zeros(4,1)
    # Derive these contraction formulas directly from the four-tensor.
    flat=Q[0].reshape(16,1)*Q[1].reshape(1,16)-Q[1].reshape(16,1)*Q[0].reshape(1,16)
    for j in range(2):flat+=Q[j].reshape(16,1)*O[j].reshape(1,16)-O[j].reshape(16,1)*Q[j].reshape(1,16)
    FF=s.Matrix([sum(flat[4*i+j,4*k+l]*x[j]*x[k]*x[l] for j,k,l in product(range(4),repeat=3)) for i in range(4)])
    GG=s.Matrix([sum(flat[4*j+k,4*l+i]*x[j]*x[k]*x[l] for j,k,l in product(range(4),repeat=3)) for i in range(4)])
    assert (FF-F).applyfunc(s.expand)==s.zeros(4,1) and (GG-G).applyfunc(s.expand)==s.zeros(4,1)
    a,b,c,d=Y;reports=[]
    C=[s.kronecker_product(K[i],K[j])-s.kronecker_product(K[j],K[i]) for i,j in combinations(range(6),2)]
    for name,polys,expected in [('factor_inside',[a*a,a*b],2),('factor_outside',[a*b,a*c],4)]:
        U=list(map(tensor_quad,polys));constant=s.kronecker_product(U[0],U[1])-s.kronecker_product(U[1],U[0])
        mixed=[s.kronecker_product(q,k)-s.kronecker_product(k,q) for q in U for k in K];basis=s.Matrix.hstack(*(mixed+C))
        M=s.Matrix.hstack(*[cyclic(basis[:,j],s.I) for j in range(27)]);rhs=-cyclic(constant,s.I)
        sol,params=M.gauss_jordan_solve(rhs);assert len(params)==0 and M.rank()==27
        w=(constant+basis*sol).applyfunc(s.expand);assert cyclic(w,s.I).applyfunc(s.expand)==s.zeros(256,1)
        flat=s.Matrix(16,16,list(w));assert flat.rank()==expected
        reports.append({'case':name,'quadrics':list(map(str,polys)),'linear_rank':27,'unique_solution':list(map(str,sol)),'flattening_rank':expected})
    report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched',
      'scope':'Scalar Nakayama +/-i with actual commutator dimension4 excluded; with previous >=5 exclusion, all c>=4 excluded.',
      'universal_contraction_syzygy':'q0*(O0-i*Q1)*x + q1*(O1+i*Q0)*x = 0',
      'common_factor_cases':reports,
      'limitations':['The common-factor necessity uses the written coprime divisibility argument, not enumeration of sampled pencils.','c<=3 with nonzero SS, other global strata and independent audit remain open.']}
    (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: universal cubic syzygy, both exhaustive common-factor orbits, unique flattening ranks2/4')
if __name__=='__main__':main()
