"""Exclude the entire gamma-zero decomposable diagonal chart via an irreducible rank-one variety."""
from pathlib import Path
from itertools import combinations
import json
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_cy_one_commutator_double_split_diagonal_nonisotropic import x,g,ss,tt,kk,Q,R
from verify_cy_one_commutator_two_squares_finite_regular import BezoutLinear
from verify_cy_one_commutator_segre_split_isotropic import symbolic_relation_rank

def main():
 root=Path(__file__).resolve().parents[1]
 aa,bb,cc,dd,ee,ff,gg,hh,nn=s.symbols('aa bb cc dd ee ff gg hh nn');vs=[aa,bb,cc,dd,ee,ff,gg,hh,nn]
 shifted={g:0,tt:-ss,kk:-ss**2,x[0]:aa+1/ss,x[1]:bb,x[2]:dd,x[3]:cc,x[4]:ff,x[5]:ss+ee,x[6]:gg,x[7]:hh,x[8]:nn-ss**3}
 pols=list(Q.subs({g:0,tt:-ss,kk:-ss**2}).subs(shifted).applyfunc(s.expand))
 M=s.Matrix([[aa,bb,dd],[cc,ee,gg],[ff,hh,nn]])
 minors=[M[list(ii),list(jj)].det() for ii in combinations(range(3),2) for jj in combinations(range(3),2)]
 delta=ee**2+dd*ff-bb*hh-cc*gg-s.Rational(1,16);gens=minors+[delta]
 # Equality of polynomial generator spans over QQ[s,s^-1], not merely over its fraction field.
 monoms=sorted(set().union(*(set(s.Poly(v,*vs).monoms()) for v in pols+gens)))
 def coefficients(items):
  return s.Matrix([[s.Poly(v,*vs).coeff_monomial(m) for m in monoms] for v in items])
 K0=s.QQ.frac_field(ss);linear=BezoutLinear(K0,[ss]);CQ=DomainMatrix.from_Matrix(coefficients(pols)).convert_to(K0);CG=DomainMatrix.from_Matrix(coefficients(gens)).convert_to(K0)
 NQ,_,repq=linear.quotient(CQ);NG,_,repg=linear.quotient(CG)
 assert (CG*NQ).is_zero_matrix and (CQ*NG).is_zero_matrix
 u=s.symbols('u:3');v=s.symbols('v:3');uv=s.Matrix(u)*s.Matrix(1,3,v)
 mapping=dict(zip([aa,bb,dd,cc,ee,gg,ff,hh,nn],list(uv)))
 assert s.expand((delta+s.Rational(1,16)).subs(mapping,simultaneous=True)-(u[0]*u[2]-u[1]**2)*(v[0]*v[2]-v[1]**2))==0
 # The hypersurface is primitive linear in u2, proving geometric irreducibility by Gauss.
 acoef=u[0]*(v[0]*v[2]-v[1]**2);bcoef=-u[1]**2*(v[0]*v[2]-v[1]**2)-s.Rational(1,16)
 assert s.gcd(acoef,bcoef)==1
 d=s.symbols('d')
 D0=d+bb**2/aa;F0=1/(16*d)+cc**2/aa
 dense={**{xx:0 for xx in x},x[9]:ss,x[10]:1,x[13]:-ss**2,x[14]:-ss,g:0,
 x[0]:aa+1/ss,x[1]:bb,x[2]:D0,x[3]:cc,x[4]:F0,x[5]:ss+bb*cc/aa,x[6]:D0*cc/aa,x[7]:bb*F0/aa,x[8]:D0*F0/aa-ss**3}
 assert Q.subs({tt:-ss,kk:-ss**2,g:0}).subs(dense).applyfunc(s.cancel)==s.zeros(6)
 rp=R.subs(dense).applyfunc(s.cancel);growth=symbolic_relation_rank(rp,3,[ss,aa,bb,cc,d]);assert growth['generic_rank']==42
 report={'status':'PASS','scope':'S4_22 diagonal crossed b=s[ab]+[ac]-s^2[bd]-s[cd], s!=0, gamma=0.',
 'shifted_matrix':str(M),'rank_one_minors':list(map(str,minors)),'extra_equation':str(delta),
 'exact_generator_span_equivalence':{'coefficient_ring':'QQ[s,s^-1]','Schur_pivots':repq,'rank_one_pivots':repg,'both_inclusions':True},
 'irreducibility':'Rank-one M=uv^T; (u0*u2-u1^2)*(v0*v2-v1^2)=1/16 is primitive linear in u2 with coprime coefficients. Its surjective image is irreducible.',
 'dense_chart':{str(k):str(v) for k,v in dense.items()},'dense_units':'s, a, d; a=M00 and d=D-B^2/a.',
 'generic_relation_rank':growth,'all_specializations':'Every degree-three relation matrix on the entire irreducible variety has rank at most42. Thus dim A3>=22 everywhere, including M00=0.',
 'gamma_zero_complete':'Together with180, all gamma-zero diagonal support is classified: only the one-parameter nondecomposable family survives.',
 'limitations':['The gamma-nonzero diagonal support and supports of sizes three and four remain.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_double_split_diagonal_decomposable_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: entire gamma-zero decomposable diagonal chart excluded; exact rank-one variety, irreducibility, uniform A3>=22',flush=True)
if __name__=='__main__':main()
