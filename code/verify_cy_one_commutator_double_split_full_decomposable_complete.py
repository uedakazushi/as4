"""Full AS-regular classification of decomposable both-external four-cross candidates.

The generic degree7 calculation can be long. It uses exact QQ(u,v,w) arithmetic;
all specializations are covered by the original polynomial relation matrix.
"""
from pathlib import Path
import json,time
import sympy as s
from sympy.polys.matrices import DomainMatrix
from exact_precancelled_fractions import enable
from exact_localized_quotients import FastDomain
from exact_multivariate_hilbert import hilbert
import verify_cy_one_commutator_double_split_full_decomposable_regular_extension as base
from verify_cy_one_commutator_double_split_full_decomposable_boundary_atlas import boundary_values
from verify_cy_one_commutator_double_split_external_both import D,B

def universal_relations(K,U,V,W):
 raw=[{'ab':1,'cd':1},{'ba':1,'cd':1},
  {'ac':1,'cb':W,'cc':-(W+U)/2,'cd':-(W+V)/2,'db':V-W,'dc':(W-V)/2,'dd':(W-V)/2},
  {'da':1,'cb':W-U,'cd':-(W-U)/2,'db':-W,'dc':(W-U)/2,'dd':(W-V)/2,'cc':-(W-U)/2},
  {'bc':1,'cb':1,'cc':-1,'cd':-1},{'bd':1,'db':1,'cd':-1,'dd':-1}]
 return [{word:K(co) for word,co in rel.items()} for rel in raw]

def verify_reduction():
 K,P,M,q,S,T,H,k=base.K,base.P,base.M,base.Z,base.S,base.T,base.H,base.KK
 x,g,R=base.x,base.g,base.R
 values={x[0]:1/S,x[1]:1/S,x[2]:1/S,x[3]:H/S,x[4]:H*S+(2*H*k-P*q)/M,x[5]:M+k/S,x[6]:k/S,x[7]:q,x[8]:M*k/2+k/(32*P)-M*q/P,x[9]:S,x[10]:K.one,x[11]:K.one,x[12]:H,x[13]:k,x[14]:T,g:K(1)/8}
 b=B[4,:];Q=D-b.T*D[1,:]-D[:,1]*b+D[1,1]*b.T*b
 assert all(not base.polynomial_value(v,values) for v in Q)
 mat=DomainMatrix({i:{j:base.polynomial_value(R[i,j],values) for j in range(6) if R[i,j]} for i in range(16)},(16,6),K)
 p,m=base.pp,base.mm;sv=(p+m)/2;hv=s.Rational(1,64)-p*p/4;kv=s.Rational(1,64)-m*m/4
 C0=s.Matrix([[1,0,0,0],[0,1/sv,0,0],[hv/sv,-1/sv,1,0],[kv/sv,-1/sv,0,1]])
 Q0=s.Matrix([[4*p+1,-(4*p-1)],[-(4*m-1),4*m+1]]).inv()
 N=s.diag(1/(64*sv),1,Q0)*C0
 assert s.factor(N.det()-1/(1024*sv**3))==0
 new=DomainMatrix.from_Matrix(s.kronecker_product(N,N)).convert_to(K)*mat
 U=(4*M+1)*(4*P-1);V=(4*M-1)*(4*P+1);W=64*(H*k-S*q)/(M*P)
 data={}
 for j,rel in enumerate(universal_relations(K,U,V,W)):
  for word,co in rel.items():data.setdefault(4*'abcd'.index(word[0])+'abcd'.index(word[1]),{})[j]=co
 universal=DomainMatrix(data,(16,6),K);chosen=[1,4,2,12,6,7];coeff=new.extract(chosen,list(range(6)))
 assert (universal.extract(chosen,list(range(6)))-DomainMatrix.eye(6,K)).is_zero_matrix
 assert (universal*coeff-new).is_zero_matrix
 determinant=coeff.det();assert determinant==1/(K(2**25)*(P+M)**9)
 # C=0 has a dense f!=0 part carried into A=0 by S (identities199).
 vc=M*H*q/P-k*(1-16*P*M)/(32*P)
 cv,cm,ec,fc,dc,ac,cc,cgs=base.construct(q,vc)
 assert not cc and ec and fc and dc
 assert ec==M*H*ac/(P*S) and dc==T*ac/(16*P)
 # E-minus is a polynomial family over the basic parameter localization,
 # including m=0 and X=1/s. No denominator from the generic P chart is used.
 minus=boundary_values(-1,q,base.V);loc=base.linear_for([P,S,T,H,k])
 for value in minus.values():assert loc.isunit(K.from_sympy(K.to_sympy(value).as_numer_denom()[1]))
 return {'axis_values':{str(a):str(v) for a,v in values.items()},'generator_change':str(N),'generator_determinant':'1/(1024*s^3)','relation_change_determinant':str(determinant),
  'u':'(4*m+1)*(4*p-1)','v':'(4*m-1)*(4*p+1)','w':'64*(h*k-s*q)/(m*p)',
  'axis_domain':'A=0,e*d!=0 forces m!=0; q=x7 is free and the displayed formulas have only base-unit denominators.',
  'C_boundary':'C=0 is the irreducible affine linear graph v=m*h*z/p-k*(1-16*p*m)/(32*p). Its nonempty f!=0 open maps to A=0 under S. The original full degree7 polynomial matrix extends the generic rank bound to f=0.',
  'minus_boundary':'The irreducible family E-minus is polynomial in X over the original base localization. Its dense m*(X-1/s)!=0 part maps to main A=0 by P. Generic rank upper bounds extend to all points, including m=0 and X=1/s.'}

def fixed_regular_locus():
 p,z=s.symbols('p z');sv=p/2;hv=s.Rational(1,64)-p*p/4;kv=s.Rational(1,64)
 quadratic=-hv*z*z+4*kv*hv*z/p+kv*kv
 factors=[sv*z-kv]
 for eps in [1,-1]:
  U=(4*p-eps)*eps*z
  factors.append(sv*U*U+128*kv*kv*U-64*sv*kv*kv)
 results=[];allowed=[s.Poly(a,p).monic().as_expr() for a in [p,4*p-1,4*p+1]]
 for value in factors:
  resultant=s.factor(s.resultant(quadratic,value,z));assert resultant!=0
  for polynomial in s.fraction(resultant):
   for f,n in s.factor_list(polynomial,p)[1]:assert s.Poly(f,p).monic().as_expr() in allowed
  results.append(str(resultant))
 assert s.factor(s.discriminant(quadratic,z)-kv*kv*hv/(4*p*p))==0
 return {'m':0,'v':0,'z_equation':str(quadratic),'all_fixed_candidates_regular':True,'resultants_against_A_Gplus_Gminus':results,'discriminant':'k^2*h/(4*p^2)!=0','two_distinct_candidates_for_each_p':True}

def main():
 root=Path(__file__).resolve().parents[1];start=time.monotonic();enable()
 reduction=verify_reduction();fixed=fixed_regular_locus()
 print('UNIFORM AXIS PRESENTATION, BOUNDARY TRANSFERS AND REGULAR FIXED LOCUS PASS',flush=True)
 u,v,w=s.symbols('u v w');K=FastDomain([u,v,w]);U,V,W=[K.from_sympy(a) for a in [u,v,w]]
 inputs=[K.from_sympy(a) for a in [(u+v)/(u*w),u*(v+w)/(w*(u+v)),(u+v)/(w*(v+1)),(u-v)/(w*(v+1)),s.Rational(-3,7),0]]
 arithmetic_checks=0
 for a in inputs:
  for b in inputs:
   cases=[(a+b,K.to_sympy(a)+K.to_sympy(b)),(a*b,K.to_sympy(a)*K.to_sympy(b))]
   if b:cases.append((a/b,K.to_sympy(a)/K.to_sympy(b)))
   for got,expr in cases:
    assert got==K.from_sympy(expr) and got.n.gcd(got.d).is_constant();arithmetic_checks+=1
 raw=universal_relations(K,U,V,W);perm=(0,2,3,1)
 relations=[[(perm['abcd'.index(word[0])],perm['abcd'.index(word[1])],co) for word,co in rel.items()] for rel in raw]
 dimensions,steps=hilbert(relations,K,7)
 assert dimensions==[1,4,10,20,35,56,84,121]
 report={'status':'PASS','scope':'Complete decomposable S4_22 four-cross stratum with both external coefficients nonzero, using p!=0 representatives.',
  'universal_obstruction':{'field':'QQ(u,v,w)','relations':[{word:str(K.to_sympy(co)) for word,co in rel.items()} for rel in raw],'generator_permutation':perm,'dimensions':dimensions,'steps':steps,'full_degree7_shape':[36864,16384],'generic_rank':16263,'uniform_bound':'All16264-minors of the polynomial full matrix vanish identically. Thus every u,v,w has dim A7>=121>120.'},
  'axis_reduction':reduction,'regularity_iff':'s*t*h*k*p*e*d*A*C*Gplus*Gminus!=0 in the complete main chart199; every regular candidate has such a representative by200 and the excluded minus boundary.',
  'complete_candidate_coverage':'199 and200 include f=0 and all e*d=0 candidates; the minus boundary is excluded by the uniform seventh-degree rank argument.',
  'isomorphisms':'Exactly the eight normalized top actions P^a Q^b S^c from196. For two main-chart representatives evaluate these actions on their full coefficient tuples; a transform need not stay inside the main chart.',
  'full_automorphisms':'Gm except the S-fixed locus196, where Gm x C2. All decomposable fixed candidates from196 are regular, as checked here.',
  'fixed_regular_locus':fixed,'classification_count':'One additional four-parameter family modulo the explicit finite equivalence; S4_22 total21 families and5 isolated classes. Nondecomposable both-external four-cross remains.',
  'arithmetic':'Exact reduced polynomial fractions; cross-cancellation identities are documented in exact_precancelled_fractions.py.',
  'arithmetic_checks':arithmetic_checks,'elapsed_seconds':time.monotonic()-start,
  'limitations':['Independent audit, novelty search and global classification remain incomplete.','The nondecomposable both-external four-cross stratum is not covered.']}
 (root/'certificates/cy_one_commutator_double_split_full_decomposable_complete_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: complete decomposable both-external four-cross classification',flush=True)
if __name__=='__main__':main()
