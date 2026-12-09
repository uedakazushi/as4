"""Uniform exclusion of both G divisors in the extended decomposable family."""
from pathlib import Path
import json,time
import sympy as s
from sympy.polys.matrices import DomainMatrix
from exact_multivariate_hilbert import Fraction,hilbert
from verify_cy_one_commutator_double_split_full_decomposable_regular_extension import (K,P,M,Z,V,S,T,H,KK,x,g,construct,polynomial_value,scale,linear_for)
from verify_cy_one_commutator_double_split_full_zero_external import F,chart,ss,tt,hh,kk

def main():
 root=Path(__file__).resolve().parents[1];start=time.monotonic()
 # A genuine opposite-algebra comparison; it is not an isomorphism identification.
 full=F.subs(chart);N=s.diag(-1,-1,1,1);NN=s.kronecker_product(N,N);flip=s.zeros(16)
 for i in range(4):
  for j in range(4):flip[4*i+j,4*j+i]=1
 action={a:-a for a in x[:9]};action.update({ss:-ss,tt:-tt,hh:hh,kk:kk,g:g})
 assert (NN*flip*full*flip*NN.T-full.subs(action,simultaneous=True)).applyfunc(s.expand)==s.zeros(16)
 def negate(value):
  def neg(poly):return K.ctx.from_dict({mon:coef*((-1)**sum(mon)) for mon,coef in poly.to_dict().items()})
  return Fraction(K,neg(value.n),neg(value.d))
 original,_,oe,of,od,oa,oc,ogs=construct()
 assert all(negate(original[a])==-original[a] for a in x[:9])
 assert negate(oe)==-oe and negate(od)==od and negate(oa)==oa and negate(oc)==oc
 assert negate(ogs[0])==-ogs[1] and negate(ogs[1])==-ogs[0]
 print('UNIVERSAL OPPOSITE ACTION AND G EXCHANGE PASS',flush=True)
 # G+=0 is an affine line over every admissible p,m: u=Uplus.
 u=Z;Bplus=4*M+1
 v=(S*u*u+128*KK*KK*u-64*T*Bplus*Bplus*KK*KK)/(16*T*Bplus*Bplus)
 z=(u-64*v)/((4*P-1)*Bplus)
 values,mat,e,f,d,a,c,gs=construct(z,v)
 assert not gs[0] and (4*P-1)*Bplus*z+64*v==u
 assert e and d
 W=s.zeros(6,16)
 for row,(aa,bb) in enumerate([(0,2),(0,3),(1,2),(1,3),(0,1)]):W[row,4*aa+bb]=W[row,4*bb+aa]=1
 W[5,2]=1;W[5,8]=-1;WD=DomainMatrix.from_Matrix(W).convert_to(K)
 FD=DomainMatrix({i:{j:polynomial_value(F[i,j],values)*scale[i//4]*scale[i%4]*scale[j//4]*scale[j%4] for j in range(16) if F[i,j]} for i in range(16)},(16,16),K)
 alt=FD*WD.transpose()
 assert (WD*mat).det()==K(-2**34) and (WD*alt).det()==K(-2**64)
 # Since F=R H R^T, these columns span precisely the original relation space.
 coefficients=(WD*mat).inv()*WD*alt
 assert (mat*coefficients-alt).is_zero_matrix and coefficients.det()
 linear=linear_for([P,S,T,H,KK,e,d]);raw=alt.to_dod()
 for row in raw.values():
  for value in row.values():
   assert linear.isunit(K.from_sympy(K.to_sympy(value).as_numer_denom()[1]))
   assert all(mon[3]==0 for poly in [value.n,value.d] for mon in poly.to_dict())
 print('G+ PARAMETRIZATION, LINEAR RELATION BASIS AND BASE DENOMINATORS PASS',flush=True)
 relations=[[(i//4,i%4,raw.get(i,{}).get(j,K.zero)) for i in range(16) if raw.get(i,{}).get(j,K.zero)] for j in range(6)]
 dimensions,steps=hilbert(relations,K,4)
 assert dimensions==[1,4,10,20,37]
 report={'status':'PASS','scope':'Both Gplus=0 and Gminus=0 divisors in the extended e*d!=0 decomposable four-cross family197.',
 'coefficient_field':'QQ(p,m,u); the unused fourth native polynomial variable has been checked absent from every input coefficient.',
 'parametrization_Gplus':{'u':'Uplus','v':'(s*u^2+128*k^2*u-64*t*(4*m+1)^2*k^2)/(16*t*(4*m+1)^2)','z':'(u-64*v)/((4*p-1)*(4*m+1))','base_domain':'s*t*h*k*p*e*d!=0'},
 'coverage':'The Gplus equation is linear in v when u=Uplus; all divisors used to solve it are original nonzero base factors. Thus all points of this Gplus divisor are covered.',
 'relation_basis':'Ralt=Ftilde*W^T; det(W*Rtilde)=-2^34, det(W*Ralt)=-2^64; the exact basis-change identity is checked.',
 'dimensions':dimensions,'steps':steps,'generic_full_degree4_rank':256-37,
 'uniform_exclusion':'Clear only base-unit denominators in the original full degree4 relation matrix. Every220x220 minor vanishes identically because its generic rank is219. Thus every allowed specialization has dim A4>=37>35.',
 'opposite_action':{'generator_normalization':'diag(-1,-1,1,1) after reversing products','parameters':'(p,m,z,v)->(-p,-m,-z,-v)','top_identity_checked':True,'Gplus':'-Gminus','Gminus':'-Gplus','e':'-e','d':'d','A':'A','C':'C','warning':'This is only an opposite-algebra/Hilbert comparison, not an ordinary isomorphism identification.'},
 'consequence':'AS regularity in the displayed extended family requires Gplus*Gminus!=0; together with197, only the A and C zero divisors remain for regularity inside its e*d chart.',
 'elapsed_seconds':time.monotonic()-start,
 'limitations':['The A and C zero divisors and remaining candidate boundary components are not classified here.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_double_split_full_decomposable_g_exclusion_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: both G boundaries uniformly excluded by dim A4>=37',flush=True)
if __name__=='__main__':main()
