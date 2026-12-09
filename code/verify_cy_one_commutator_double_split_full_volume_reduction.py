"""Uniform eighth-volume reduction for every both-external four-cross candidate.

The non-eighth chart is rationalized by b=s^2*(tau-1). Three linear consequences
are certified with denominators that are units throughout this chart. Two
coefficient minors then force incompatible external equations. No AS assumption
or generic-only specialization is used.
"""
from pathlib import Path
from functools import lru_cache
import json,time
import sympy as s
from sympy.polys.matrices import DomainMatrix
from exact_localized_quotients import FastDomain
from exact_precancelled_fractions import enable
from verify_cy_one_commutator_double_split_full_zero_external import x,g,ss,tt,hh,kk,Q
rho,b,a=s.symbols('rho b a');yy=s.symbols('y0:9');pairs=[(i,j) for i in [0,2,3,4,5] for j in [0,2,3,4,5] if j>=i]

class PolynomialOps:
 def __init__(self,K,n):self.K=K;self.n=n;self.zero=(0,)*n
 def con(self,value):return {self.zero:self.K(value)} if value else {}
 def variable(self,i):return {tuple(int(j==i) for j in range(self.n)):self.K.one}
 def add(self,A,B):
  out=dict(A)
  for mon,c in B.items():
   v=out.get(mon,self.K.zero)+c
   if v:out[mon]=v
   else:out.pop(mon,None)
  return out
 def scale(self,A,c):return {mon:v*c for mon,v in A.items() if v*c}
 def mul(self,A,B):
  out={}
  for m,c in A.items():
   for n,d in B.items():
    key=tuple(i+j for i,j in zip(m,n));out[key]=out.get(key,self.K.zero)+c*d
  return {mon:c for mon,c in out.items() if c}
 def power(self,A,n):
  out=self.con(self.K.one)
  for _ in range(n):out=self.mul(out,A)
  return out

def parameters(K):
 G,B,R=[K.from_sympy(v) for v in [g,b,rho]];c=R*R-1;D=32*c*c*B*B-G*(8*G-1)
 Aa=-32*c*c*B**3/D;Hp=D+2*B*(R+1)**2*(8*G-1);Kp=D+2*B*(R-1)**2*(8*G-1)
 H=G*Hp/(8*D);k=G*Kp/(8*D)
 assert R*Aa+H-k==-R*B
 assert G*R+2*H*(1-R)**2-2*k*(1+R)**2==K.zero
 assert G*(8*G-1)==32*c*c*B*B*(Aa+B)/Aa
 unit=G*B*R*(R-1)*(R+1)*(8*G-1)*D*Hp*Kp;assert unit.d.is_constant()
 def isunit(poly):
  while not poly.is_constant():
   common=poly.gcd(unit.n)
   if common.is_constant():return False
   poly=poly//common
  return True
 return G,B,R,c,D,Aa,Hp,Kp,H,k,isunit

@lru_cache(None)
def scaled_schur():
 variables=[*yy,a,rho,hh,kk,g];subs={tt:rho*ss,**{x[j]:yy[j]/ss for j in range(9)}};answer=[]
 for i,j in pairs:
  expr=s.cancel(Q[i,j].subs(subs,simultaneous=True)*ss**2);poly=s.Poly(expr,ss)
  parity=(int(i in [0,5])+int(j in [0,5]))%2
  assert all(mon[0]%2==parity for mon,co in poly.terms() if co)
  expr=sum(co*a**((mon[0]-parity)//2) for mon,co in poly.terms() if co)
  answer.append(s.Poly(expr,*variables).terms())
 return answer

def build(K,par,three):
 G,B,R,c,D,Aa,Hp,Kp,H,k,isunit=par;ops=PolynomialOps(K,2 if three else 5)
 add,scale,con=ops.add,ops.scale,ops.con
 shift=(1-R*R)*(Aa+B)*k*(G+2*(1+R)**2*B)/(2*G)
 if three:
  Y={yy[6]:ops.variable(0),yy[7]:ops.variable(1)}
  Y[yy[8]]=scale(add(add(scale(Y[yy[7]],R),scale(Y[yy[6]],H)),con(shift)),1/(1+R))
  Y[yy[2]]=add(add(scale(Y[yy[6]],(H*(1-R)+k*(1+R))/(H*k)),scale(Y[yy[8]],-1/(H*k))),con(-R*Aa/H))
  Y[yy[4]]=add(add(scale(Y[yy[7]],(k*(1+R)-H*(1-R))/(k*R)),scale(Y[yy[8]],-H/k)),con(H*Aa))
 else:Y={yy[j]:ops.variable(i) for i,j in enumerate([2,4,6,7,8])}
 L=(1-R)/(k*(1+R));correction=(1-R)*(Aa+(H-k)/R)
 Y[yy[5]]=add(add(scale(add(Y[yy[7]],scale(Y[yy[6]],-H)),L),scale(Y[yy[8]],1/k)),con(correction))
 Y[yy[1]]=add(add(scale(add(add(Y[yy[5]],scale(Y[yy[2]],-H)),con(-Aa)),L),scale(Y[yy[6]],1/k)),con(correction/k))
 Y[yy[3]]=add(add(scale(add(add(Y[yy[4]],scale(Y[yy[5]],-H)),con(-H*R*Aa)),L),scale(Y[yy[7]],1/k)),con(H*correction/k))
 Y[yy[0]]=add(add(scale(add(Y[yy[3]],scale(Y[yy[1]],-H)),L),scale(Y[yy[5]],1/k)),con((1-R)*(H-k)/(R*k)))
 variables=[*yy,a,rho,hh,kk,g];values={a:Aa,rho:R,hh:H,kk:k,g:G};polys=[]
 for terms in scaled_schur():
  out={}
  for powers,co in terms:
   term=con(K.from_sympy(co))
   for var,n in zip(variables,powers):
    if not n:continue
    term=ops.mul(term,ops.power(Y[var],int(n))) if var in Y else scale(term,values[var]**int(n))
   out=add(out,term)
  assert all(isunit(v.d) for v in out.values());polys.append(out)
 targets=[add(add(add(Y[yy[2]],scale(Y[yy[6]],-(H*(1-R)+k*(1+R))/(H*k))),scale(Y[yy[8]],1/(H*k))),con(R*Aa/H)),
  add(add(add(Y[yy[4]],scale(Y[yy[7]],-(k*(1+R)-H*(1-R))/(k*R))),scale(Y[yy[8]],H/k)),con(-H*Aa)),
  add(add(add(scale(Y[yy[8]],1+R),scale(Y[yy[7]],-R)),scale(Y[yy[6]],-H)),con(-shift))]
 if three:assert all(not target for target in targets)
 return polys,targets

def main():
 root=Path(__file__).resolve().parents[1];start=time.monotonic();enable();K=FastDomain([g,b,rho]);par=parameters(K)
 G,B,R,c,D,Aa,Hp,Kp,H,k,isunit=par;polys,targets=build(K,par,False)
 monoms=sorted(set().union(*(p.keys() for p in polys+targets)))
 DM=DomainMatrix({i:{j:p[mon] for j,p in enumerate(polys+targets) if p.get(mon,K.zero)} for i,mon in enumerate(monoms)},(len(monoms),18),K)
 rr,piv=DM.rref();assert all(j<15 for j in piv);dd=rr.to_dod();coefficients=[]
 for at in range(3):
  co=[K.zero]*15
  for i,j in enumerate(piv):co[j]=dd.get(i,{}).get(15+at,K.zero)
  assert all(isunit(v.d) for v in co)
  assert (DM.extract(list(range(len(monoms))),list(range(15)))*DomainMatrix({i:{0:v} for i,v in enumerate(co) if v},(15,1),K)-DM.extract(list(range(len(monoms))),[15+at])).is_zero_matrix
  coefficients.append([str(K.to_sympy(v)) for v in co])
 print('UNIFORM THREE LINEAR CONSEQUENCES PASS',flush=True)
 reduced,_=build(K,par,True);monoms=[(0,0),(1,0),(0,1),(2,0),(1,1),(0,2)]
 M=DomainMatrix({i:{j:p[mon] for j,mon in enumerate(monoms) if p.get(mon,K.zero)} for i,p in enumerate(reduced)},(15,6),K)
 quad=M.extract(list(range(15)),[3,4,5]);assert len(quad.rref()[1])==1
 linear=2*c*B+G;quadratic=64*R*R*c*c*B*B+2*c*c*(8*G-1)*B-(R*R+1)*G*(8*G-1)
 assert quadratic==16*R*R*linear**2+(c*(8*G-1)-32*R*R*G)*linear+2*R*R*G
 factors=[K(2**38)*B**10*R**2*(8*G-1)*(R-1)**4*(R+1)**2*D**4/(G**6*Kp**6*Hp**2),
  K(2**36)*B**9*R**3*(8*G-1)**2*(R-1)**4*(R+1)**3*D**4/(G**5*Kp**6*Hp**2)]
 selected=[[0,1,5,6],[1,2,5,6]]
 for rows,factor,target in zip(selected,factors,[quadratic,linear]):
  assert isunit(factor.n) and isunit(factor.d)
  assert M.extract(rows,[0,1,2,5]).det()==factor*target
 print('TWO UNIFORM MINORS AND EXTERNAL CONTRADICTION PASS',flush=True)
 report={'status':'PASS','scope':'Every normalized both-external four-cross candidate with s*t*h*k!=0 has gamma=1/8.',
  'prior_reductions':'P gives p=s+t!=0.202 gives gamma!=0 and m=0 implies gamma1/8.194 excludes decomposable candidates at other gamma. Thus a counterexample has rho=t/s not0,+/-1 and gamma*(8gamma-1)!=0.',
  'rational_external_coordinates':{'b':'s^2*(tau-1)=-(s*t+h-k)/rho','c':'rho^2-1','D':'32*c^2*b^2-gamma*(8gamma-1)','a':'s^2=-32*c^2*b^3/D','H':'D+2*b*(rho+1)^2*(8gamma-1)','K':'D+2*b*(rho-1)^2*(8gamma-1)','h':'gamma*H/(8*D)','k':'gamma*K/(8*D)'},
  'unit_domain':'gamma*b*rho*(rho-1)*(rho+1)*(8gamma-1)*D*H*K!=0',
  'scaled_relations':'y_j=s*x_j. Replace t=rho*s and s^2=a; equation(i,j) is multiplied by s^(2-epsilon), epsilon=1 iff exactly one of i,j is0 or5.',
  'scaled_relation_order':pairs,'uniform_linear_consequences':{'equations':['y2=(h*(1-rho)+k*(1+rho))*y6/(h*k)-y8/(h*k)-rho*a/h','y4=(k*(1+rho)-h*(1-rho))*y7/(k*rho)-h*y8/k+h*a','(1+rho)*y8=rho*y7+h*y6+L0'],
   'L0':'(1-rho^2)*(a+b)*k*(gamma+2*(1+rho)^2*b)/(2*gamma)','membership_coefficients':coefficients,'all_denominators_are_units':True},
  'quadratic_coefficient_rank':1,'remaining_variables':['z=y6','q=y7'],'monomial_order':['1','z','q','z^2','z*q','q^2'],
  'minor_rows':selected,'minor_columns':[0,1,2,5],'minor_unit_factors':[str(K.to_sympy(v)) for v in factors],
  'forced_external_equations':{'M':'2*(rho^2-1)*b+gamma','N':'64*rho^2*(rho^2-1)^2*b^2+2*(rho^2-1)^2*(8gamma-1)*b-(rho^2+1)*gamma*(8gamma-1)'},
  'contradiction':'N=16*rho^2*M^2+((rho^2-1)*(8gamma-1)-32*rho^2*gamma)*M+2*rho^2*gamma; M=N=0 contradicts rho*gamma!=0.',
  'why_minors_are_necessary':'At every point the three quadratic coefficient columns span at most one dimension. If the q^2 column vanishes, each selected determinant is zero. Otherwise the constant column at a common zero is a linear combination of the z,q,q^2 columns, so both determinants vanish.',
  'complete_candidate_consequence':'Every both-external four-cross candidate is either the decomposable atlas194-200 or the nondecomposable two-parameter family203, by204.',
  'remaining_regular_classification':'The decomposable stratum is complete201. AS regularity of family203 is still open. Completed count remains21 regular families and5 isolated classes.',
  'elapsed_seconds':time.monotonic()-start,'limitations':['Independent audit, novelty search, AS regularity of family203 and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_double_split_full_volume_reduction_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: every both-external four-cross candidate has eighth volume; all candidate components now covered',flush=True)
if __name__=='__main__':main()
