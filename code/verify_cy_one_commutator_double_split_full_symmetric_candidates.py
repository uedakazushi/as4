"""Complete symmetric-external nondecomposable candidate atlas and an anticommuting quadratic.

AS regularity is not claimed. Isomorphism/automorphism conclusions are conditional
on the candidate algebras being AS regular, by the full top-orbit result196.
"""
from pathlib import Path
import json,time
import sympy as s
from sympy.polys.rings import ring,PolyElement
from sympy.polys import groebnertools
from sympy.polys.matrices import DomainMatrix
from verify_cy_one_commutator_double_split_full_zero_external import x,g,ss,tt,hh,kk,Q,R,F
r,W=s.symbols('r W');w=s.I*W

def normal():
 return {x[0]:8*(w-s.I),x[1]:8*w/r,x[2]:8*(w+s.I*r)/r**2,x[3]:r*(w-2*s.I)/8,x[4]:r*r*(w-s.I*(r+2))/512,x[5]:(w-s.I)/8,x[6]:w/(8*r),x[7]:r*(w-2*s.I)/512,x[8]:(w-s.I)/512,x[9]:-s.I*(r-1)/8,x[10]:1,x[11]:1,x[12]:r*r/64,x[13]:s.Rational(1,64),x[14]:-s.I*(r-1)/8,g:s.Rational(1,8)}

def symmetric_rows(p):
 values={ss:p/2,tt:p/2,kk:s.Rational(1,64),g:s.Rational(1,8),x[0]:4096*x[8],x[1]:64*x[6],x[3]:64*x[7],x[5]:64*x[8]}
 return sorted({s.expand(v.subs(values,simultaneous=True)) for v in Q},key=str)

def candidate_audit():
 p,Y=s.symbols('p Y');vs=[x[i] for i in [2,4,6,7,8]];delta=hh+p*p/4-s.Rational(1,64)
 PR,*gens=ring([Y,*vs,hh],s.QQ.frac_field(p),'grevlex');polys=[PR.from_expr(v) for v in symmetric_rows(p)+[Y*delta-1] if v]
 leading=set();oldmonic=PolyElement.monic;oldrem=PolyElement.rem
 def monic(f):
  if f.ring==PR and f:leading.add(f.LC)
  return oldmonic(f)
 def rem(f,divisors):
  divisors=list(divisors)
  if f.ring==PR:
   for d in divisors:
    if d:leading.add(d.LC)
  return oldrem(f,divisors)
 try:
  PolyElement.monic=monic;PolyElement.rem=rem
  GB=groebnertools.groebner(polys,PR,method='buchberger')
 finally:PolyElement.monic=oldmonic;PolyElement.rem=oldrem
 assert all(not f.rem(GB) for f in polys)
 factors=set()
 for co in leading:
  for part in s.fraction(PR.domain.to_sympy(co)):
   for f,n in s.factor_list(part,p)[1]:factors.add(s.Poly(f,p).monic().as_expr())
 assert factors=={p,p*p+s.Rational(1,16)}
 exterior=(64*hh+16*p*p-1)**2+64*p*p
 q7=(1+4*s.I*p)*x[8]+(4*p-s.I)/512
 q6=s.cancel((p-64*q7+128*x[8])/(16*p*p+1),extension=s.I)
 q2=s.cancel((512*p**3-65536*p*p*x[8]+160*p-8192*q7+12288*x[8])/(16*p*p+1)**2,extension=s.I)
 hplus=(1+4*s.I*p)**2/64
 q4=s.cancel((128*hplus*p+16*p**3-2048*p*p*x[8]+p+256*q7-128*x[8])/128,extension=s.I)
 assert not PR.from_expr(s.expand(exterior)).rem(GB)
 # Over QQ(i,p), isolate the positive sign and prove the four unique coefficients.
 GP=s.groebner(symmetric_rows(p)+[hh-hplus],*vs,hh,domain=s.QQ_I.frac_field(p),order='grevlex')
 assert all(GP.reduce(z)[1]==0 for z in [x[7]-q7,x[6]-q6,x[2]-q2,x[4]-q4])
 # The corresponding four equations also follow from the audited eight-basis
 # directly after h=hplus, so no further generic pivot is needed.
 Gexpressions=[f.as_expr() for f in GB]
 selected={}
 for j in [7,6,2,4]:
  for f in Gexpressions:
   substituted=s.cancel(f.subs({hh:hplus,Y:1/(hplus+p*p/4-s.Rational(1,64))}))
   if j in [6,2,4]:substituted=s.cancel(substituted.subs(x[7],q7))
   if substituted.has(x[j]) and s.Poly(substituted,*vs).total_degree()==1 and not any(substituted.has(x[k]) for k in [2,4,6,7] if k!=j):
    coefficient=s.factor(s.diff(substituted,x[j]),extension=s.I)
    if coefficient:
     solved=s.cancel(x[j]-substituted/coefficient,extension=s.I)
     expected={7:q7,6:q6,2:q2,4:q4}[j]
     if s.cancel(solved-expected,extension=s.I)==0:selected[j]=str(coefficient);break
 assert len(selected)==4
 special=[]
 for pp in [s.I/4,-s.I/4]:
  dd=hh+pp*pp/4-s.Rational(1,64)
  GS=s.groebner(symmetric_rows(pp)+[Y*hh*dd-1],Y,*vs,hh,domain=s.QQ_I,order='grevlex')
  expected=[hh-s.Rational(1,16),x[7]-2*x[8]-pp/64,x[6]-32*x[8]+pp/4,x[2]-1024*x[8]+24*pp,x[4]-4*x[8]-3*pp/32,Y-512]
  assert all(GS.reduce(z)[1]==0 for z in expected)
  special.append({'p':str(pp),'basis':list(map(str,GS))})
 return {'ring':'QQ[p,p^-1,(16*p^2+1)^-1][Y,x2,x4,x6,x7,x8,h]','order':'grevlex','saturation':'Y*(h+p^2/4-1/64)-1',
  'basis':[str(f.as_expr()) for f in GB],'all_divided_leading_coefficients':sorted(str(PR.domain.to_sympy(a)) for a in leading),
  'audited_unit_factors':list(map(str,sorted(factors,key=str))),'external_equation':str(exterior),'positive_sign_solutions':{str(x[j]):str(a) for j,a in [(7,q7),(6,q6),(2,q2),(4,q4)]},
  'four_linear_coefficients_in_audited_basis':selected,'special_p':special}

def verify_quadratic(mat):
 K=s.QQ_I.frac_field(r,W);A=DomainMatrix.from_Matrix(mat).convert_to(K);AA=A.to_dod();data={}
 for j in range(6):
  for a in range(4):
   for side in [0,1]:
    col=8*j+2*a+side
    for n in range(16):
     val=AA.get(n,{}).get(j,K.zero)
     if val:data.setdefault(16*a+n if side==0 else 4*n+a,{})[col]=val
 q={2:K(64),3:K.from_sympy(64/r),6:K.from_sympy(r),7:K.one}
 for a in range(4):
  for n,val in q.items():
   for pos in [16*a+n,4*n+a]:data.setdefault(pos,{})[48+a]=data.get(pos,{}).get(48+a,K.zero)+val
 D=DomainMatrix(data,(64,52),K);rr,piv=D.rref();assert all(v<48 for v in piv);dd=rr.to_dod();coeffs=[]
 for a in range(4):
  vec=[K.zero]*48
  for i,j in enumerate(piv):vec[j]=dd.get(i,{}).get(48+a,K.zero)
  assert (D.extract(list(range(64)),list(range(48)))*DomainMatrix({i:{0:v} for i,v in enumerate(vec) if v},(48,1),K)-D.extract(list(range(64)),[48+a])).is_zero_matrix
  for v in vec:
   for f,n in s.factor_list(s.denom(s.cancel(K.to_sympy(v))),extension=s.I)[1]:assert s.Poly(f,r,W).monic().as_expr()==r
  coeffs.append([str(K.to_sympy(v)) for v in vec])
 # A uniform relation-basis coordinate system, independent of W.
 B=s.zeros(6,16)
 for j,(a,b) in enumerate([(0,2),(0,3),(1,2),(1,3),(0,1)]):B[j,4*a+b]=B[j,4*b+a]=1
 B[5,2]=1;B[5,8]=-1
 BM=DomainMatrix.from_Matrix(B).convert_to(K);det=(BM*A).det();assert det and not K.to_sympy(det).free_symbols
 u=s.Matrix([64/r,1,0,0]);v=s.Matrix([0,0,r,1]);symmetric=s.kronecker_product(u,v)+s.kronecker_product(v,u)
 rhs=DomainMatrix.from_Matrix(symmetric).convert_to(K);coordinates=(BM*A).inv()*BM*rhs
 assert (A*coordinates-rhs).is_zero_matrix
 return {'q':'(64*a/r+b)*(r*c+d)','anticommutation':'q*a+a*q=q*b+b*q=q*c+c*q=q*d+d*q=0',
  'degree3_relation_coefficients':coeffs,'column_order':'8*j+2*a+side; side0=a*rel_j, side1=rel_j*a','only_coefficient_denominator_factor':'r',
  'symmetric_factor_relation':'u*v+v*u=0, u=64*a/r+b, v=r*c+d','uniform_relation_minor':str(K.to_sympy(det)),
  'nonzero_q':'If q were zero, the symmetric factor relation would imply the nonzero decomposable commutator u wedge v lies in the actual commutator line. That line is nondecomposable since s*t+h-k=(r-1)/32!=0.'}

def main():
 root=Path(__file__).resolve().parents[1];start=time.monotonic();audit=candidate_audit();values=normal()
 normalized={**{x[j]:values[x[j]] for j in range(9)},ss:values[x[9]],tt:values[x[14]],hh:values[x[12]],kk:values[x[13]],g:values[g]}
 assert Q.subs(normalized,simultaneous=True).applyfunc(lambda a:s.cancel(a,extension=s.I))==s.zeros(6)
 assert s.expand(values[x[9]]*values[x[14]]+values[x[12]]-values[x[13]])==(r-1)/32
 mat=R.subs(values,simultaneous=True).applyfunc(lambda a:s.cancel(a,extension=s.I));quadratic=verify_quadratic(mat)
 # The S action preserves r and sends W to2-W on every coefficient.
 h=values[x[12]];xx=[values[x[j]] for j in range(9)]
 image=[-xx[0],-xx[3]/h,-xx[4]/h**2,-h*xx[1],-h*h*xx[2],-xx[5],-xx[7]/h,-h*xx[6],-xx[8]]
 assert all(s.cancel(a-b.subs(W,2-W),extension=s.I)==0 for a,b in zip(image,xx))
 report={'status':'PASS','scope':'Every nondecomposable both-external four-cross candidate with s=t, after choosing p!=0 representatives and identifying the two external signs by PQ.',
  'candidate_audit':audit,'normal_form':{str(a):str(b) for a,b in values.items()},'parameter_domain':'r!=0,1; W arbitrary. Fix one square root i of -1.',
  'coverage':'The external equation gives h=(1+/-4*i*p)^2/64. PQ sends p to-p and interchanges the signs, so one sign suffices. The exceptional p=+/-i/4 fibers are separately saturated and checked.',
  'conditional_regular_orbits':'If the algebras are AS regular, isomorphism iff r_prime=r and W_prime=W or2-W; no other196 action returns to this chosen external-sign chart.',
  'conditional_regular_automorphisms':'If AS regular: Gm for W!=1, Gm x C2 for W=1.',
  'nonzero_anticommuting_quadratic':quadratic,'elapsed_seconds':time.monotonic()-start,
  'limitations':['AS regularity and even regularity of the normal quadratic q are not proved. The complete family count is unchanged.','General nondecomposable m!=0 candidates, independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_double_split_full_symmetric_candidates_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: complete symmetric nondecomposable candidate atlas and uniform nonzero anticommuting quadratic; AS regularity unproved',flush=True)
if __name__=='__main__':main()
