from pathlib import Path
import json,math,time,hashlib,sympy as S
start=time.monotonic();record=json.load(open('work/8058_extension_common_denominator_point.json'));point=record['point'];assert point['extension_degree']==2
p=point['p'];assert p>2 and all(p%d for d in range(2,math.isqrt(p)+1))
c0,b0,lead=point['irreducible_k_polynomial'];assert lead==1
disc=(b0*b0-4*c0)%p;assert disc and pow(disc,(p-1)//2,p)==p-1
def add(a,b,m):return((a[0]+b[0])%m,(a[1]+b[1])%m)
def neg(a,m):return((-a[0])%m,(-a[1])%m)
def mul(a,b,m):return((a[0]*b[0]-c0*a[1]*b[1])%m,(a[0]*b[1]+a[1]*b[0]-b0*a[1]*b[1])%m)
def inv(a):
 n=(a[0]*a[0]-b0*a[0]*a[1]+c0*a[1]*a[1])%p;assert n
 z=pow(n,-1,p);v=((a[0]-b0*a[1])*z%p,-a[1]*z%p);assert mul(a,v,p)==(1,0);return v
def powers(a,m):
 out=[(1,0)]
 for _ in range(39):out.append(mul(out[-1],a,m))
 return out
def evaluate(poly,a,b,m,dx=0,dy=0):
 ap=powers(a,m);bp=powers(b,m);value=(0,0)
 for(i,j),n in poly.items():
  if i<dx or j<dy:continue
  if dx:n*=i
  if dy:n*=j
  z=mul(ap[i-dx],bp[j-dy],m);value=add(value,(n*z[0]%m,n*z[1]%m),m)
 return value
k,t=S.symbols('k tau');source='work/7818_frozen_generic_L_denominator_S21_division.json';data=json.load(open(source))
Q=[S.Poly(S.sympify(row['remaining_denominator'].replace('^','**'),locals={'k':k,'tau':t}),k,t,domain='QQ')for row in data['records']]
assert Q[0].monic()==Q[1].monic()
_,D=Q[0].clear_denoms(convert=True)[1].primitive();coeff={(int(i),int(j)):int(n)for(i,j),n in D.terms()};rev={(39-i,j):n for(i,j),n in coeff.items()}
assert coeff=={(i,j):int(n)for i,j,n in point['primitive_D_integer_terms']}
assert rev=={(i,j):int(n)for i,j,n in point['reciprocal_D_integer_terms']}
a=(0,1);b=tuple(point['tau_coordinates']);assert evaluate(coeff,a,b,p)==evaluate(rev,a,b,p)==(0,0)
jac=[[evaluate(F,a,b,p,dx=1),evaluate(F,a,b,p,dy=1)]for F in [coeff,rev]]
assert jac==[[tuple(x)for x in row]for row in point['jacobian_coordinates']]
det=add(mul(jac[0][0],jac[1][1],p),neg(mul(jac[0][1],jac[1][0],p),p),p);assert det!=(0,0)and det==tuple(point['jacobian_determinant_coordinates']);detinv=inv(det)
def scalar(n,a,m):return(n*a[0]%m,n*a[1]%m)
one=(1,0);ka=mul(a,a,p);at=mul(a,b,p)
units=[a,b,add(b,(-2,0),p),add(b,(-4,0),p),add(add(add(ka,neg(at,p),p),scalar(2,a,p),p),one,p),add(a,(-1,0),p),add(a,one,p),add(add(mul(add(a,(5,0),p),b,p),scalar(-6,a,p),p),(6,0),p),add(add(mul(add(scalar(5,a,p),one,p),b,p),scalar(6,a,p),p),(-6,0),p)]
for q,s in [(1,-2),(2,-1),(1,-8),(8,-1),(1,-3),(3,-1),(1,-5),(5,-1),(1,2),(2,1),(1,5),(5,1)]:units.append(add(scalar(q,a,p),(s,0),p))
assert len(units)==21 and all(u!=(0,0)for u in units)
assert units==[tuple(u)for u in point['all21_factor_coordinates']]
tamper=coeff.copy();tamper[(0,0)]=tamper.get((0,0),0)+1;assert evaluate(tamper,a,b,p)!=(0,0)
lifts=[]
for n in range(1,5):
 oldmod=p**n;newmod=oldmod*p;values=[evaluate(F,a,b,newmod)for F in [coeff,rev]]
 assert all(v[0]%oldmod==v[1]%oldmod==0 for v in values)
 rhs=[neg((v[0]//oldmod,v[1]//oldmod),p)for v in values]
 da=mul(detinv,add(mul(jac[1][1],rhs[0],p),neg(mul(jac[0][1],rhs[1],p),p),p),p)
 db=mul(detinv,add(mul(jac[0][0],rhs[1],p),neg(mul(jac[1][0],rhs[0],p),p),p),p)
 a=add(a,scalar(oldmod,da,newmod),newmod);b=add(b,scalar(oldmod,db,newmod),newmod)
 assert evaluate(coeff,a,b,newmod)==evaluate(rev,a,b,newmod)==(0,0)
 lifts.append(dict(modulus=newmod,k_coordinates=a,tau_coordinates=b,both_integer_polynomial_values_zero=True))
out=dict(status='PASS_INDEPENDENT_PLAIN_INTEGER_QUADRATIC_RESIDUE_FIELD_COMMON_POINT_ALL21_UNITS_JACOBIAN_AND_FOUR_EXACT_HENSEL_LIFTS',prime=p,irreducible_polynomial=[c0,b0,1],quadratic_irreducibility_proved_by_Euler_criterion=True,initial_k=[0,1],initial_tau=point['tau_coordinates'],all21_unit_values=units,jacobian=jac,jacobian_determinant=det,jacobian_inverse_determinant=detinv,integer_polynomials_independently_parsed_by_Sympy=True,field_arithmetic='Plain Python integer pairs; no finite-field library in verification',literal_D_constant_tamper_rejected=True,exact_lifts=lifts,Hensel_general_induction_argument='work/8060_reflected_denominator_Hensel_obstruction.tex',char0_conclusion_with_argument='The ideal (D(k,tau),k^39*D(1/k,tau)) in S21^-1 QQ[k,tau] is proper.',original_AS_counterexample_or_target_nonmembership_claim=False,input_sha256={source:hashlib.sha256(Path(source).read_bytes()).hexdigest(),'work/8058_extension_common_denominator_point.json':hashlib.sha256(Path('work/8058_extension_common_denominator_point.json').read_bytes()).hexdigest()},seconds=time.monotonic()-start)
Path('work/8059_independent_quadratic_Hensel_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print('INDEPENDENT_SIMPLE_POINT_21_UNITS_AND_HENSEL_LIFTS_PASS',p,[c0,b0,1],det,time.monotonic()-start,flush=True)
