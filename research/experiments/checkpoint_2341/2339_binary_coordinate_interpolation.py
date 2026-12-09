import json,itertools,sys
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mat
from sympy.polys.modulargcd import _integer_rational_reconstruction
V=s.symbols('v:12');H=s.Symbol('h');T=s.Symbol('T');labels={'Z3':(V[11],3,0,False),'h':(H,1,0,False),'v0':(V[0],1,1,True),'v4':(V[4],1,1,False),'v7':(V[7],1,1,True),'v3':(V[3],1,2,False),'v5':(V[5],1,2,True),'v6':(V[6],1,2,False),'v10':(V[10],1,2,True)}
def extract(record):
 tt=record['t'];DD=tt*tt-6;polys=[s.sympify(q)for q in record['lex_polynomials']];out={}
 for label,(target,degree,e,odd)in labels.items():
  selected=[q for q in polys if q.free_symbols<={target,V[11],V[2],V[8]} and s.degree(q,target)==degree];assert len(selected)==1,(label,selected)
  q=selected[0]
  if label=='Z3':
   pp=s.Poly(q,V[11],V[2],V[8],domain=s.QQ);lead=pp.coeff_monomial((3,0,0));co=[-pp.coeff_monomial((0,a,b))/lead for a,b in [(0,0),(1,0),(0,1),(1,1)]]
  else:
   pp=s.Poly(q,target,V[11],V[2],V[8],domain=s.QQ);lead=pp.coeff_monomial((1,0,0,0));co=[-pp.coeff_monomial((0,e,a,b))/lead for a,b in [(0,0),(1,0),(0,1),(1,1)]]
  a,b,c,d=co;new=[a+c/8-DD*tt*(b/4+d/32),-DD*(b+d/8),3*c/8-3*DD*tt*d/32,-3*DD*d/8];parity=[1,0,1,0]if odd else[0,1,0,1];out[label]=[s.cancel(co/(s.Integer(tt)**power))for co,power in zip(new,parity)]
 return out

def rational_fit(samples,prime):
 if all(y==0 for x,y in samples):return {'numerator':[0],'denominator':[1],'degrees':[0,0]}
 for total in range(9):
  for m in range(total+1):
   n=total-m;train=samples[:total+1];rows=[[pow(x,j,prime)for j in range(m+1)]+[(-y*pow(x,j,prime))%prime for j in range(n+1)]for x,y in train];NN,k=nmod_mat(rows,prime).nullspace()
   if k!=1:continue
   vec=[int(NN[j,0])for j in range(m+n+2)];aa=vec[:m+1];bb=vec[m+1:]
   if not any(bb):continue
   def ev(co,x):return sum(c*pow(x,j,prime)for j,c in enumerate(co))%prime
   if any(ev(bb,x)==0 or (ev(aa,x)-y*ev(bb,x))%prime for x,y in samples):continue
   inv=pow(next(c for c in reversed(bb)if c),-1,prime);return {'numerator':[c*inv%prime for c in aa],'denominator':[c*inv%prime for c in bb],'degrees':[m,n]}
 return None
primes=[1000000007,1000000009];fits={};proposal={};failed=[]
for prime in primes:
 records=json.load(open('work/2336_binary_parameter_odd_gauge_'+str(prime)+'.json'))['records'];assert len(records)>=12;data=[(r['t'],extract(r))for r in records];fits[prime]={}
 for name in labels:
  for j in range(4):
   samples=[]
   for tt,row in data:
    co=row[name][j];samples.append((tt*tt%prime,int(s.numer(co))*pow(int(s.denom(co))%prime,-1,prime)%prime))
   fit=rational_fit(samples,prime);fits[prime][name+':'+str(j)]=fit
   if fit is None:failed.append((prime,name,j))
for name in labels:
 coeff=[]
 for j in range(4):
  key=name+':'+str(j);f1,f2=(fits[p][key]for p in primes)
  if f1 is None or f2 is None or f1['degrees']!=f2['degrees']:coeff.append(None);continue
  arrays=[]
  for part in ['numerator','denominator']:
   arr=[]
   for a,b in zip(f1[part],f2[part]):
    q=a+primes[0]*((b-a)*pow(primes[0],-1,primes[1])%primes[1]);co=_integer_rational_reconstruction(q,primes[0]*primes[1],s.ZZ);arr.append(co)
   arrays.append(arr)
  if any(q is None for arr in arrays for q in arr):coeff.append(None);continue
  expr=s.factor(sum(s.Rational(c)*T**k for k,c in enumerate(arrays[0]))/sum(s.Rational(c)*T**k for k,c in enumerate(arrays[1])));coeff.append(str(expr))
 proposal[name]=coeff;print('INTERPOLATED',name,coeff,flush=True)
qq=json.load(open('work/2335_binary_fixed_odd_gauge.json'))['records'];checks=[]
for r in qq:
 exact=extract(r)
 for name in labels:
  for j,expr in enumerate(proposal[name]):
   if expr is not None:assert s.cancel(s.sympify(expr).subs(T,r['t']**2)-exact[name][j])==0,(r['t'],name,j,expr,exact[name][j])
 checks.append(r['t'])
report={'scope':'MODULAR_INTERPOLATION_DISCOVERY_ONLY;QQchecksONLYatfixed3,5,7;genericoriginalPfaffians/necessity/KoszulNOTYETproved','basis':'1,mu,r,mu*r;lambda=-(t²-6)*(mu+t/4);v8=(3r+1)/8;v1=(1-r)/4;D=3v1+2v8=1','parity':'For odd labels v0,v7,v5,v10 multiplycoeff0,2by t; for otherlabelsZ3,h,v4,v3,v6 multiplycoeff1,3by t','proposal_coefficients_functions_T':proposal,'missing_modular_fits':failed,'QQ_fixed_checks':checks,'fits':fits};Path('work/2339_binary_coordinate_interpolation.json').write_text(json.dumps(report,indent=2)+'\n');print('FIXED_QQ_CHECKS',checks,'MISSING',len(failed),flush=True)
