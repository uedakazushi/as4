"""Unregistered research exploration, task195: decomposable four-cross candidates.

Modes write provisional exact arithmetic reports to work/. They are not a
complete regularity or isomorphism certificate. The localized mode is still
under development. Use SYMPY_GROUND_TYPES=python with the pinned environment.
"""
import sys,json,time
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix
from exact_localized_quotients import FastDomain
from exact_multivariate_hilbert import quotient
from verify_cy_one_commutator_double_split_full_zero_external import x,g,R
pp,mm,zz,vv=s.symbols('pp mm zz vv');K=FastDomain([pp,mm,zz,vv]);P,M,Z,V=[K.from_sympy(a) for a in [pp,mm,zz,vv]]
S=(P+M)/2;T=(P-M)/2;H=K(1)/64-P*P/4;KK=K(1)/64-M*M/4;L=M/(KK*P)
EE=V+KK*KK/S;FF=V-KK*KK/T;DD=KK*P*Z-M*V-2*KK*KK
NN=M*H*Z*V+2*KK*KK*H*Z+KK*M*P*V-P*V*V+KK**3*P
values={x[2]:(Z*Z+V/S)/EE,x[6]:Z,x[7]:-NN/DD,x[8]:V}
values[x[4]]=(values[x[7]]**2-H*H*V/T)/FF
values[x[5]]=L*(values[x[7]]-H*Z)+V/KK
values[x[1]]=L*(values[x[5]]-H*values[x[2]]-S)+Z/KK
values[x[3]]=L*(values[x[4]]-H*values[x[5]]-H*T)+values[x[7]]/KK
values[x[0]]=L*(values[x[3]]-H*values[x[1]])+(values[x[5]]-M)/KK
values.update({x[9]:S,x[10]:K.one,x[11]:K.one,x[12]:H,x[13]:KK,x[14]:T,g:K(1)/8})
def evaluate_polynomial(expr):
 out=K.zero
 for powers,coef in s.Poly(expr,*x,g).terms():
  term=K.from_sympy(coef)
  for var,n in zip([*x,g],powers):
   if n:term=term*values[var]**int(n)
  out=out+term
 return out
start=time.monotonic();scale=[1,64,8,8]
RDM=DomainMatrix({i:{j:evaluate_polynomial(R[i,j])*scale[i//4]*scale[i%4] for j in range(6) if R[i,j]} for i in range(16)},(16,6),K)
from itertools import combinations
I=s.eye(4);ap=4*pp-1;bp=4*pp+1;am=4*mm-1;bm=4*mm+1
lines=[I[:,i] for i in range(4)]+[s.Matrix([bp*am,0,-am,-bp]),s.Matrix([ap*bm,1,-bm,0])]
relation_rows=RDM.to_dod()
def prod(a,b):
 out={}
 for i,ca in enumerate(a):
  for j,cb in enumerate(b):
   if not ca or not cb:continue
   coefficient=K.from_sympy(ca*cb)
   for n,val in relation_rows.get(4*i+j,{}).items():out[n]=out.get(n,K.zero)+coefficient*val
 return {n:val for n,val in out.items() if val}

def run_axis_gcd():
 from itertools import combinations
 report=[]
 for side in ['right','left']:
  for axis in range(4):
   vec=[prod(I[:,axis],I[:,j]) if side=='right' else prod(I[:,j],I[:,axis]) for j in range(4) if j!=axis]
   A=DomainMatrix({i:v for i,v in enumerate(vec)},(3,6),K);common=None;minors=[]
   for cols in combinations(range(6),3):
    det=A.extract([0,1,2],list(cols)).det()
    if not det:continue
    common=det.n if common is None else common.gcd(det.n);minors.append((cols,det))
   fac=common.factor();print('GCD',side,axis,fac,'seconds',time.monotonic()-start,flush=True)
   report.append({'side':side,'axis':axis,'common_numerator':str(common),'factorization':str(fac),'minors':[{'columns':cols,'numerator':str(det.n),'denominator':str(det.d)} for cols,det in minors]})
 json.dump(report,open('work/s4_195_axis_gcd.json','w'),indent=2)

def run_missing():
 out=[]
 for name,inds,ii,jj in [('J0',list(range(8)),[2,3],[0,1]),('J2',list(range(8,16)),[0,1],[2,3])]:
  A=RDM.extract(inds,list(range(6)));ns=A.nullspace();assert ns.shape==(1,6)
  vec=(RDM*ns.transpose()).to_dod();vals=[vec.get(4*i+j,{}).get(0,K.zero) for i in ii for j in jj]
  assert all(not val for i,row in vec.items() for j,val in row.items() if i//4 not in ii or i%4 not in jj)
  common_den=K.onepoly
  for v in vals:common_den=common_den*v.d//common_den.gcd(v.d)
  polynomials=[v.n*(common_den//v.d) for v in vals];common=None
  for v in polynomials:
   if v:common=v if common is None else common.gcd(v)
  polynomials=[v//common for v in polynomials]
  det=polynomials[0]*polynomials[3]-polynomials[1]*polynomials[2];co,factors=det.factor()
  data={'name':name,'entries':list(map(str,polynomials)),'determinant_factors':[(str(f),n) for f,n in factors],'factor_scalar':str(co)};out.append(data)
  print(name,json.dumps(data),'seconds',time.monotonic()-start,flush=True)
 json.dump(out,open('work/s4_195_missing.json','w'),indent=2)

def run_localized():
 from exact_localized_quotients import FastLinear,quotient_with_unit_minor
 from itertools import combinations
 Aexpr=32*(pp+mm)*zz+16*mm*mm-1
 Cexpr=512*pp*pp*mm*zz+256*pp*mm**3-16*pp*mm+2048*pp*vv-16*mm*mm-32*mm*zz+1
 missing=json.load(open('work/s4_195_missing.json'))
 Gexpr=next(s.sympify(f.replace('^','**')) for f,n in missing[0]['determinant_factors'] if len(f)>500)
 allowed=[pp,pp-mm,pp+mm,4*pp-1,4*pp+1,4*mm-1,4*mm+1,K.to_sympy(EE).as_numer_denom()[0],K.to_sympy(DD).as_numer_denom()[0],Aexpr,Cexpr,Gexpr]
 allowed.extend(next(s.sympify(f.replace('^','**')) for f,n in data['determinant_factors'] if len(f)>500) for data in missing[1:])
 linear=FastLinear(K,allowed)
 assert all(linear.isunit(K.from_sympy(s.denom(K.to_sympy(v)))) for row in RDM.to_dod().values() for v in row.values())
 checks={};report=[]
 for side in ['right','left']:
  for axis in range(4):
   vec=[prod(I[:,axis],I[:,j]) if side=='right' else prod(I[:,j],I[:,axis]) for j in range(4)]
   mat=DomainMatrix({i:v for i,v in enumerate(vec) if v},(4,6),K)
   nonzero=[i for i in range(4) if i!=axis];chosen=None
   for cc in combinations(range(6),3):
    if linear.isunit(mat.extract(nonzero,list(cc)).det()):chosen=cc;break
   print('AXIS MINOR',side,axis,chosen,flush=True)
   if chosen is not None:coordinate,free,rep=quotient_with_unit_minor(mat,nonzero,chosen,linear)
   else:coordinate,free,rep=linear.quotient(mat)
   assert rep['rank']==3
   checks[(side,axis)]=coordinate;report.append({'side':side,'axis':axis,'report':rep})
   print('AXIS UNIT',side,axis,'seconds',time.monotonic()-start,flush=True)
 for name,ls in [('J0',[0,1]),('J1',[1,4]),('J2',[2,3]),('J3',[3,5])]:
  vec=[prod(lines[i],I[:,j]) for i in ls for j in range(4)];mat=DomainMatrix({i:v for i,v in enumerate(vec) if v},(len(vec),6),K)
  known={'J1':([0,2,3,4,5],[0,1,2,3,4]),'J3':([0,1,2,6,7],[0,1,2,3,4])}
  if name in known:
   rr,cc=known[name];coordinate,free,rep=quotient_with_unit_minor(mat,rr,cc,linear)
  else:coordinate,free,rep=linear.quotient(mat)
  assert rep['rank']==5;checks[name]=coordinate;report.append({'plane':name,'report':rep})
  print('PLANE UNIT',name,'seconds',time.monotonic()-start,flush=True)
  if name in ['J0','J2']:
   vv=(RDM*coordinate).to_dod();matrix=DomainMatrix({i:{j:vv.get(4*i+j,{}).get(0,K.zero) for j in range(4)} for i in range(4)},(4,4),K)
   ii,jj=([2,3],[0,1]) if name=='J0' else ([0,1],[2,3]);det=matrix.extract(ii,jj).det();assert linear.isunit(det)
   assert all(not val for i,row in matrix.to_dod().items() for j,val in row.items() if i not in ii or j not in jj)
   print('MISSING UNIT',name,'seconds',time.monotonic()-start,flush=True)
   report[-1]['missing_determinant']=str(det)
 for name,axis,multiplier,targets in [('ab',0,1,[1,4]),('bell',1,4,[2,3]),('cd',2,3,[3,5]),('dell',3,5,[0,1])]:
  for target in targets:
   v=DomainMatrix({0:prod(lines[multiplier],lines[target])},(1,6),K)
   assert (v*checks[('right',axis)]).is_zero_matrix
  print('COLON UNIT',name,'seconds',time.monotonic()-start,flush=True)
 json.dump({'scope':'apolar degree2 uniform ranks and inclusions; higher ideal ranks follow by Frobenius duality','allowed':list(map(str,allowed)),'reports':report,'combinations':linear.combination_log,'seconds':time.monotonic()-start},open('work/s4_195_localized.json','w'),indent=2)
 print('LOCALIZED APOLAR FILTRATION DATA PASS',time.monotonic()-start,flush=True)

def run_generic():
 def factors(v):return {'numerator':str(v.n.factor()),'denominator':str(v.d.factor())}
 report=[]
 for side in ['right','left']:
  for axis in range(4):
   vec=[prod(I[:,axis],I[:,j]) if side=='right' else prod(I[:,j],I[:,axis]) for j in range(4) if j!=axis]
   A=DomainMatrix({i:v for i,v in enumerate(vec)},(3,6),K);_,piv=A.rref();assert len(piv)==3
   determinant=A.extract([0,1,2],list(piv)).det();fac=factors(determinant)
   print('AXIS',side,axis,'columns',piv,fac,'seconds',time.monotonic()-start,flush=True);report.append({'side':side,'axis':axis,'columns':piv,'minor':fac})
 for name,ls in [('J0',[0,1]),('J1',[1,4]),('J2',[2,3]),('J3',[3,5])]:
  vec=[prod(lines[i],I[:,j]) for i in ls for j in range(4)];A=DomainMatrix({i:v for i,v in enumerate(vec) if v},(len(vec),6),K)
  _,pivrows=A.transpose().rref();assert len(pivrows)==5
  sub=A.extract(list(pivrows),list(range(6)));_,cols=sub.rref();det=sub.extract(list(range(5)),list(cols)).det();fac=factors(det)
  print('PLANE',name,'rows',pivrows,'cols',cols,fac,'seconds',time.monotonic()-start,flush=True);report.append({'plane':name,'rows':pivrows,'columns':cols,'minor':fac})
  if name in ['J0','J2']:
   ns=A.nullspace();assert ns.shape==(1,6);Mvec=RDM*ns.transpose();mat=DomainMatrix({i:{j:Mvec.to_dod().get(4*i+j,{}).get(0,K.zero) for j in range(4)} for i in range(4)},(4,4),K)
   ii,jj=([2,3],[0,1]) if name=='J0' else ([0,1],[2,3]);block=mat.extract(ii,jj);dd=block.det();fac=factors(dd)
   assert all(not val for i,row in mat.to_dod().items() for j,val in row.items() if i not in ii or j not in jj)
   print('MISSING',name,fac,'seconds',time.monotonic()-start,flush=True);report[-1]['missing_block_determinant']=fac
 json.dump(report,open('work/s4_195_apolar_ranks.json','w'),indent=2)
 print('APOLAR RANKS PASS',time.monotonic()-start,flush=True)

def run_cycles():
 for name,axis,multiplier,targets in [('ab',0,1,[1,4]),('bell',1,4,[2,3]),('cd',2,3,[3,5]),('dell',3,5,[0,1])]:
  original=[prod(lines[axis],I[:,j]) for j in range(4) if j!=axis]
  A=DomainMatrix({i:v for i,v in enumerate(original)},(3,6),K);_,pivot=A.rref();inv=A.extract([0,1,2],list(pivot)).inv()
  for target in targets:
   v=DomainMatrix({0:prod(lines[multiplier],lines[target])},(1,6),K);coef=v.extract([0],list(pivot))*inv
   assert (coef*A-v).is_zero_matrix
  print('EDGE',name,'PASS','seconds',time.monotonic()-start,flush=True)
 print('GENERIC CYCLE INCLUSIONS PASS',flush=True)

if __name__=='__main__':
 from pathlib import Path
 Path('work').mkdir(exist_ok=True)
 mode=sys.argv[1] if len(sys.argv)>1 else 'axis_gcd'
 if mode=='cycles':run_cycles()
 elif mode=='generic':run_generic()
 elif mode=='axis_gcd':run_axis_gcd()
 elif mode=='missing':run_missing()
 elif mode=='localized':
  if not Path('work/s4_195_missing.json').exists():run_missing()
  run_localized()
 else:raise SystemExit('Choose cycles, generic, axis_gcd, missing, or localized.')
