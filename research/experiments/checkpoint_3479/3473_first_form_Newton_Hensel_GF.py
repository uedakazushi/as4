"""All twelve seed branches along (x,y,t)=(s,alpha*s,beta*s), GF discovery."""
from pathlib import Path
import json,gzip,time,itertools,functools,sys,sympy as sy
from flint import nmod_poly,nmod_mat
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS
st=time.monotonic();p=int(sys.argv[1])if len(sys.argv)>1 else 1009;order=int(sys.argv[2])if len(sys.argv)>2 else 32;alpha=int(sys.argv[3])if len(sys.argv)>3 else 2;beta=int(sys.argv[4])if len(sys.argv)>4 else 3;assert beta%p;zero=nmod_poly([],p);one=nmod_poly([1],p);sp=nmod_poly([0,1],p);iv=lambda x:pow(x,-1,p);x,y,u,w=sy.symbols('x y u w',real=True);data=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());source=next(r for r in data['charts']if r['chart']=='v_one');basechart=next(r for r in data['charts']if r['chart']=='v_zero');free=basechart['compact_free_rows'];terms=[];pole=0
for r,row in enumerate(source['polynomial_kernel']):
 rr=[];delta=int(5 in PAIRS[r])
 for text in row:
  out=[]
  for (a,b,c,d),co in sy.Poly(sy.sympify(text,locals={'x':x,'y':y,'u':u,'w':w}),x,y,u,w,domain=sy.QQ).terms():
   if not co:continue
   neg=c+d+delta;pole=max(pole,neg);value=int(co.p)*iv(int(co.q))*pow(alpha,b,p)*pow(iv(beta),a+b+c+d+delta,p)%p;out.append((neg,value))
  rr.append(out)
 terms.append(rr)
NP=[]
for row in terms:
 rr=[]
 for entries in row:
  vals=[0]*(pole+1)
  for neg,co in entries:vals[pole-neg]=(vals[pole-neg]+co)%p
  rr.append(nmod_poly(vals,p))
 NP.append(rr)
rounds=0
while True:
 M=nmod_mat([[int(q[0])for q in row]for row in NP],p);R,rank=M.rref()
 if rank==12:break
 piv=[];j=0
 for i in range(rank):
  while not R[i,j]:j+=1
  piv.append(j);j+=1
 cols=piv+[j for j in range(12)if j not in piv];out=[]
 for row in NP:
  rr=[row[j]for j in piv]
  for j in cols[rank:]:
   co=row[j]-sum((row[k]*int(R[i,j])for i,k in enumerate(piv)),zero);q,rem=divmod(co,sp);assert not rem;rr.append(q)
  out.append(rr)
 NP=out;rounds+=1;assert rounds<80
M0=nmod_mat([[int(NP[i][j][0])for j in range(12)]for i in free],p);Mi=M0.inv();N0=nmod_mat([[int(sy.Rational(sy.sympify(c,locals={'x':x,'y':y}).subs({x:0,y:0})).p)*iv(int(sy.Rational(sy.sympify(c,locals={'x':x,'y':y}).subs({x:0,y:0})).q))%p for c in row]for row in basechart['polynomial_kernel']],p);assert M==N0*M0;print('SATURATED_DIRECTION_KERNEL',alpha,beta,'pole',pole,'rounds',rounds,'degree',max(q.degree()for r in NP for q in r),time.monotonic()-st,flush=True)
pairwhere={ij:i for i,ij in enumerate(PAIRS)};borders=[tuple(range(6))+q for q in itertools.combinations(range(6,12),2)]
def evaluate(V,n):
 C=[[zero for j in range(12)]for i in range(12)];old=[]
 for row,(i,j)in enumerate(PAIRS):co=sum((NP[row][k]*V[k]for k in range(12)if NP[row][k]),zero).truncate(n);C[i][j]=co;C[j][i]=-co;old.append(co)
 @functools.lru_cache(None)
 def pf(ix):
  if not ix:return one
  return sum(((C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])).truncate(n)*(-1 if j%2==0 else 1)for j in range(1,len(ix))),zero).truncate(n)
 return [pf(ix)for ix in borders]+[old[free[11]]-one],pf,[old[i]for i in free]
def matmul(A,B,n):
 return [[sum((A[i][k]*B[k][j]for k in range(len(B))if A[i][k]and B[k][j]),zero).truncate(n)for j in range(len(B[0]))]for i in range(len(A))]
def jacobian_series(pf,n,sel):
 J=[]
 for which in sel:
  if which==15:J.append([q.truncate(n)for q in NP[free[11]]]);continue
  ix=borders[which];row=[zero for _ in range(12)]
  for i,j in itertools.combinations(ix,2):
   a,b=ix.index(i),ix.index(j);co=pf(tuple(q for q in ix if q not in [i,j]))*(-1 if(a+b+1)%2 else 1);nr=pairwhere[i,j]
   for col in range(12):
    if NP[nr][col]:row[col]=(row[col]+co*NP[nr][col]).truncate(n)
  J.append(row)
 return J
kroot=int(sy.sqrt_mod(-5,p));r7=int(sy.sqrt_mod(7,p));om=(-1+int(sy.sqrt_mod(-3,p)))*iv(2)%p;omegas=[1,om,om*om%p];branches=[]
for k,sg,omega in itertools.product([kroot,-kroot],[1,-1],omegas):
 af=sg*r7*(3+4*k)*iv(178)%p;bf=3*(-17+7*k)*iv(178)%p;old=[q%p for q in[-6*af,omega*(29+9*k)*iv(89),-12*omega*af,omega*omega*(91-27*k)*iv(89),(-20+3*k)*iv(89),-2*omega*omega*af,-omega*omega*bf,af,omega*bf,-2*omega*af,-6*omega*omega*af,1]];base=Mi*nmod_mat(12,1,old,p);V=[nmod_poly([int(base[j,0])],p)for j in range(12)];F0,pf0,_=evaluate(V,1);assert not any(F0);J=nmod_mat(16,12,p)
 for row,ix in enumerate(borders):
  for i,j in itertools.combinations(ix,2):
   a,b=ix.index(i),ix.index(j);co=int(pf0(tuple(q for q in ix if q not in [i,j]))[0])*(-1 if(a+b+1)%2 else 1);nr=pairwhere[i,j]
   for col in range(12):J[row,col]+=co*int(NP[nr][col][0])
 for j in range(12):J[15,j]=int(NP[free[11]][j][0])
 RR,rank=J.transpose().rref();assert rank==12;sel=[];j=0
 for i in range(rank):
  while not RR[i,j]:j+=1
  sel.append(j);j+=1
 B=nmod_mat([[J[i,j]for j in range(12)]for i in sel],p).inv()
 BB=[[nmod_poly([int(B[i,j])],p)for j in range(12)]for i in range(12)];precision=1
 while precision<order:
  n=min(2*precision,order);FV,_,_=evaluate(V,n);selectedF=[FV[j]for j in sel];delta=[sum((BB[i][j]*selectedF[j]for j in range(12)if BB[i][j]and selectedF[j]),zero).truncate(n)for i in range(12)];V=[(v-c).truncate(n)for v,c in zip(V,delta)];FV,pfnew,_=evaluate(V,n);assert not any(FV),('NEWTON_HIGHER_OBSTRUCTION',len(branches),n,alpha,beta)
  if n<order:
   JJ=jacobian_series(pfnew,n,sel);JB=matmul(JJ,BB,n);E=[[(one if i==j else zero)-JB[i][j]for j in range(12)]for i in range(12)];BE=matmul(BB,E,n);BB=[[(BB[i][j]+BE[i][j]).truncate(n)for j in range(12)]for i in range(12)]
  precision=n
 final,_,old=evaluate(V,order);assert not any(final)and old[11]==one;branches.append(old);print('GENERAL_DIRECTION_BRANCH',len(branches),order,time.monotonic()-st,flush=True)
f=[one]
for V in branches:
 z=V[10];out=[zero for _ in range(len(f)+1)]
 for i,c in enumerate(f):out[i]=(out[i]-c*z).truncate(order);out[i+1]=(out[i+1]+c).truncate(order)
 f=out
g=[[zero for k in range(12)]for j in range(12)]
for V in branches:
 z=V[10];q=[zero]*12;q[11]=one
 for j in range(10,-1,-1):q[j]=(f[j+1]+z*q[j+1]).truncate(order)
 for j in range(12):
  for k,c in enumerate(q):g[j][k]=(g[j][k]+V[j]*c).truncate(order)
def pade(a):
 if not a:return{'num':[],'den':[1],'valid':True}
 fit=order-16;r0=sp**fit;r1=a.truncate(fit);t0=zero;t1=one
 while r1 and r1.degree()>=fit//2:q,r=divmod(r0,r1);r0,r1=r1,r;t0,t1=t1,t0-q*t1
 h=r1.gcd(t1);r1=r1//h;t1=t1//h
 if not t1[0]:return{'valid':False,'num':[],'den':[]}
 scale=iv(int(t1[0]));r1*=scale;t1*=scale;return{'num':list(map(int,r1)),'den':list(map(int,t1)),'valid':not(a*t1-r1).truncate(order)}
ff=list(map(pade,f));gg=[list(map(pade,row))for row in g];allfits=ff+[c for row in gg for c in row];report={'status':'GF_GENERAL_FIRST_FORM_DIRECTION_NEWTON_HENSEL_NOT_QQ_OR_AS_PROOF','prime':p,'order':order,'alpha':alpha,'beta':beta,'projection':'b²+c²+s*a²+alpha*s*ac+beta*s*bc','source_kernel_pole_clear':pole,'saturation_rounds':rounds,'all12_seed_branches_all15_borderPf_and_gauge_to_order':True,'charpoly_rational_coefficients':ff,'trace_coordinate_rational_coefficients':gg,'pade_invalid_count':sum(not c['valid']for c in allfits),'max_numerator_degree':max(len(c['num'])-1 for c in allfits),'max_denominator_degree':max(len(c['den'])-1 for c in allfits),'seconds':time.monotonic()-st};tag='work/3473_Newton_general_direction_'+str(p)+'_'+str(order)+'_'+str(alpha)+'_'+str(beta);Path(tag+'.json.gz').write_bytes(gzip.compress(json.dumps(report).encode()));print('GENERAL_DIRECTION_ALL12','Padebad',report['pade_invalid_count'],'maxdegrees',report['max_numerator_degree'],report['max_denominator_degree'],time.monotonic()-st,flush=True)
