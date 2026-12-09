from pathlib import Path
import json,sys,itertools,functools,time,sympy as S
sys.path.insert(0,'code')
exec(compile(Path('work/4626_candidate_field_growth.py').read_text().split("if __name__=='__main__':")[0],'exact_candidate_field_setup','exec'))
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField
from apolar_native_quadratic_filtration import certify
src=Path('work/4626_candidate_field_growth.py').read_text();frag=src[src.index('def relations('):src.index('\ndef exact_quotient')];frag=frag.replace('def relations(', 'def original_setup(');frag=frag[:frag.index(' return [[(i,j,RR')]+" return C,LL,RR\n";exec(compile(frag,'original_C_frame_setup','exec'))
class Elt:
 def __init__(self,F,p):self.F=F;self.p=p
 def __bool__(self):return bool(self.p)
 def __eq__(self,b):return self.p==self.F(b).p
 def __neg__(self):return Elt(self.F,-self.p)
 def __add__(self,b):return Elt(self.F,self.p+self.F(b).p)
 __radd__=__add__
 def __sub__(self,b):return self+-self.F(b)
 def __rsub__(self,b):return self.F(b)+-self
 def __mul__(self,b):return Elt(self.F,self.F.K.mul(self.p,self.F(b).p))
 __rmul__=__mul__
 def __truediv__(self,b):return self*self.F.inverse(self.F(b))
 def __rtruediv__(self,b):return self.F(b)/self
 def __pow__(self,n):
  if n<0:return (self.F.one/self)**(-n)
  r=self.F.one;a=self
  while n:
   if n&1:r=r*a
   n//=2
   if n:a=a*a
  return r
 def norm(self):return self.F.K.regular(self.p).det()
 def __repr__(self):return str(self.p)
class Wrapped:
 def __init__(self,K):self.K=K;self.zero=Elt(self,Z);self.one=Elt(self,O);self.cache={}
 def __call__(self,a):
  if isinstance(a,Elt):assert a.F is self;return a
  return Elt(self,self.K.norm(a if isinstance(a,fmpq_mpoly) else CTX.constant(fmpq(a))))
 def inverse(self,a):
  assert a
  key=tuple(self.K.vec(a.p))
  if key not in self.cache:
   A=self.K.regular(a.p);rhs=fmpq_mat([[1] if j==0 else [0] for j in range(self.K.d)]);p=self.K.poly(A.solve(rhs).entries());assert self.K.mul(p,a.p)==O;self.cache[key]=Elt(self,p)
  return self.cache[key]
def echelon(rows,ncols,F):
 a=[r[:] for r in rows];pivs=[];r=0
 for j in range(ncols):
  k=next((k for k in range(r,len(a)) if a[k][j]),None)
  if k is None:continue
  a[r],a[k]=a[k],a[r];iv=F.one/a[r][j];a[r]=[v*iv for v in a[r]]
  for k in range(len(a)):
   if k!=r and a[k][j]:
    co=a[k][j];a[k]=[u-co*v for u,v in zip(a[k],a[r])]
  pivs.append(j);r+=1
  if r==len(a):break
 assert all(not c for row in a[r:] for c in row)
 return a[:r],pivs
def null(rows,ncols,F):
 a,pivs=echelon(rows,ncols,F);out=[]
 for j in range(ncols):
  if j in pivs:continue
  v=[F.zero]*ncols;v[j]=F.one
  for row,k in zip(a,pivs):v[k]=-row[j]
  assert all(not sum((c*d for c,d in zip(row,v)),F.zero) for row in rows);out.append(v)
 return out

def point_quadratic(F,R,chart):
 z,o=F.zero,F.one;up=[z,o,F(ii),z];um=[z,o,-F(ii),z]
 mu=[[sum((R[4*i+j][col]*up[j] for j in range(4)),z) for i in range(4)] for col in range(6)]
 left=null(list(map(list,zip(*mu))),6,F);assert len(left)==3
 constraints=[[sum((v[col]*sum((R[4*i+k][col]*um[i] for i in range(4)),z) for col in range(6)),z) for k in range(4)] for v in left]
 assert len(null(constraints,4,F))==3 and all(not row[1] and not row[2] for row in constraints)
 rr=next(row for row in constraints if row[3-chart]);rho=-rr[chart]/rr[3-chart]
 assert all(not(row[chart]+row[3-chart]*rho) for row in constraints)
 def add(a,b):
  out=dict(a)
  for m,c in b.items():
   v=out.get(m,z)+c
   if v:out[m]=v
   elif m in out:del out[m]
  return out
 def mul(a,b):
  out={}
  for ma,ca in a.items():
   for mb,cb in b.items():
    m=tuple(i+j for i,j in zip(ma,mb));out=add(out,{m:ca*cb})
  return out
 def scale(a,c):return {m:v*c for m,v in a.items() if v*c}
 pt=[{(0,0):o},{(1,0):o},{(0,1):o},{(0,0):rho}]
 if chart==3:pt[0],pt[3]=pt[3],pt[0]
 M=[[{} for j in range(6)] for i in range(4)]
 for i in range(4):
  for j in range(6):
   for k in range(4):M[i][j]=add(M[i][j],scale(pt[k],R[4*i+k][j]))
 wedge={():{(0,0):o}}
 for i in range(4):
  out={}
  for cols in itertools.combinations(range(6),i+1):
   q={}
   for k,j in enumerate(cols):
    prev=wedge.get(cols[:k]+cols[k+1:])
    if prev and M[i][j]:q=add(q,scale(mul(prev,M[i][j]),(-1)**(i+k)))
   if q:out[cols]=q
  wedge=out
 polys=list(wedge.values());mons=sorted({m for q in polys for m in q},key=lambda m:(-sum(m),-m[0],-m[1]));rows,pivs=echelon([[q.get(m,z) for m in mons] for q in polys],len(mons),F);red=[{m:c for m,c in zip(mons,row) if c} for row in rows]
 line=next(q for q in red if q.get((1,0)) and all(sum(m)<=1 for m in q));ell0=-line.get((0,0),z)/line[(1,0)];ell1=-line.get((0,1),z)/line[(1,0)]
 quad=next(q for q in red if q.get((0,2)) and not q.get((2,0)) and not q.get((1,1)));lead=quad[(0,2)];b=(quad.get((0,1),z)+quad.get((1,0),z)*ell1)/lead;c=(quad.get((0,0),z)+quad.get((1,0),z)*ell0)/lead
 Q=NativeQuadraticFunctionField(F,b*b-4*c);assert not Q.square
 q=-Q(b)/2;point=[Q.one,Q(ell0)+Q(ell1)*q,q,Q(rho)]
 if chart==3:point[0],point[3]=point[3],point[0]
 for pol in polys:assert not sum((Q(v)*point[1]**m[0]*point[2]**m[1] for m,v in pol.items()),Q.zero)
 return Q,point,up,um

def embedding(F,Q):
 T=S.Symbol('T')
 for prime in S.primerange(1000000000,1000010000):
  prime=int(prime)
  if prime%4!=1:continue
  imod=int(S.sqrt_mod(-1,prime,all_roots=True)[0])
  def sample_at(a,at):
   return sum(int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)*pow(at,e[0],prime)*pow(imod,e[1],prime) for e,c in a.p.to_dict().items())%prime
  try:
   coeff={}
   for (a,b),c in F.K.h.to_dict().items():coeff[a]=(coeff.get(a,0)+int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)*pow(imod,b,prime))%prime
   roots=S.Poly(sum(c*T**a for a,c in coeff.items()),T,modulus=prime).ground_roots()
   for at in roots:
    at=int(at)%prime
    def sb(a):return sample_at(F(a),at)
    qs=S.sqrt_mod(sb(Q.square),prime,all_roots=True)
    if qs:
     qm=int(qs[0])
     def sample(a):return (sb(a.a)+qm*sb(a.b))%prime
     return prime,sample,[prime,imod,at,qm]
  except (ZeroDivisionError,ValueError):continue
 raise AssertionError('NO_FIELD_EMBEDDING')

def run(value,fi,source,family,rec,fac):
 st=time.monotonic();K,W,data=simplify(rec,fac);F=Wrapped(K);C,frame,R0=original_setup(rec,K,W,source,family);R=[[F(c) for c in row] for row in R0];print('FILTRATION_ORIGINAL_READY',value,fi,K.m,time.monotonic()-st,flush=True)
 errors=[]
 for chart in [0,3]:
  try:Q,psi,up,um=point_quadratic(F,R,chart);break
  except (AssertionError,StopIteration,ZeroDivisionError) as exc:errors.append([chart,type(exc).__name__,str(exc)])
 else:return {'n':value,'factor':fi,'status':'POINT_QUADRATIC_FAILED','errors':errors}
 _,_,emb=embedding(F,NativeQuadraticFunctionField(F,1));prime,imod,at,_=emb;emb=[prime,imod,at,0]
 def sample_base(a):return sum(int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)*pow(at,e[0],prime)*pow(imod,e[1],prime) for e,c in a.p.to_dict().items())%prime
 def sample(a):assert not a.b;return sample_base(a.a)
 print('POINT_QUADRATIC_READY',value,fi,chart,emb,time.monotonic()-st,flush=True)
 RQ=[[Q(c) for c in row] for row in R]
 def nextpoint(v):
  M=[[sum((RQ[4*i+j][k]*v[j] for j in range(4)),Q.zero) for i in range(4)] for k in range(6)];ker=null(M,4,Q);assert len(ker)==1
  p=ker[0];j=next(j for j in [chart,3-chart,1,2] if p[j]);p=[c/p[j] for c in p];assert all(not sum((a*b for a,b in zip(row,p)),Q.zero) for row in M);return p
 points=[[Q(c) for c in up],[Q(c) for c in um]];first=[c/psi[chart] for c in psi];v=first
 for j in range(4):points.append(v);v=nextpoint(v)
 assert v==first
 print('POINT_CYCLE_READY',value,fi,time.monotonic()-st,flush=True)
 FC=[[sum((K.mul(frame[i][j],C[j][k]) for j in range(12)),Z) for k in range(12)] for i in range(16)];wd=[Q(F(sum((K.mul(FC[i][k],frame[j][k]) for k in range(12)),Z))) for i in range(16) for j in range(16)]
 ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));spaces={int(j):[points[k] for k in ids] for j,ids in ref['ideal_point_subsets'].items()};table={int(j):tuple(v) for j,v in ref['filtration'].items()}
 result=certify(wd,Q,sample,prime,spaces,points,table,int(ref['full']));norms=result.pop('pivot_norms');assert all(norms)
 def encode(v):return [list(map(str,K.vec(v.a.p))),list(map(str,K.vec(v.b.p)))]
 return {'n':value,'factor':fi,'status':'EXACT_CLOSED_CANDIDATE_FINITE_KOSZUL_FILTRATION','chart':chart,'embedding':emb,'field':data,'point_quadratic_square':list(map(str,K.vec(Q.square.p))),'points':[[encode(v) for v in row] for row in points],'result':result,'norm_count':len(norms),'seconds':time.monotonic()-st}
if __name__=='__main__':
 source=fresh_diagonal_sources(Path.cwd());family=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));allrec=json.load(open('work/4625_reduced_candidate_coordinates.json'));out=[]
 for value in ['7']:
  rec=next(r for r in allrec if r['n']==value)
  for fi,fac in list(enumerate(rec['Gaussian_factors']))[:2]:
   try:r=run(value,fi,source,family,rec,fac)
   except Exception as exc:
    import traceback;traceback.print_exc();r={'n':value,'factor':fi,'status':'FAILED_NO_AS_CONCLUSION','exception':type(exc).__name__,'message':str(exc)}
   out.append(r);Path('work/4635_seven_double_collapsed_filtration.json').write_text(json.dumps(out,indent=2)+'\n');print('FILTRATION_RESULT',value,fi,r['status'],flush=True)
