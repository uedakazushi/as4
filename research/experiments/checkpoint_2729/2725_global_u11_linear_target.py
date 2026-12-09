"""Search a bounded original polynomial witness for one global u11-chart linear consequence."""
import sys,json,time,itertools
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mat,fmpq_mat
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];chart=next(c for c in json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text())['charts']if c['chart']=='v_one');N=s.Matrix([[s.sympify(co,locals={str(p):p for p in params}).subs({u:1,w:0})for co in row]for row in chart['polynomial_kernel']]);nn=native_pfaffians(N,(x,y),());ctx=nn['context'];g=ctx.gens();P=nn['SS'];gx,gy=g[-2:];fw=[2,1,0,0,2,1,2,2,1,1,0,0];vc=[0,2,1,0,2,1,1,0,2,0,2,1];L=4*g[9]-gy*(5-gx*gy)*g[10]-(gx+gx*gx*gy-9*gy*gy+gx*gy**3)*g[11];q=g[11]*L;target=P*q
maxdegree=int(sys.argv[1])if len(sys.argv)>1 else 3;kind=sys.argv[2]if len(sys.argv)>2 else 'SS';cases=[(tuple(range(6))+pair,nn['pfaffian'](tuple(range(6))+pair))for pair in itertools.combinations(range(6,12),2)]if kind=='SS'else nn['sources'];sources=[];descriptors=[]
for ix,p in cases:
 if not p:continue
 for j in range(12):
  for a in range(maxdegree+1):
   for b in range(maxdegree-a+1):
    if(sum(fw[i]for i in ix)+vc[j]+2*a+b)%3==1:sources.append(p*g[j]*gx**a*gy**b);descriptors.append([list(ix),j,a,b])
mons=sorted({tuple(map(int,m))for p in sources+[target]for m in p.to_dict()});lookup={m:j for j,m in enumerate(mons)};prime=1000000007
print('GLOBAL_ORIGINAL_TARGET_MATRIX',kind,maxdegree,len(sources),len(mons),'paramdegrees',max(sum(m[-2:])for m in target.to_dict()),max(max(sum(m[-2:])for m in p.to_dict())for ix,p in cases if p),'seconds',time.monotonic()-start,flush=True)
def row(p,where=None,mod=False):
 if where is None:where=lookup
 out=[0]*len(where)
 for m,c in p.to_dict().items():
  m=tuple(map(int,m))
  if m in where:out[where[m]]=int(c.numerator)*pow(int(c.denominator),-1,prime)%prime if mod else c
 return out
M=nmod_mat([row(p,mod=True)for p in sources],prime);E,rank=M.rref();cc=[next(j for j in range(E.ncols())if E[i,j])for i in range(rank)];B=nmod_mat([row(target,mod=True)],prime);coeff=nmod_mat([[int(B[0,j])for j in cc]+[0]*(E.nrows()-rank)],prime);rem=B-coeff*E;member=all(not rem[0,j]for j in range(rem.ncols()));print('GLOBAL_ORIGINAL_TARGET_MODULAR_MEMBERSHIP',member,'rank',rank,'seconds',time.monotonic()-start,flush=True);record={'status':'DEGREE_BOUND_NEGATIVE_ONLY'if not member else'GF_MEMBERSHIP_QQ_PENDING','sources':descriptors,'maxdegree':maxdegree,'kind':kind,'target':str(q),'seconds':time.monotonic()-start}
if member:
 TT,r2=M.transpose().rref();rr=[next(j for j in range(TT.ncols())if TT[i,j])for i in range(r2)];assert r2==rank;where={mons[j]:k for k,j in enumerate(cc)};AA=fmpq_mat([row(sources[j],where)for j in rr]).transpose();BB=fmpq_mat([row(target,where)]).transpose();X=AA.solve(BB,algorithm='dixon');assert AA*X==BB;answer=ctx.constant(0);terms=[]
 for k,index in enumerate(rr):
  co=X[k,0]
  if co:answer+=co*sources[index];terms.append([index,str(co)])
 assert answer==target;record['status']='PASS_ORIGINAL_GLOBAL_QQ_P_TIMES_U11_LINEAR_IDENTITY';record['witness']=terms;record['seconds']=time.monotonic()-start;print('PASS_ORIGINAL_GLOBAL_QQ_U11_LINEAR_TARGET',len(terms),time.monotonic()-start,flush=True)
Path('work/2725_global_u11_linear_'+kind+'_d'+str(maxdegree)+'.json').write_text(json.dumps(record,separators=(',',':'))+'\n')
