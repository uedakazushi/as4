"""Original degree-four Pfaffian linear consequences at one simultaneous-correction fiber."""
from pathlib import Path
import sys,json,time,itertools
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mat,fmpq,fmpq_mat
from sympy.polys.modulargcd import _integer_rational_reconstruction
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];data=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());ch=next(row for row in data['charts']if row['chart']=='v_one');N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({x:1,y:1,u:1,w:0})for c in row]for row in ch['polynomial_kernel']]);nn=native_pfaffians(N,(s.Symbol('unused'),),());ctx=nn['context'];g=ctx.gens();P=nn['SS'];sources=[p for ix,p in nn['sources']if p];descriptors=[list(ix)for ix,p in nn['sources']if p];targets=[P*g[j]for j in range(12)];mons=sorted({tuple(map(int,m))for p in sources+targets for m in p.to_dict()});lookup={m:j for j,m in enumerate(mons)};prime=1000000007
def row(p,where=None,mod=False):
 if where is None:where=lookup
 out=[0]*len(where)
 for m,c in p.to_dict().items():
  m=tuple(map(int,m))
  if m in where:out[where[m]]=int(c.numerator)*pow(int(c.denominator),-1,prime)%prime if mod else c
 return out
M=nmod_mat([row(p,mod=True)for p in sources],prime);E,rank=M.rref();cc=[next(j for j in range(E.ncols())if E[i,j])for i in range(rank)];B=nmod_mat([row(p,mod=True)for p in targets],prime);coeff=nmod_mat([[int(B[i,j])for j in cc]+[0]*(E.nrows()-rank)for i in range(B.nrows())],prime);rem=B-coeff*E;XX,nul=rem.transpose().nullspace();KK=nmod_mat([[int(XX[j,k])for j in range(12)]for k in range(nul)],prime);GG,rrank=KK.rref();print('CLOSED_ORIGINAL_P_TIMES_LINEAR_SPACE',len(sources),len(mons),rank,nul,time.monotonic()-start,flush=True);proposals=[]
for i in range(rrank):
 cs=[_integer_rational_reconstruction(int(GG[i,j]),prime,s.ZZ)for j in range(12)];assert all(c is not None for c in cs);q=sum((ctx.constant(fmpq(str(c)))*g[j]for j,c in enumerate(cs)if c),ctx.constant(0));proposals.append(q);print('CLOSED_LINEAR_PROPOSAL',str(q),flush=True)
if proposals:
 EE,r2=M.transpose().rref();rows=[next(j for j in range(EE.ncols())if EE[i,j])for i in range(r2)];assert r2==rank;where={mons[j]:k for k,j in enumerate(cc)};AA=fmpq_mat([row(sources[j],where)for j in rows]).transpose();BB=fmpq_mat([row(P*q,where)for q in proposals]).transpose();X=AA.solve(BB,algorithm='dixon');assert AA*X==BB;witnesses=[]
 for j,q in enumerate(proposals):
  answer=ctx.constant(0);terms=[]
  for k,i in enumerate(rows):
   co=X[k,j]
   if co:answer+=co*sources[i];terms.append([i,str(co)])
  assert answer==P*q;witnesses.append(terms);print('ORIGINAL_CLOSED_QQ_LINEAR_NECESSITY_PASS',str(q),len(terms),flush=True)
else:witnesses=[]
Path('work/2709_closed_fiber_linear_necessities.json').write_text(json.dumps({'status':'ORIGINAL_QQ_IDENTITIES_AT_FIXED_X1_Y1_ONLY','source_descriptors':descriptors,'linear_targets':[str(q)for q in proposals],'witnesses':witnesses,'seconds':time.monotonic()-start},separators=(',',':'))+'\n')
