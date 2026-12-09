"""Original degree-four Pfaffian linear consequences at one simultaneous-correction fiber."""
from pathlib import Path
import sys,json,time,itertools,gzip
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mat,fmpq,fmpq_mat
from sympy.polys.modulargcd import _integer_rational_reconstruction
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];data=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());ch=next(row for row in data['charts']if row['chart']=='v_one');N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({x:1,y:1,u:1,w:0})for c in row]for row in ch['polynomial_kernel']]);nn=native_pfaffians(N,(s.Symbol('unused'),),());ctx=nn['context'];g=ctx.gens();P=nn['SS'];sources=[p*g[j]for ix,p in nn['sources']if p for j in range(12)];descriptors=[[list(ix),j]for ix,p in nn['sources']if p for j in range(12)];from flint import fmpq_mpoly
discovery=json.loads(Path('work/2711_closed_fiber_quadratic_proposals.json').read_text());selected=json.loads(Path('work/2800_zero_chart_selected_targets.json').read_text());proposals=[fmpq_mpoly(co,ctx)for co in selected['targets']];assert len(proposals)==58;targets=[P*q for q in proposals];mons=sorted({tuple(map(int,m))for p in sources+targets for m in p.to_dict()});lookup={m:j for j,m in enumerate(mons)};prime=1000000007
def row(p,where=None,mod=False):
 if where is None:where=lookup
 out=[0]*len(where)
 for m,c in p.to_dict().items():
  m=tuple(map(int,m))
  if m in where:out[where[m]]=int(c.numerator)*pow(int(c.denominator),-1,prime)%prime if mod else c
 return out
M=nmod_mat([row(p,mod=True)for p in sources],prime);E,rank=M.rref();cc=[next(j for j in range(E.ncols())if E[i,j])for i in range(rank)];print('ORIGINAL_CLOSED_QUADRATIC_QQ_PIVOTS',rank,time.monotonic()-start,flush=True)
if proposals:
 EE,r2=M.transpose().rref();rows=[next(j for j in range(EE.ncols())if EE[i,j])for i in range(r2)];assert r2==rank;where={mons[j]:k for k,j in enumerate(cc)};AA=fmpq_mat([row(sources[j],where)for j in rows]).transpose();BB=fmpq_mat([row(P*q,where)for q in proposals]).transpose();print('ALL58_EXACT_DIXON_START',rank,len(proposals),time.monotonic()-start,flush=True);X=AA.solve(BB,algorithm='dixon');print('ALL58_EXACT_DIXON_DONE',time.monotonic()-start,flush=True);assert AA*X==BB;witnesses=[]
 for j,q in enumerate(proposals):
  answer=ctx.constant(0);terms=[]
  for k,i in enumerate(rows):
   co=X[k,j]
   if co:answer+=co*sources[i];terms.append([i,str(co)])
  assert answer==P*q;witnesses.append(terms)
  with gzip.open('work/2800_zero_chart_verified_witnesses.jsonl.gz','ab',compresslevel=3)as stream:stream.write((json.dumps({'index':j,'target':str(q),'witness':terms},separators=(',',':'))+'\n').encode())
  Path('work/2800_verified_progress.json').write_text(json.dumps({'verified':j+1,'total':len(proposals),'seconds':time.monotonic()-start})+'\n')
  print('ORIGINAL_CLOSED_QQ_QUADRATIC_NECESSITY_PASS',str(q),len(terms),flush=True)
else:witnesses=[]
Path('work/2800_zero_chart_metadata.json').write_text(json.dumps({'status':'PASS58_ORIGINAL_QQ_ZERO_CHART_NECESSITIES_AT_FIXED_X1_Y1_ONLY','source_descriptors':descriptors,'quadratic_targets':[str(q)for q in proposals],'witness_stream':'work/2800_zero_chart_verified_witnesses.jsonl.gz','seconds':time.monotonic()-start},separators=(',',':'))+'\n')
print('ALL58_ORIGINAL_QQ_IDENTITIES_PASS',time.monotonic()-start,flush=True)
