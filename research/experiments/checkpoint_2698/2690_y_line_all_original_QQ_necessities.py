"""First exact original-Pfaffian necessity witnesses for the nonzero-y line."""
import sys,json,gzip,time,itertools
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import fmpq,nmod_mat,fmpq_mat
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();z=s.Symbol('z',real=True);prime=1000000007
literal=json.loads(gzip.decompress(Path('work/2615_reduced_y_line_basis.json.gz').read_bytes()));N=s.Matrix([[s.sympify(c,locals={'z':z})for c in row]for row in literal['polynomial_kernel']]);N[:,10]=N[:,10]+s.Rational(3,4)*N[:,4]+N[:,8]
nn=native_pfaffians(N,(z,),());ctx=nn['context'];g=ctx.gens();P=nn['SS'];fw=[2,1,0,0,2,1,2,2,1,1,0,0];vc=[0,2,1,0,2,1,1,0,2,0,2,1]
sources=[];descriptors=[]
for ix,p in nn['sources']:
 if not p:continue
 for j in range(12):
  for power in range(3):
   if(sum(fw[i]for i in ix)+vc[j]-2*power)%3==2:
    sources.append(p*g[j]*g[-1]**power);descriptors.append([list(ix),j,power])
order=sorted(range(len(sources)),key=lambda i:(len(sources[i].to_dict()),descriptors[i][2],i));sources=[sources[i]for i in order];descriptors=[descriptors[i]for i in order]
discovery=json.loads(gzip.decompress(Path('work/2618_y_line_global_quadrics_discovery.json.gz').read_bytes()));qs=[ctx.from_dict({tuple(mon):fmpq(co)for mon,co in q['terms']})for q in discovery['records'][0]['proposals']];assert len(qs)==46;targets=[P*q for q in qs]
mons=sorted({tuple(map(int,m))for p in sources+targets for m in p.to_dict()});lookup={m:j for j,m in enumerate(mons)}
def row(p,columns=None,mod=False):
 out=[0]*(len(mons)if columns is None else len(columns));where=lookup if columns is None else columns
 for m,c in p.to_dict().items():
  m=tuple(map(int,m))
  if m in where:out[where[m]]=int(c.numerator)*pow(int(c.denominator),-1,prime)%prime if mod else c
 return out
MM=nmod_mat([row(p,mod=True)for p in sources],prime);print('ORIGINAL_SOURCE_READY',MM.nrows(),MM.ncols(),time.monotonic()-start,flush=True)
EE,rank=MM.rref();cc=[next(j for j in range(EE.ncols())if EE[i,j])for i in range(rank)];del EE
TT,rank2=MM.transpose().rref();rr=[next(j for j in range(TT.ncols())if TT[i,j])for i in range(rank2)];del TT,MM;assert rank==rank2
print('ORIGINAL_QQ_PIVOTS',rank,time.monotonic()-start,flush=True)
column_lookup={mons[j]:i for i,j in enumerate(cc)};A=fmpq_mat([row(sources[j],column_lookup)for j in rr]).transpose();BB=fmpq_mat([row(p,column_lookup)for p in targets]).transpose();print('ORIGINAL_QQ_DIXON_BEGIN',A.nrows(),A.ncols(),time.monotonic()-start,flush=True)
X=A.solve(BB,algorithm='dixon');assert A*X==BB
witnesses=[]
for j,q in enumerate(qs):
 ans=ctx.constant(0);terms=[]
 for k,sourceindex in enumerate(rr):
  co=X[k,j]
  if co:ans+=co*sources[sourceindex];terms.append([sourceindex,str(co)])
 assert ans==targets[j],('FULL_ORIGINAL_IDENTITY_FAILED',j)
 witnesses.append(terms);print('ORIGINAL_ALL_PARAMETER_QQ_NECESSITY_PASS',j,str(q),len(terms),time.monotonic()-start,flush=True)
Path('work/2690_y_line_all_original_QQ_necessities.json.gz').write_bytes(gzip.compress(json.dumps({'status':'PASS_FORTY_SIX_ORIGINAL_ALL_PARAMETER_QQ_NECESSITY_IDENTITIES','basis_dependency':'work/2615_reduced_y_line_basis.json.gz','extra_basis_column_operation':'N10+=3N4/4+N8','source_descriptors':descriptors,'target_quadrics':[str(q)for q in qs],'witnesses':witnesses,'seconds':time.monotonic()-start},separators=(',',':')).encode(),9,mtime=0))
