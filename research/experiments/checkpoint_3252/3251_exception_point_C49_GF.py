from pathlib import Path
prefix=Path('work/3114_all472_global_affine_P_linear_probe.py').read_text().split('polys=[];descriptors=[];seen=set()')[0]
exec(compile(prefix,'all472_exact_sources','exec'))
from flint import nmod_mat
import gzip,pickle
from importlib import import_module
sys.path.insert(0,'work');codec=import_module('2977_native_polynomial_binary');C49=[]
with gzip.open('work/2998_compressed_cubics.binary.gz','rb')as st:
 h=pickle.load(st)
 for i in range(h['basis_count']):
  rec,x,e,loc=pickle.load(st);C49.append(codec.unpack_polynomial(rec,ctx))
assert len(C49)==49
selection=json.loads(Path('work/2940_selected_new_quartic_basis.json').read_text());Q13=[fmpq_mpoly(extra['nonzero_chart_equations'][r['equation_index']]['divided_equation'],ctx)for r in selection['selected']];assert len(Q13)==13
sources=[p for ix,p in nn['sources']]+[C*g[j]for C in C49 for j in range(12)]+Q13;assert len(sources)==1096
prime=1000000007;point=(690030060,22533728)
forms=[g[3]-g[5],g[1]-g[10]+(3-g[-2])*g[9]+2*(g[-1]+g[-2])*g[11],g[4]-g[10]+2*g[9]+(g[-2]+g[-1])*g[11],g[7]-g[10]-2*g[9]-3*g[-2]*g[11],g[8]-(g[-2]-3)*g[9]-(2*g[-1]-3*g[-2])*g[11]];targets=[nn['SS']*f for f in forms]
def specialized(p):
 d={}
 for m,c in p.to_dict().items():
  cp=m[:12];d[cp]=(d.get(cp,0)+int(c.numerator)*pow(int(c.denominator),-1,prime)*pow(point[0],int(m[-2]),prime)*pow(point[1],int(m[-1]),prime))%prime
 return {m:c for m,c in d.items()if c}
ds=[specialized(p)for p in sources+targets];mons=sorted(set(m for dd in ds for m in dd));where={m:i for i,m in enumerate(mons)};A=nmod_mat([[ds[j].get(m,0)for j in range(len(sources))]for m in mons],prime);B=nmod_mat([[ds[len(sources)+j].get(m,0)for j in range(5)]for m in mons],prime);R,rank=A.rref();cols=[];j=0
for i in range(rank):
 while not R[i,j]:j+=1
 cols.append(j);j+=1
T,r2=A.transpose().rref();assert r2==rank;pr=[];j=0
for i in range(rank):
 while not T[i,j]:j+=1
 pr.append(j);j+=1
M=nmod_mat([[A[i,j]for j in cols]for i in pr],prime);NB=nmod_mat([[B[i,j]for j in range(5)]for i in pr],prime);sol=M.solve(NB);V=nmod_mat([[A[i,j]for j in cols]for i in range(len(mons))],prime)*sol;flags=[all(V[i,j]==B[i,j]for i in range(len(mons)))for j in range(5)];out={'status':'GF_INDIVIDUAL_SOURCE_ONLY_C49_TEST_NOT_QQ_PROOF','point':point,'prime':prime,'sources':len(sources),'shape':[len(mons),len(sources)],'source_rank':rank,'five_PhiP_source_membership':flags,'seconds':time.monotonic()-start};Path('work/3251_exception_point_C49_GF.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
