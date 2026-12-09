from pathlib import Path
import sys,json,gzip,time,itertools,math
from flint import fmpq,fmpq_poly,fmpq_mat,nmod_mat,fmpq_mpoly_ctx
sys.path.insert(0,'code');sys.path.insert(0,'work');from importlib import import_module
build_double_cubic_point_model=lambda root:import_module('5793_fixed_xy_original_model').build_fixed_xy_original_model(root,-1,-1)
st=time.monotonic();m=build_double_cubic_point_model('.');src=m['normalized_sources'];targets=[m['normalized_P']*m['tc'].gen(i)for i in range(12)];mons=sorted({tuple(w.count(i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)});wh={ex:i for i,ex in enumerate(mons)};at=fmpq(2);prime=1009

def vec(p):
 out={}
 for ex,c in p.to_dict().items():i=wh[ex[:12]];out[i]=out.get(i,fmpq(0))+c*at**ex[12]
 return {i:c for i,c in out.items()if c}
sv=[vec(p)for p in src];bv=[vec(p)for p in targets]
def md(c):return int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime
AM=nmod_mat([[md(v.get(i,fmpq(0)))for i in range(1365)]for v in sv],prime);RR,r=AM.rref();rows=[next(j for j in range(1365)if RR[i,j])for i in range(r)];RT,rt=AM.transpose().rref();cols=[next(j for j in range(1665)if RT[i,j])for i in range(rt)];assert r==rt==1126;A=fmpq_mat(1365,r);B=fmpq_mat(1365,12)
for j,k in enumerate(cols):
 for i,c in sv[k].items():A[i,j]=c
for j,v in enumerate(bv):
 for i,c in v.items():B[i,j]=c
AA=fmpq_mat([[A[i,j]for j in range(r)]for i in rows]);BB=fmpq_mat([[B[i,j]for j in range(12)]for i in rows]);X=AA.solve(BB,algorithm='dixon');E=B-A*X;ER,er=E.rref();pv=[next(j for j in range(12)if ER[i,j])for i in range(er)];free=[j for j in range(12)if j not in pv];K=fmpq_mat(12,len(free))
for j,k in enumerate(free):
 K[k,j]=1
 for i,a in enumerate(pv):K[a,j]=-ER[i,k]
assert E*K==fmpq_mat(1365,len(free));LR,lr=K.transpose().rref();assert lr==3;L=fmpq_mat([[LR[i,j]for j in range(12)]for i in range(lr)]);Y=X*L.transpose();assert A*Y==B*L.transpose();pivs=[next(j for j in range(12)if L[i,j])for i in range(lr)];frees=[j for j in range(12)if j not in pivs]
point={'status':'PASS_TAU2_EXACT_THREE_ORIGINAL_LINEAR_NECESSITIES_ALL1365ROWS','tau':'2','selected_source_columns':cols,'selected_monomial_rows':rows,'linear_forms':[[str(L[i,j])for j in range(12)]for i in range(3)],'Y':[[str(Y[i,j])for j in range(3)]for i in range(r)],'pivot_columns':pivs,'free_columns':frees,'seconds':time.monotonic()-st}
with gzip.GzipFile('work/5818_minusone_tau2_original_three_linear_witness.json.gz','wb',mtime=0)as f:f.write(json.dumps(point,separators=(',',':')).encode())
cx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9)));W=cx.gens();z=cx.constant(0);images=[None]*12
for j,k in enumerate(frees):images[k]=W[j]
for i,k in enumerate(pivs):images[k]=-sum((L[i,j]*images[j]for j in frees),z)
ixs=[i for i,ix in enumerate(itertools.combinations(range(12),8))if set(range(6))<=set(ix)];raw=m['normalized_Q']+[m['normalized_sources'][1170+i]for i in ixs]+[m['normalized_P']];pols=[]
for p in raw:
 q=p.compose(*(images+[cx.constant(at)]))
 if q:
  den=math.lcm(*(int(c.denominator)for c in q.to_dict().values()));q*=den;cont=math.gcd(*(abs(int(c))for c in q.to_dict().values()));q/=cont
 pols.append(q)
source=[str(q)for q in pols[:-1]if q];P=str(pols[-1]);assert pols[-1]
for characteristic in [1009,0]:
 text='ring R='+str(characteristic)+',(zz,'+','.join('w'+str(i)for i in range(9))+'),dp;\noption(redSB);\nideal J='+',\n'.join(source)+',\n1-zz*('+P+');\nideal G=slimgb(J);\nsize(G);\nG;\nquit;\n';Path('work/5818_minusone_tau2_original_'+str(characteristic)+'.sing').write_text(text)
Path('work/5818_minusone_tau2_closed_model.json').write_text(json.dumps({'status':'EXACT_THREE_L_REDUCED_TAU2_SOURCE_NOT_CANDIDATE_CLASSIFICATION','tau':'2','pivot_columns':pivs,'free_columns':frees,'restricted12top':list(map(str,images)),'source_polynomials':source,'P':P,'seconds':time.monotonic()-st},indent=2)+'\n');print(point['status'],'source',len(source),'free',frees,'seconds',time.monotonic()-st,flush=True)
