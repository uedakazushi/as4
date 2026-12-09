from pathlib import Path
import json,gzip,sys,time
from flint import fmpq,fmpq_poly,fmpq_mat
sys.path.insert(0,'code');sys.path.insert(0,'work');from importlib import import_module
build=import_module('5793_fixed_xy_original_model').build_fixed_xy_original_model;st=time.monotonic();m=build('.',-1,-1);point=json.load(gzip.open('work/5796_minusone_tau9_linear_witness.json.gz','rt'));cols=point['selected_source_columns'];rows=point['selected_monomial_rows'];src0=m['normalized_sources'];q=sum((p for j,p in enumerate(src0)if j not in cols),m['tc'].constant(0));target0=[m['normalized_P']*m['tc'].gen(j)for j in range(12)]+[q];import itertools
mons=sorted({tuple(w.count(i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)});where={ex:i for i,ex in enumerate(mons)};r=1128

def vector(p):
 dd={}
 for ex,c in p.to_dict().items():dd.setdefault(where[ex[:12]],{})[ex[12]]=c
 return {i:fmpq_poly([v.get(j,0)for j in range(max(v)+1)])for i,v in dd.items()}
sv=[vector(src0[k])for k in cols];tv=[vector(p)for p in target0];dest=Path('work/5798_minusone_samples');dest.mkdir(exist_ok=True);limit=int(sys.argv[1])if len(sys.argv)>1 else 24;done=0
for at in range(1,600):
 if at in[2,4]:continue
 path=dest/(str(at)+'.json.gz')
 if path.exists():done+=1
 else:
  begin=time.monotonic();A=fmpq_mat(1365,r);B=fmpq_mat(1365,13)
  for j,v in enumerate(sv):
   for i,p in v.items():A[i,j]=p(at)
  for j,v in enumerate(tv):
   for i,p in v.items():B[i,j]=p(at)
  AA=fmpq_mat([[A[i,j]for j in range(r)]for i in rows]);BB=fmpq_mat([[B[i,j]for j in range(13)]for i in rows])
  try:X=AA.solve(BB,algorithm='dixon')
  except ZeroDivisionError:print('MINUSONE_SELECTED_SINGULAR_SKIP',at,flush=True);continue
  X0=fmpq_mat([[X[i,j]for j in range(12)]for i in range(r)]);B0=fmpq_mat([[B[i,j]for j in range(12)]for i in range(1365)]);E=B0-A*X0;ER,er=E.rref();assert er==7;pv=[next(j for j in range(12)if ER[i,j])for i in range(er)];free=[j for j in range(12)if j not in pv];K=fmpq_mat(12,5)
  for j,k in enumerate(free):
   K[k,j]=1
   for i,a in enumerate(pv):K[a,j]=-ER[i,k]
  assert E*K==fmpq_mat(1365,5);LR,lr=K.transpose().rref();assert lr==5;L=fmpq_mat([[LR[i,j]for j in range(12)]for i in range(5)]);Y=X0*L.transpose();qx=fmpq_mat([[X[i,12]]for i in range(r)]);assert A*Y==B0*L.transpose()and A*qx==fmpq_mat([[B[i,12]]for i in range(1365)]);out={'status':'EXACT_QQ_POINT_FIVE_PL_AND_ONE_EXTRA_SOURCE_NOT_GENERIC','tau':at,'L':[[str(L[i,j])for j in range(12)]for i in range(5)],'Y':[[str(Y[i,j])for j in range(5)]+[str(X[i,12])]for i in range(r)],'seconds':time.monotonic()-begin};tmp=path.with_suffix('.tmp')
  with gzip.GzipFile(str(tmp),'wb',mtime=0)as f:f.write(json.dumps(out,separators=(',',':')).encode())
  tmp.replace(path);done+=1;print('MINUSONE_EXACT_ALL1365ROWS_COMBINED',done,at,'maxdenbits',max(int(c.denominator).bit_length()for c in Y.entries()),'seconds',out['seconds'],flush=True)
 if done>=limit or time.monotonic()-st>100:break
print('MINUSONE_COMBINED_SAMPLE_PREFIX_DONE',done,time.monotonic()-st,flush=True)
