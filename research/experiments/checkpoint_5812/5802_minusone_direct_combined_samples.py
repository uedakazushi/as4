from pathlib import Path
import json,gzip,sys,time
from flint import fmpq,fmpq_poly,fmpq_mat
sys.path.insert(0,'code');sys.path.insert(0,'work');from importlib import import_module
build=import_module('5793_fixed_xy_original_model').build_fixed_xy_original_model;st=time.monotonic();proposal=json.load(open('work/5799_minusone_five_linear_RR.json'));assert proposal['all_linear_forms_held_out_pass'];LF=[[(fmpq_poly([fmpq(c)for c in v['n']]),fmpq_poly([fmpq(c)for c in v['d']]))for v in row]for row in proposal['linear_forms']];m=build('.',-1,-1);point=json.load(gzip.open('work/5796_minusone_tau9_linear_witness.json.gz','rt'));cols=point['selected_source_columns'];rows=point['selected_monomial_rows'];src0=m['normalized_sources'];q=sum((p for j,p in enumerate(src0)if j not in cols),m['tc'].constant(0));target0=[m['normalized_P']*m['tc'].gen(j)for j in range(12)]+[q];import itertools
mons=sorted({tuple(w.count(i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)});where={ex:i for i,ex in enumerate(mons)};r=1128

def vector(p):
 dd={}
 for ex,c in p.to_dict().items():dd.setdefault(where[ex[:12]],{})[ex[12]]=c
 return {i:fmpq_poly([v.get(j,0)for j in range(max(v)+1)])for i,v in dd.items()}
sv=[vector(src0[k])for k in cols];tv=[vector(p)for p in target0];dest=Path('work/5798_minusone_samples');dest.mkdir(exist_ok=True);limit=int(sys.argv[1])if len(sys.argv)>1 else 24;done=0
for at in range(1,600):
 if at in[2,4,12]:continue
 path=dest/(str(at)+'.json.gz')
 if path.exists():done+=1
 else:
  begin=time.monotonic();A=fmpq_mat(1365,r);B=fmpq_mat(1365,13)
  for j,v in enumerate(sv):
   for i,p in v.items():A[i,j]=p(at)
  for j,v in enumerate(tv):
   for i,p in v.items():B[i,j]=p(at)
  try:forms=[[n(at)/d(at)for n,d in row]for row in LF]
  except ZeroDivisionError:print('MINUSONE_L_CHART_SKIP',at,flush=True);continue
  L=fmpq_mat(forms);B0=fmpq_mat([[B[i,j]for j in range(12)]for i in range(1365)]);BL=B0*L.transpose();BBfull=fmpq_mat([[BL[i,j]for j in range(5)]+[B[i,12]]for i in range(1365)]);AA=fmpq_mat([[A[i,j]for j in range(r)]for i in rows]);BB=fmpq_mat([[BBfull[i,j]for j in range(6)]for i in rows])
  try:Y=AA.solve(BB,algorithm='dixon')
  except ZeroDivisionError:print('MINUSONE_SELECTED_SINGULAR_SKIP',at,flush=True);continue
  assert A*Y==BBfull
  out={'status':'EXACT_QQ_POINT_FIVE_PL_AND_ONE_EXTRA_SOURCE_NOT_GENERIC','tau':at,'L':[[str(c)for c in row]for row in forms],'Y':[[str(Y[i,j])for j in range(6)]for i in range(r)],'seconds':time.monotonic()-begin};tmp=path.with_suffix('.tmp')
  with gzip.GzipFile(str(tmp),'wb',mtime=0)as f:f.write(json.dumps(out,separators=(',',':')).encode())
  tmp.replace(path);done+=1;print('MINUSONE_EXACT_ALL1365ROWS_COMBINED',done,at,'maxdenbits',max(int(c.denominator).bit_length()for c in Y.entries()),'seconds',out['seconds'],flush=True)
 if done>=limit or time.monotonic()-st>100:break
print('MINUSONE_COMBINED_SAMPLE_PREFIX_DONE',done,time.monotonic()-st,flush=True)
