from pathlib import Path
import json,gzip,sys,time
from flint import fmpq,fmpq_poly,fmpq_mat
sys.path.insert(0,'code');from first_I_double_cubic_point_exclusion import build_double_cubic_point_model
st=time.monotonic();m=build_double_cubic_point_model('.');point=json.load(gzip.open('work/5670_double_point_witnesses/tau9.json.gz','rt'));sourcecols=point['selected_source_columns'];monrows=point['selected_monomial_rows'];tau_sources=m['normalized_sources'];tau_targets=[m['normalized_P']*m['tc'].gen(i)for i in range(12)];mons=sorted({ex[:12]for q in tau_sources+tau_targets for ex in q.monoms()});wh={ex:i for i,ex in enumerate(mons)};r=len(sourcecols);assert r==1128 and len(mons)==1360

def vector(q):
 d={}
 for ex,co in q.to_dict().items():d.setdefault(wh[ex[:12]],{})[int(ex[12])]=co
 return {i:fmpq_poly([cs.get(k,0)for k in range(max(cs)+1)])for i,cs in d.items()}
src=[vector(tau_sources[i])for i in sourcecols];dst=[vector(q)for q in tau_targets];dest=Path('work/5721_double_tau_samples');dest.mkdir(exist_ok=True);limit=int(sys.argv[1])if len(sys.argv)>1 else 24;done=0
for tauval in range(1,400):
 if tauval in [2,4]:continue
 path=dest/(str(tauval)+'.json.gz')
 if path.exists():done+=1
 else:
  start=time.monotonic();A=fmpq_mat(len(mons),r);B=fmpq_mat(len(mons),12)
  for k,col in enumerate(src):
   for i,pp in col.items():A[i,k]=pp(tauval)
  for k,col in enumerate(dst):
   for i,pp in col.items():B[i,k]=pp(tauval)
  AA=fmpq_mat([[A[i,k]for k in range(r)]for i in monrows]);BB=fmpq_mat([[B[i,k]for k in range(12)]for i in monrows])
  try:X=AA.solve(BB,algorithm='dixon')
  except ZeroDivisionError:print('SINGULAR_SAMPLE_SKIP',tauval,flush=True);continue
  assert AA*X==BB
  E=B-A*X;R,rank=E.rref();assert rank==7;piv=[next(k for k in range(12)if R[i,k])for i in range(rank)];free=[k for k in range(12)if k not in piv];K=fmpq_mat(12,len(free))
  for k,c in enumerate(free):
   K[c,k]=1
   for i,a in enumerate(piv):K[a,k]=-R[i,c]
  assert E*K==fmpq_mat(len(mons),len(free));L,rankL=K.transpose().rref();assert rankL==5;forms=[[L[i,k]for k in range(12)]for i in range(5)];LL=fmpq_mat(forms).transpose();Y=X*LL;assert A*Y==B*LL
  report={'status':'EXACT_QQ_POINT_MEMBERSHIP_NOT_GENERIC_IDENTITY','tau':tauval,'L':[[str(c)for c in row]for row in forms],'Y':[[str(Y[i,k])for k in range(5)]for i in range(r)],'seconds':time.monotonic()-start}
  tmp=path.with_suffix(path.suffix+'.tmp')
  with gzip.GzipFile(str(tmp),'wb',mtime=0)as out:out.write(json.dumps(report,separators=(',',':')).encode())
  tmp.replace(path);done+=1;print('PASS_DOUBLE_EXACT_QQ_TAU_SAMPLE_ALL1360ROWS',done,tauval,'maxYdenbits',max(int(c.denominator).bit_length()for c in Y.entries()),'seconds',report['seconds'],flush=True)
 if done>=limit or time.monotonic()-st>100:break
print('SAMPLE_PREFIX_COMPLETED',done,time.monotonic()-st,flush=True)
