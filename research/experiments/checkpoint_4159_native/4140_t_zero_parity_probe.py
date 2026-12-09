from pathlib import Path
import json,itertools,time
from flint import nmod_mat
src=Path('work/4044_global_three_L_GF_probe.py').read_text()if Path('work/4044_global_three_L_GF_probe.py').exists()else next(Path('work').glob('4044*.py')).read_text();src=src.replace('point=[2,3,7]','point=[2,3,0]');exec(compile(src.split('ds=')[0],'fresh_tzero_original_N_Q_Pf','exec'))
pairs=list(itertools.combinations(range(12),2));mon1=[tuple(int(j==k)for j in range(12))for k in range(12)];NN=[[int(CC[i][j].to_dict().get(m,0))for m in mon1]for i,j in pairs];NN=nmod_mat(NN,p);rr,rk=NN.transpose().rref();assert rk==12;ri=[next(j for j in range(66)if rr[i,j])for i in range(12)];minor=nmod_mat([[int(NN[i,j])for j in range(12)]for i in ri],p)
chars=[-1,-1,1,-1,1,1,-1,1,-1,-1,1,-1];ww=[chars[i]*chars[j]for i,j in pairs];changed=nmod_mat([[int(NN[i,j])*ww[i]for j in range(12)]for i in ri],p);T=minor.inv()*changed;assert NN*T==nmod_mat([[int(NN[i,j])*ww[i]for j in range(12)]for i in range(66)],p);assert T*T==nmod_mat([[int(i==j)for j in range(12)]for i in range(12)],p)
print('T_ZERO_INVOLUTION_COMPACT_MATRIX',T.tolist(),flush=True)
def null(A):
 rr,rk=A.rref();pv=[next(j for j in range(A.ncols())if rr[i,j])for i in range(rk)];out=[]
 for j in range(A.ncols()):
  if j in pv:continue
  v=[0]*A.ncols();v[j]=1
  for i,k in enumerate(pv):v[k]=-int(rr[i,j])%p
  out.append(v)
 return out
I=nmod_mat([[int(i==j)for j in range(12)]for i in range(12)],p);plus=null(T-I);minus=null(T+I);EE=nmod_mat(plus+minus,p).transpose();assert EE.det();print('T_ZERO_PARITY_DIMS',len(plus),len(minus),flush=True)
sub=[sum((ctx.constant(int(EE[i,j]))*v[j]for j in range(12)),zero)for i in range(12)];qs=[z.compose(*sub)for z in source];ts=[z.compose(*sub)for z in targets];blocks=[]
for parity in range(2):
 mm=[m for m in mons if sum(m[len(plus):])%2==parity];dd=[q.to_dict()for q in qs+ts];A=nmod_mat([[int(d.get(m,0))for d in dd[:len(qs)]]for m in mm],p);Aug=nmod_mat([[int(d.get(m,0))for d in dd]for m in mm],p);blocks.append({'parity':parity,'row_count':len(mm),'source_rank':int(A.rank()),'augmented_rank':int(Aug.rank()),'nonzero_source_columns':sum(any(d.get(m,0)for m in mm)for d in dd[:len(qs)]),'target_supports':[sum(bool(d.get(m,0))for m in mm)for d in dd[len(qs):]]});print('T_ZERO_PARITY_BLOCK',blocks[-1],flush=True)
report={'status':'GF_ONLY_PARITY_AND_MEMBERSHIP_PROPOSALS','point':point,'prime':p,'involution':T.tolist(),'plus_basis':plus,'minus_basis':minus,'blocks':blocks,'seconds':time.monotonic()-st};Path('work/4140_t_zero_parity_probe.json').write_text(json.dumps(report,indent=2,default=int)+'\n')
