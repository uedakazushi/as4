from pathlib import Path
import sys,json,time
sys.path.insert(0,'code');sys.path.insert(0,'work')
from flint import fmpq,nmod_mat
import importlib.util
spec=importlib.util.spec_from_file_location('double_model','work/5668_double_cubic_fixed_xy_model.py');mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
st=time.monotonic();m=mod.build_double_cubic_sample_model('.');sources=m['normalized_sources'];pp=m['normalized_P'];tc=m['tc'];targets=[pp*tc.gen(j)for j in range(12)];mons=sorted({ex[:12]for q in sources+targets for ex in q.monoms()});wh={ex:i for i,ex in enumerate(mons)};prime=1009;records=[]
def ev(q,at):
 row=[0]*len(mons)
 for ex,c in q.to_dict().items():
  i=wh[ex[:12]];row[i]=(row[i]+int(c.numerator)*pow(int(c.denominator),-1,prime)*pow(at,int(ex[12]),prime))%prime
 return row
for at in [1,2,3,5,9,11]:
 A=nmod_mat([ev(q,at)for q in sources],prime);B=nmod_mat([ev(q,at)for q in targets],prime);R,r=A.rref();pivs=[next(j for j in range(len(mons))if R[i,j])for i in range(r)];BC=nmod_mat([[B[i,j]for j in pivs]for i in range(12)],prime);RT=nmod_mat([[R[i,j]for j in range(len(mons))]for i in range(r)],prime);E=B-BC*RT;er=E.rank();rows={'tau':at,'prime':prime,'source_rank':r,'PL_necessities_dimension':12-er,'source_monomials':len(mons),'seconds':time.monotonic()-st};records.append(rows);print('DOUBLE_ROOT_DISCOVERY_ONLY',rows,flush=True)
Path('work/5669_double_cubic_modular_profile.json').write_text(json.dumps({'status':'FINITE_FIELD_PROFILE_NOT_CHARACTERISTIC_ZERO_CLASSIFICATION','xy':['5','17/4'],'profiles':records},indent=2)+'\n')
