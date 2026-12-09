from pathlib import Path
import sys,json,itertools,time
from flint import fmpq,nmod_mat
sys.path.insert(0,'code');sys.path.insert(0,'work');from importlib import import_module
b=import_module('5793_fixed_xy_original_model');st=time.monotonic();kernel=b.fresh_fixed_xy_kernel('.',-1,-1);print('FRESH_XY_MINUSONE_ALL_T_KERNEL',kernel,time.monotonic()-st,flush=True);m=b.build_fixed_xy_original_model('.',-1,-1);V=m['tc'].gens()[:12];sources=m['normalized_sources'];P=m['normalized_P'];targets=[P*v for v in V];mons=sorted({tuple(w.count(i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)});where={ex:i for i,ex in enumerate(mons)};prime=1009;reports=[]
def vector(q,at,lookup,size):
 row=[0]*size
 for ex,c in q.to_dict().items():j=lookup[ex[:12]];row[j]=(row[j]+int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)*pow(at,int(ex[12]),prime))%prime
 return row
cmons=sorted({tuple(w.count(i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),3)});cw={ex:i for i,ex in enumerate(cmons)};csrc=[q*v for q in m['normalized_Q']for v in V]
for at in [1,2,3,5,9]:
 C=nmod_mat([vector(q,at,cw,364)for q in csrc],prime);cp=nmod_mat([vector(P,at,cw,364)],prime);cr=C.rank();aug=nmod_mat([vector(q,at,cw,364)for q in csrc]+[vector(P,at,cw,364)],prime).rank();A=nmod_mat([vector(q,at,where,1365)for q in sources],prime);B=nmod_mat([vector(q,at,where,1365)for q in targets],prime);R,r=A.rref();piv=[next(j for j in range(1365)if R[i,j])for i in range(r)];BC=nmod_mat([[B[i,j]for j in piv]for i in range(12)],prime);RT=nmod_mat([[R[i,j]for j in range(1365)]for i in range(r)],prime);E=B-BC*RT;rec={'tau':at,'source_rank':r,'PL_necessity_dimension':12-E.rank(),'cubic_P_in_QV':cr==aug,'cubic_source_rank':cr,'prime':prime,'seconds':time.monotonic()-st};reports.append(rec);print('MINUSONE_DOUBLE_PROFILE',rec,flush=True)
Path('work/5794_minusone_double_curve_profile.json').write_text(json.dumps({'status':'FINITE_FIELD_DISCOVERY_ONLY_NOT_CLASSIFICATION','full_all_T_kernel':kernel,'profiles':reports},indent=2)+'\n')
