from pathlib import Path
import json,re,sys
from flint import fmpq,fmpq_poly,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly
m=json.load(open('work/5765_tau81over8_closed_model.json'));cx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(7)));W=cx.gens();z=cx.constant(0);lines=[fmpq_mpoly(re.search(r'G\['+str(i)+r'\]=(.*)',Path('work/5766_tau81over8_QQ_GB.txt').read_text())[1],cx)for i in range(1,6)];L=[]
for p in lines:
 row=[fmpq(0)]*7
 for ex,c in p.to_dict().items():assert sum(ex)==1;row[next(i for i in range(7)if ex[i])]=c
 L.append(row)
R,r=fmpq_mat(L).rref();assert r==5;assert all(R[i,i]for i in range(5));small=fmpq_mpoly_ctx.get(('u','v'));u,v=small.gens();zz=small.constant(0);sub=[-R[i,5]*u-R[i,6]*v for i in range(5)]+[u,v];Z=[fmpq_mpoly(p,cx).compose(*sub)for p in m['restricted12top']];plane=json.load(open('work/5730_double_r2_simple_plane.json'))['matrix'];at=fmpq(81,8);dif=[]
for j in range(12):
 rr=Z[j]-sum((fmpq_poly([fmpq(c)for c in vv['n']])(at)/fmpq(vv['d'][0])*Z[k]for vv,k in zip(plane[j],[4,5,11])),zz);dif.append(str(rr))
out={'status':'DISCOVERY_LINEAR_GB_SUBSPACE_IN_SIMPLE_PLANE'if all(fmpq_mpoly(p,small)==zz for p in dif)else'DISCOVERY_CANDIDATES_OUTSIDE_SIMPLE_PLANE','five_GB_linear_forms':list(map(str,lines)),'all12_plane_annihilator_restrictions':dif,'two_free_coordinates':['w5','w6']};Path('work/5767_tau81over8_plane_membership_profile.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
