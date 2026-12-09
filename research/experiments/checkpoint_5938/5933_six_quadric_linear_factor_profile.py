from pathlib import Path
import json,runpy,itertools,time
from flint import nmod_mat,fmpq_mpoly
st=time.monotonic();m=runpy.run_path('work/5931_six_quadric_marker_structure.py');sc=m['sc'];V=list(m['V']);Q=m['Q'];prime=1009;K=fmpq_mpoly('v0-97*v1-494*v2-222*v3-297*v4-356*v5',sc);mons=sorted({tuple(w.count(i)for i in range(6))for w in itertools.combinations_with_replacement(range(6),2)});where={e:i for i,e in enumerate(mons)}
def vec(p):
 v=[0]*21
 for ex,c in p.to_dict().items():v[where[ex]]=int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime
 return v
A=nmod_mat([vec(q)for q in Q],prime);B=nmod_mat([vec(K*v)for v in V],prime);rank=A.rank();aug=nmod_mat([vec(q)for q in Q]+[vec(K*v)for v in V],prime).rank();dim=rank+6-aug;print('QUAD2_RANK',rank,'AUG_KS1',aug,'INTERSECTION',dim,flush=True)
C=nmod_mat([[vec(q)[i]for q in Q]+[-vec(K*v)[i]%prime for v in V]for i in range(21)],prime);N,n=C.nullspace();tails=[[int(N[j,c])for j in range(15,21)]for c in range(n)];R,rr=nmod_mat(tails,prime).rref();nonzero=[[int(R[i,j])for j in range(6)]for i in range(rr)];print('K_TIMES_LINEAR_SPACE',nonzero,flush=True);Path('work/5933_six_quadric_linear_factor_GF_profile.json').write_text(json.dumps({'status':'GF_POINT_ONLY_NOT_GENERIC_PROOF','quadric_rank':rank,'Klinear_product_intersection_dim':dim,'K_times_linear_space_rows':nonzero,'seconds':time.monotonic()-st},indent=2)+'\n')
