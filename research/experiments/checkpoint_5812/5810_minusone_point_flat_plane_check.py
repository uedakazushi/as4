from pathlib import Path
import json,re
from flint import fmpq,fmpq_poly,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly
cx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(7)));d=json.load(open('work/5796_minusone_tau9_reduced_model.json'));text=Path('work/5797_minusone_tau9_QQ_GB.txt').read_text();G=[fmpq_mpoly(re.search(r'G\['+str(i)+r'\]=(.*)',text)[1],cx)for i in range(1,5)];L=[]
for p in G:
 row=[fmpq(0)]*7
 for ex,c in p.to_dict().items():assert sum(ex)==1;row[next(i for i in range(7)if ex[i])]=c
 L.append(row)
R,r=fmpq_mat(L).rref();assert r==4;pc=fmpq_mpoly_ctx.get(('a','b','c'));a,b,c=pc.gens();zero=pc.constant(0);sub=[-R[i,4]*a-R[i,5]*b-R[i,6]*c for i in range(4)]+[a,b,c];Z=[fmpq_mpoly(p,cx).compose(*sub)for p in d['restricted12top']];plane=[[fmpq_poly([fmpq(c)for c in cs])(9)for cs in row]for row in json.load(open('work/5801_minusone_simple_plane_flat_limit.json'))['weighted_plane_coefficients']];U=-2*Z[6]+fmpq(11,3)*Z[5]+fmpq(5,6)*Z[11];F=Z[5];W=Z[11];ann=[Z[j]-plane[j][0]*U-plane[j][1]*F-plane[j][2]*W for j in range(12)];out={'status':'PASS_TAU9_CANDIDATE_LINEAR_SPACE_EQUALS_FLAT_SIMPLE_PLANE'if all(not p for p in ann)else'DISCOVERY_TAU9_CANDIDATES_OUTSIDE_FLAT_SIMPLE_PLANE','plane_ann_restrictions':list(map(str,ann))};Path('work/5810_minusone_point_flat_plane_check.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
