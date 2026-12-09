from pathlib import Path
import itertools,json
from flint import nmod_mat
source=Path('work/3642_conditional_reduced_Hilbert.py').read_text();exec(compile(source[:source.index('out=[]')],'fresh_conditional_data','exec'));B=v[3]-3*v[4]+14*v[5]-2*v[6];E=[v[4]*v[1]+B*(3*v[4]+B-v[6]),2*v[4]*v[8]+B*(7*v[5]-v[6])];er=[q.compose(*sub)for q in E];mons=[]
for a,b in itertools.combinations_with_replacement(range(9),2):
 m=[0]*9;m[a]+=1;m[b]+=1;mons.append(tuple(m))
rows=[[int(q.to_dict().get(m,0))for m in mons]for q in qr];r=nmod_mat(rows,p).rank();report={'knownQrank':r,'join_E1':nmod_mat(rows+[[int(er[0].to_dict().get(m,0))for m in mons]],p).rank(),'join_E2':nmod_mat(rows+[[int(er[1].to_dict().get(m,0))for m in mons]],p).rank(),'scope':'GFpointonly; E1/E2 encode two extra latent-plane equations after h=-B/(2s).'};print(report);Path('work/3655_latent_quadric_span.json').write_text(json.dumps(report,indent=2)+'\n')
