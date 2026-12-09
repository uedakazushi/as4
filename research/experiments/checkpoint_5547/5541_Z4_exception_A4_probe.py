from pathlib import Path
exec(Path('work/5530_K_deformation_bad_components_A4_probe.py').read_text().split('reports=[]')[0])
from flint import nmod_poly
qqs=[[1,0,6,0,1],[1,-4,8,-4,1]];kroots=[int(rt)for rt,mu in nmod_poly([2,-4,1],p).roots()];out=[]
for ci,co in enumerate(qqs):
 for ur,mu in nmod_poly(co,p).roots():
  ur=int(ur)
  for kv in kroots[:1]:
   rank=rankA4((ur,kv));rec={'case':ci,'u':ur,'k':kv,'A4_rank':rank,'A4_dimension':256-rank};out.append(rec);print(rec,flush=True)
Path('work/5541_Z4_exception_A4_probe.json').write_text(json.dumps({'status':'DISCOVERY_ONLY_Z4_QUARTIC_EXCEPTIONS_A4','prime':p,'samples':out},indent=2)+'\n')
