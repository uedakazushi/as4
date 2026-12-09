from pathlib import Path
import json,sys,itertools,time
from flint import nmod_mat
sys.path.insert(0,'code');from first_I_double_cubic_generic_exclusion import Division,RF,PC
start=time.monotonic();engine=Division(json.load(open('work/6051_compact_GB_candidate_degree4.json')));qs=[engine.parse(t)for t in json.load(open('work/5889_double_surface_conditional_model.json'))['quadrics']];prime=1009;records=[]
for k,tau in[(8,9),(8,275),(8,81*pow(8,-1,prime)%prime),(8,2)]:
 qp=[]
 for q in qs:
  dd={}
  for m,c in q.items():
   d=int(c.den(k,tau))%prime;assert d;dd[m]=int(c.num(k,tau))%prime*pow(d,-1,prime)%prime
  qp.append(dd)
 ranks=[]
 for degree in[2,3,4]:
  rows=[];shifts=[(0,)*9]if degree==2 else list({tuple(w.count(i)for i in range(9))for w in itertools.combinations_with_replacement(range(9),degree-2)})
  for q in qp:
   for shift in shifts:
    row={engine.add(m,shift):c for m,c in q.items()};rows.append([row.get(m,0)for m in engine.monomials[degree]])
  ranks.append(nmod_mat(rows,prime).rank())
 bad=[]
 for i,g in enumerate(engine.G):
  if any(int(c.den(k,tau))%prime==0 for c in g.values()):bad.append(i)
 r={'point':[k,tau],'original_Q_piece_ranks_degrees234':ranks,'candidate_monic_generators_with_denominator_pole':bad};records.append(r);print(r,flush=True)
report={'status':'FINITE_FIELD_ORIGINAL_Q_WALL_RANK_CONTROLS_ONLY_NOT_GENERIC_OR_ALL_CLOSED_RANKS','prime':prime,'records':records,'seconds':time.monotonic()-start};Path('work/6071_original_Q_coefficient_wall_point_ranks.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
