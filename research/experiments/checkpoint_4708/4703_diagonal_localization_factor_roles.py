from pathlib import Path
from flint import fmpq_poly,fmpq
import json

def poly(entries):
 dd={int(ex):fmpq(c) for ex,c in entries};return fmpq_poly([dd.get(k,0) for k in range(max(dd,default=0)+1)])
def factors(p):
 assert p
 return {tuple(map(str,(g/g.leading_coefficient()).coeffs())) for g,e in p.factor()[1] if g.degree()>0}
def den_factors(v):
 if isinstance(v,dict):return factors(poly(v['den']))
 out=set()
 for q in v:out|=den_factors(q)
 return out
out=[]
for r in json.load(open('work/4694_generic_diagonal_projective_filtration.json')):
 role={'model_square_denominators':den_factors(r['s_discriminant'])|den_factors(r['f_square']),'auxiliary_square_denominators':set() if r['auxiliary_square'] is None else den_factors(r['auxiliary_square']),'point_coordinate_denominators':set().union(*(den_factors(v) for row in r['points'] for v in row)),'P_s_f_units':set()}
 for k in ['P_norm','s_norm','f_norm']:
  v=r[k];role['P_s_f_units']|=factors(poly(v['den']))|factors(poly(v['real'])**2+poly(v['imag'])**2)
 for k in role:print(r['branch'],k,[(len(v)-1,list(v)[:3]) for v in sorted(role[k],key=lambda a:(len(a),a))],flush=True)
 structural=set.union(*role.values());allf={tuple(a) for a in r['localization_factors']};role['matrix_minor_only']=allf-structural
 print(r['branch'],'matrix_minor_only',len(role['matrix_minor_only']),sum(len(v)-1 for v in role['matrix_minor_only']),flush=True)
 out.append({'branch':r['branch'],'factor_roles':{k:[list(a) for a in v] for k,v in role.items()}})
Path('work/4703_diagonal_factor_roles.json').write_text(json.dumps(out,indent=2)+'\n')
