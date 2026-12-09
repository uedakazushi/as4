from pathlib import Path
import json
from flint import fmpq,fmpq_poly
T=json.load(open('work/4981_other_s_exception_regular_coordinates_verified.json'));rows=json.load(open('work/4983_other_s_remaining_known_graphs_verified.json'))['known_factors'];row=next(v for v in rows if v.get('geometric_exclusions_by_r_graph',{}).get('1')==['Pzero_u_minusdelta']);g=fmpq_poly(list(map(fmpq,row['factor'])));phi=fmpq_poly(list(map(fmpq,row['r_phi_coefficients'])))
def residue(cs):
 out=fmpq_poly([])
 for j,(a,b)in enumerate(cs):out+=fmpq_poly([0]*j+[fmpq(a)])+phi*fmpq_poly([0]*j+[fmpq(b)])
 return out%g
fails=[j for j,v in enumerate(T['fractions'])if not residue(v['denom'])];print('PZERO_MINUSDELTA_EXACT_DENOMINATOR_FAILURES',fails,flush=True)
Path('work/4989_other_s_Pzero_boundary_probe_verified.json').write_text(json.dumps({'factor':row,'failed_typed_denominator_indices':fails},indent=2)+'\n')
