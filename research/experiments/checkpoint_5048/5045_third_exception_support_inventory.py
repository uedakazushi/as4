from pathlib import Path
import json,gzip
from flint import fmpq_mpoly,fmpq_mpoly_ctx,fmpq_poly
ctx=fmpq_mpoly_ctx.get(('u',))
def pp(s):
 d=fmpq_mpoly(s.replace('x','u'),ctx).to_dict();return fmpq_poly([d.get((i,),0)for i in range(max((m[0]for m in d),default=0)+1)])
def normal(s):
 p=pp(s);return str(p/p.leading_coefficient())
geom=json.load(open('work/5041_third_geometric_norm_inventory.json'));proj=json.load(open('work/5042_third_original_source_projection_factors.json'));rank=json.load(open('work/5043_third_exact_selected_minor_norms.json'));lit=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_uniform_Koszul_literals.json.gz','rt'));groups={};factors={}
def add(group,fs):
 for f,e in fs:
  key=normal(f);factors[key]=pp(key).degree();groups.setdefault(group,set()).add(key)
for name,row in geom['norms'].items():
 for key in ['numerator_factors','denominator_factors','factors']:add('geometry',row.get(key,[]))
for name,row in proj['data'].items():
 for key in ['u_norm_factors','numerator_factors','denominator_factors']:add('geometry',row.get(key,[]))
def denwalk(v):
 if isinstance(v,dict):
  if set(v)=={'real','imag','den'}:add('points',[[str(f),e]for f,e in pp(v['den']).factor()[1]])
  else:
   for a in v.values():denwalk(a)
 elif isinstance(v,list):
  for a in v:denwalk(a)
denwalk(lit['four_cycle_points'])
for label,row in rank['witnesses'].items():
 if label.startswith(('pair_','fixed_left_kernel')):continue
 add('rank',row['num_factors'])
result={'status':'EXACT_FACTORED_SUPPORT_INVENTORY_NOT_YET_CLOSED_COVER','factor_degrees':factors,'groups':{k:sorted(v)for k,v in groups.items()},'extra_rank_factors':sorted(groups['rank']-groups['geometry']-groups['points']),'seconds_from_selected_norms':rank['witnesses'][list(rank['witnesses'])[-1]]['total_seconds']};Path('work/5045_third_exception_support_inventory.json').write_text(json.dumps(result,indent=2)+'\n');print('FACTORS',[(k,len(v),sum(factors[f]for f in v))for k,v in groups.items()]);print('EXTRA',[(factors[f],f[:100])for f in result['extra_rank_factors']]);print('POINTS',[(factors[f],f[:100])for f in groups['points']]);
