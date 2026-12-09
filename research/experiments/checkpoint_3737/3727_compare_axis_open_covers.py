from pathlib import Path
import json
from flint import fmpq_poly
old=json.load(open('certificates/scalar_quarter_two_point_balanced_nondeg_form_I_cube6_closed_five_AS_classes_certificate.json'));qf=old['remaining_invariant_exclusion_factors'];new=json.load(open('work/3725_alternative_pivot_open_certificate.json'));xf=new['x_exclusion_factor_coefficients'];kept=[];removed=[];records=[]
for j,v in enumerate(qf):
 F=fmpq_poly([v[k//3]if k%3==0 else 0 for k in range(3*(len(v)-1)+1)]);hit=[]
 for k,u in enumerate(xf):
  g=F.gcd(fmpq_poly(u))
  if g.degree()>0:hit.append([k,g.degree()])
 (kept if hit else removed).append(v);records.append({'old_q_factor_index':j,'q_degree':len(v)-1,'common_new_x_factors':hit})
r={'status':'EXACT_OPEN_COVER_FACTOR_COMPARISON','alternative_status':new['status'],'alternative_seconds':new['seconds'],'alternative_x_factor_count':len(xf),'alternative_x_degree':new['squarefree_x_exclusion_degree'],'old_q_degree':96,'kept_q_factor_coefficients':kept,'removed_q_factor_coefficients':removed,'new_q_degree':sum(len(v)-1 for v in kept),'records':records};Path('work/3727_axis_open_cover_comparison.json').write_text(json.dumps(r,indent=2)+'\n');print({k:r[k]for k in['status','alternative_seconds','alternative_x_factor_count','alternative_x_degree','old_q_degree','new_q_degree']});print('removed_q_degrees',[len(v)-1 for v in removed]);print('kept_q_degrees',[len(v)-1 for v in kept])
