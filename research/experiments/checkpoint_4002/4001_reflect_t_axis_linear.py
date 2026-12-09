from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
C=fmpq_mpoly_ctx.get(('x','y','t'));x,y,t=C.gens();z=C.constant(0);D=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());Q=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text());J=json.loads(Path(Q['parent_six_input']).read_text());L=[[fmpq_mpoly(s,C).compose(z,z,t)for s in row]for row in D['linear_rows']];T=[[fmpq_mpoly(s,C).compose(z,z,t)for s in row]for row in J['reflection_T']];rr=[sum((L[2][j]*T[j][k]for j in range(12)),z)for k in range(12)];out=[]
for j in range(3):
 k=next(i for i,c in enumerate(L[j])if c);num,den=rr[k],L[j][k]
 if num and all(a*den==b*num for a,b in zip(rr,L[j])):out.append({'target':j,'factor_numerator':str(num),'factor_denominator':str(den)})
assert out;rep={'status':'PASS_EXACT_QQ_T_REFLECTION_OF_L2','L2_reflected_row':list(map(str,rr)),'proportional_targets':out,'reflection_input':Q['parent_six_input'],'scope':'Generic t only if multiplier nonzero; uses prior proved reflection preserves originalC/P andx=y0.'};Path('work/4001_t_axis_reflection.json').write_text(json.dumps(rep,indent=2)+'\n');print(rep)
