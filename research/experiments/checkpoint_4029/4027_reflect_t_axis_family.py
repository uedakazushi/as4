from pathlib import Path
import json
from flint import fmpq_mpoly_ctx,fmpq_mpoly
D=json.loads(Path('work/4025_t_axis_family_simplified.json').read_text());Qd=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text());J=json.loads(Path(Qd['parent_six_input']).read_text());C=fmpq_mpoly_ctx.get(('s','f','t','r'));s,f,t,r=C.gens();z=C.constant(0);o=C.constant(1);pc=fmpq_mpoly_ctx.get(('x','y','t'));V=[]
for ss in D['coordinates_if_remainder_zero']:
 ctx=fmpq_mpoly_ctx.get(('s','f','t'));q=fmpq_mpoly(ss,ctx);dd={}
 for ex,c in q.to_dict().items():dd[tuple(map(int,ex))+(1-int(ex[0])-int(ex[1]),)]=c
 V.append(C.from_dict(dd))
def par(ss):return fmpq_mpoly(ss,pc).compose(z,z,t)
TV=[sum((par(c)*V[k]for k,c in enumerate(row)),z)for row in J['reflection_T']];res=[q.compose(TV[4],TV[5],t,TV[11])-vv for q,vv in zip(V,TV)];print('REFLECTION_PLANE_RESIDUAL_TERMS',[len(a)for a in res]);print('SPRIME_FPRIME_RPRIME',str(TV[4]),str(TV[5]),str(TV[11]));Path('work/4027_t_axis_family_reflection.json').write_text(json.dumps({'plane_invariant':not any(res),'image_s':str(TV[4]),'image_f':str(TV[5]),'image_r':str(TV[11]),'plane_residuals':list(map(str,res))},indent=2)+'\n')
