from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
D=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());src=fmpq_mpoly_ctx.get(('hh','x','y','t','v4','v5'));C=fmpq_mpoly_ctx.get(('s','f','t'));s,f,t=C.gens();z=C.constant(0);o=C.constant(1)
def ev(ss):return fmpq_mpoly(ss,src).compose(o,z,z,t,s,f)
q=[ev(ss)for ss in D['quadrics']];den=ev(D['auxiliary_denominator']);num=[ev(ss)for ss in D['auxiliary_numerators']];aux=[]
for n in num:
 a,r=divmod(n,den);assert not r;aux.append(a)
u,g,j=aux;vv=[z]*12;vv[4]=s;vv[5]=f;vv[7]=g;vv[9]=j;vv[11]=o;vv[1]=2*(-2*s-t*f+u);vv[3]=-2*s-2*u;vv[6]=t*f-u;vv[8]=u;Lsrc=fmpq_mpoly_ctx.get(('x','y','t'));co=[[fmpq_mpoly(ss,Lsrc).compose(z,z,t)for ss in row]for row in D['linear_rows']];nv=-sum((co[0][k]*vv[k]for k in range(12)if k!=0),z);v0,r=divmod(nv,co[0][0]);print('V0_DIVISION_REMAINDER',r,flush=True);vv[0]=v0;vv[2]=-fmpq(3,2)*sum((co[1][k]*vv[k]for k in range(12)if k!=2),z);vv[10]=-sum((co[2][k]*vv[k]for k in range(12)if k!=10),z);rep={'h':1,'x':0,'y':0,'quadrics':list(map(str,q)),'auxiliary_denominator':str(den),'auxiliary_coordinates':list(map(str,aux)),'V0_formal_polynomial_remainder':str(r),'coordinates_if_remainder_zero':list(map(str,vv))};Path('work/4025_t_axis_family_simplified.json').write_text(json.dumps(rep,indent=2)+'\n');print(rep)
