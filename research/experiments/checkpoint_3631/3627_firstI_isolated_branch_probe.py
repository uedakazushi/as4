from pathlib import Path
import json,time,sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly
st=time.monotonic();D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_four_sheet_monodromy.json'));ctx=fmpq_mpoly_ctx.get(('h','t','z'),ordering='lex');h,t,z=ctx.gens();one=ctx.constant(1);src=fmpq_mpoly_ctx.get(('hh','y','t','z'),ordering='lex');C=fmpq_mpoly(D['pencil_cubic'],src).compose(h,ctx.constant(0),t,z);co=[ctx.constant(0)for i in range(4)]
for m,c in C.to_dict().items():co[m[2]]+=ctx.from_dict({m[:2]+(0,):c})
d,c,b,a=co;disc=b*b*c*c-4*a*c**3-4*b**3*d-27*a*a*d*d+18*a*b*c*d;relation=h*h+2*h+one/2;r=disc%relation
# Norm from the other two cubic h roots.
A=ctx.constant(0);B=ctx.constant(0)
for m,c in r.to_dict().items():
 assert m[0]<2
 q=ctx.from_dict({(0,m[1],0):c})
 if m[0]:A+=q
 else:B+=q
norm=B*B-2*A*B+A*A/2
uc=fmpq_mpoly_ctx.get(('t',),ordering='lex');sf=fmpq_mpoly(D['discriminant_squarefree_part'],uc)
def univ(p):
 dd=p.to_dict();assert all(m[0]==m[2]==0 for m in dd);return fmpq_poly([dd.get((0,j,0),0)for j in range(1+max((m[1]for m in dd),default=0))])
u=fmpq_poly([sf.to_dict().get((j,),0)for j in range(9)]);nn=univ(norm);print('OTHER_DISC_NORM_DEG',nn.degree(),'GCD_D8',str(u.gcd(nn)),flush=True)
# Fresh actual quartic eliminant at h=2,y=0.
P=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));s,f,hh,y,tt=S.symbols('v4 v5 hh y t');qs=[S.sympify(q).subs({hh:2,y:0}).expand()for q in P['quadrics']];F=S.Poly(S.resultant(*qs,f),s,tt).primitive()[1].as_expr();print('QUARTIC',F,flush=True);fd=S.factor(S.discriminant(F,s));print('QUARTIC_DISC',fd,flush=True);print('QUARTIC_LC',S.factor(S.Poly(F,s).LC()),flush=True)
R={'status':'EXACT_QQ_ISOLATED_BRANCH_DISCOVERY_NOT_YET_THEOREM','other_h_relation':str(relation),'other_blocks_pencil_discriminant_norm':str(norm),'other_blocks_norm_degree':nn.degree(),'D8_gcd_other_norm':str(u.gcd(nn)),'quartic_eliminant_h2_y0':str(F),'quartic_discriminant':str(fd),'quartic_leading_coefficient':str(S.factor(S.Poly(F,s).LC())),'seconds':time.monotonic()-st};Path('work/3627_isolated_branch_report.json').write_text(json.dumps(R,indent=2)+'\n')
