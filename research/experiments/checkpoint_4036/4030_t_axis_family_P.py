from pathlib import Path
import json,itertools,functools,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();D=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());F=json.loads(Path('work/4025_t_axis_family_simplified.json').read_text());pc=fmpq_mpoly_ctx.get(('x','y','t'));C=fmpq_mpoly_ctx.get(('s','f','t'));s,f,t=C.gens();z=C.constant(0);V=[fmpq_mpoly(ss,C)for ss in F['coordinates_if_remainder_zero']];CC=[[z]*6 for _ in range(6)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 if i<6 and j<6:
  q=sum((fmpq_mpoly(co,pc).compose(z,z,t)*V[k]for k,co in enumerate(row)if co!='0'),z);CC[i][j]=q;CC[j][i]=-q
@functools.cache
def pf(ix):
 if not ix:return C.constant(1)
 return sum(((-1 if j%2==0 else 1)*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),z)
P=pf(tuple(range(6)));print('PROJECTIVE_P_AFFINE',P,flush=True);import sympy as S
ss,ff,tt,rr,U,ww=S.symbols('s f t r U w');qq=S.Poly(S.sympify(str(P).replace('^','**'),locals={'s':ss,'f':ff,'t':tt}),ss,ff);hom=S.expand(sum(c*ss**e[0]*ff**e[1]*rr**(3-sum(e))for e,c in qq.terms()));diag=S.factor(hom.subs({ss:(U-tt*ff)/2,rr:ww-2*U}));print('PROJECTIVE_P_J_DIAGONAL',diag,flush=True);rel=(tt*tt-6)*ff*ff+2*tt*ff*ww-2*ww*ww;rem=S.rem(S.Poly(S.expand(diag),U),S.Poly(U*U-rel/3,U)).as_expr();print('PROJECTIVE_P_MOD_Q1',S.factor(rem),flush=True);B=(tt*tt-7)*ww*ww+tt*(2*tt*tt-5)*ff*ww+(tt**4-7*tt*tt+9)*ff*ff;coeff=S.factor(rem/U);norm=S.factor(S.resultant(coeff.subs(ff,1),B.subs(ff,1),ww));print('CLASS_P_RESIDUE_NORM',norm,flush=True);rep={'P_affine':str(P),'P_projective':str(hom),'P_diagonal':str(diag),'P_mod_q1':str(S.factor(rem)),'class_factor_norm':str(norm),'seconds':time.monotonic()-st};Path('work/4030_t_axis_family_P.json').write_text(json.dumps(rep,indent=2)+'\n')
