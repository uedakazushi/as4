"""Original Pfaffian exclusion on the triple-root marked polynomial chart.

This chart extends the generic h=1 construction to x=y=3 by polynomial
cancellation. No claim that it exhausts original closed candidates is made.
"""
from pathlib import Path
import json,time,itertools,functools
import sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from scalar_quarter_fixed_projection_kernel import RIGHT

def verify_triple_cubic_marked_chart(root):
 st=time.monotonic();d=json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());ss,ff,tt=S.symbols('s f t');F=GaussianMultivariateFunctionField(ss,ff,tt);ctx=F.context;s,f,t=map(F,[ss,ff,tt]);z,o=F.zero,F.one;cp=ctx.constant
 lc=fmpq_mpoly_ctx.get(('hh','v4','v5','x','y','t'));pc=fmpq_mpoly_ctx.get(('x','y','t'));sc=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'));sub=[cp(1),ctx.gens()[0],ctx.gens()[1],cp(3),cp(3),ctx.gens()[2]]
 def pull(v,C,images):return GaussianMultivariateFraction(F,fmpq_mpoly(v,C).compose(*images),cp(0),cp(1),False)
 den=pull(d['auxiliary_denominator'],lc,sub);assert den==2*(t*t-10)/15;aux=[pull(v,lc,sub)/den for v in d['auxiliary_numerators']];u,g,j=aux
 V=[z]*12;V[4]=s;V[5]=f;V[7]=g;V[9]=j;V[11]=o;V[1]=2*(s-t*f+u);V[3]=s-2*u;V[6]=t*f-u;V[8]=u
 for k,row in zip(d['linear_solved_coordinates'],d['linear_rows']):
  co=[pull(a,pc,[cp(3),cp(3),ctx.gens()[2]])for a in row];V[k]=-sum((co[a]*V[a]for a in range(12)if a!=k),z)/co[k]
 expected=[-2*s*t-f*t*t+t/2,3*s/2-f*t+o/4,-f*t*t,3*s/2-f*t-o/4,s,f,s/4+f*t/2-o/8,s*t+f*t*t/2+f-t/4,-s/4+f*t/2+o/8,s*t+f*t*t/2+f,t/2,o]
 assert V==expected and all(v.den==cp(1)and not v.imag for v in V)
 # Every resulting polynomial is used as the actual source at t²=10 also;
 # the rational auxiliary display is not evaluated at its zero denominator.
 N=[[pull(v,pc,[cp(3),cp(3),ctx.gens()[2]])for v in row]for row in d['global_kernel_numerator']];C=[[z]*12 for _ in range(12)]
 for row,(a,b)in enumerate(itertools.combinations(range(12),2)):C[a][b]=sum((N[row][k]*V[k]for k in range(12)),z);C[b][a]=-C[a][b]
 @functools.cache
 def pf(ix):
  if not ix:return o
  return sum(((-1 if a%2==0 else 1)*C[ix[0]][ix[a]]*pf(ix[1:a]+ix[a+1:])for a in range(1,len(ix))),z)
 P=pf(tuple(range(6)));tails=list(itertools.combinations(range(6,12),2));phis=[pf(tuple(range(6))+pair)for pair in tails];qs=[pull(v,sc,[ctx.gens()[0],ctx.gens()[1],cp(1),cp(3),ctx.gens()[2]])for v in d['quadrics']]
 delta=2*s-o;a=t*t-4;ell=f*t+2*s;assert qs==[delta*delta/2,z];assert P==-delta*delta*a*ell/8
 assert tails[0]==(6,7)and tails[5]==(7,8)
 assert phis[0]==-delta*delta*a*(4*f*f*a+delta*ell)/64 and phis[5]==f*f*delta*delta*a*a/16
 assert delta*P==8*(phis[0]+phis[5]);assert P**3+8*a*ell*(phis[0]+phis[5])**2==z
 # The source is a genuinely cyclic tensor in the original Gaussian frame.
 ii=F(S.I);L=[[z]*12 for _ in range(16)]
 for n,entries in enumerate([[(1,o/2),(4,o/2)],[(3,o/2),(12,o/2)],[(7,o/2),(13,o/2),(0,-o)],[(11,o/2),(14,o/2)],[(15,o),(2,-o/2),(8,-o/2)],[(5,o),(10,o),(0,3*o),(2,3*o/2),(8,3*o/2),(6,t/2),(9,t/2)]]):
  for at,co in entries:L[at][n]=co
 for n,(aa,b)in enumerate(itertools.combinations(range(4),2)):L[4*aa+b][n+6]=ii;L[4*b+aa][n+6]=-ii
 LC=[[sum((co*C[k][j]for k,co in enumerate(row)if co),z)for j in range(12)]for row in L];W=[sum((co*L[b][k]for k,co in enumerate(LC[aa])if co),z)for aa in range(16)for b in range(16)];assert all(W[RIGHT[j]]==-ii*W[j]for j in range(256))
 return {'status':'PASS_TRIPLE_CUBIC_MARKED_POLYNOMIAL_CHART_ALL_CLOSED_PUNIT_RANK6_EMPTY_BY_ORIGINAL_PFAFFIAN_NILPOTENCE','all12_polynomial_coordinates_from_fresh_generic_auxiliary_cancellation':True,'all256_original_cyclic_components':True,'all15_original_border_Pfaffians_rebuilt':True,'principal_P':'-(2*s-1)^2*(t^2-4)*(f*t+2*s)/8','key_border_tails':[[6,7],[7,8]],'exact_nilpotence_identity':'P^3+8*(t^2-4)*(f*t+2*s)*(Phi_67+Phi_78)^2=0','all_closed_polynomial_parameters_s_f_t':True,'extends_polynomial_display_at_t_squared_10':True,'exhausts_all_original_x_y_3_candidates':False,'full_AS4_complete':False,'seconds':time.monotonic()-st}
