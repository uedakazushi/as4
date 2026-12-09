from pathlib import Path
import json,time
from flint import fmpq,fmpq_poly,nmod_poly
st=time.monotonic();co=list(map(fmpq,json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_other_s_uniform_Koszul_literals.json'))['localization_D_coefficients']));D=fmpq_poly(co);a,b=fmpq(1273,23),fmpq(900,23);assert a*a-2*b*b==1;ma,mb=fmpq(1),fmpq(0);aa=[];bb=[]
for c in co:aa.append(c*ma);bb.append(c*mb);ma,mb=ma*a+2*mb*b,ma*b+mb*a
A,B=fmpq_poly(aa),fmpq_poly(bb);N=A*A-2*B*B;assert N.degree()==442;E=D.gcd(N);E=E/E.leading_coefficient();assert E.gcd(E.derivative()).degree()==0;assert not D%E and not N%E;F,G=D//E,N//E;assert F.gcd(G).degree()==0;witness=None
for p in [1009,1049,65537,1000000007]:
 try:
  cv=lambda c:int(c.numerator)*pow(int(c.denominator),-1,p)%p;fp=nmod_poly([cv(c)for c in F.coeffs()],p);gp=nmod_poly([cv(c)for c in G.coeffs()],p)
  if fp.degree()!=F.degree()or gp.degree()!=G.degree():continue
  res=int(fp.resultant(gp))
  if res:witness={'prime':p,'nonzero_modular_resultant_of_exact_cofactors':res,'degrees':[F.degree(),G.degree()]};break
 except ValueError:continue
assert witness
report={'status':'PASS_EXACT_QQ_TWO_CHART_AS_OPEN_COVER','original_D_degree':D.degree(),'norm_transformed_D_degree':N.degree(),'common_squarefree_E_degree':E.degree(),'E_coefficients':list(map(str,E.coeffs())),'norm_identity':'N(z)=D(m_r*z)*D(m_-r*z),m_r=(1273+900r)/23,m_r*m_-r=1','D_and_norm_divisible_by_E_exact_QQ':True,'exact_cofactors_coprime_positive_witness':witness,'outside_E_at_least_one_of_source_D_or_both_reflected_D_is_nonzero':True,'closed_AS_inference_requires_actual_J_and_parent718':True,'seconds':time.monotonic()-st};Path('work/4972_other_s_exact_two_chart_QQ_cover_verified.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'Edegree',E.degree(),'positiveRes',witness,report['seconds'],flush=True)
