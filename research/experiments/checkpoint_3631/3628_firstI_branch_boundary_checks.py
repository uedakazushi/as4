from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly
D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_four_sheet_monodromy.json'));ctx=fmpq_mpoly_ctx.get(('h','t'),ordering='lex');h,t=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1);rel=h*h+2*h+one/2;src=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'),ordering='lex');parent=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));mat=[]
for q in parent['quadrics']:
 v={}
 for m,c in fmpq_mpoly(q,src).to_dict().items():
  if m[3]:continue
  v[m[:2]]=v.get(m[:2],zero)+ctx.from_dict({(m[2],m[4]):c})
 mat.append(v)
a,b,c=[mat[0].get(m,zero)for m in [(2,0),(1,1),(0,2)]];d,e,f=[mat[1].get(m,zero)for m in [(2,0),(1,1),(0,2)]];infty=(a*f-c*d)**2-(a*e-b*d)*(b*f-c*e)
def norm(p):
 r=p%rel;aa=zero;bb=zero
 for m,c in r.to_dict().items():
  assert m[0]<2
  q=ctx.from_dict({(0,m[1]):c})
  if m[0]:aa+=q
  else:bb+=q
 return bb*bb-2*aa*bb+aa*aa/2
def uv(p):
 dd=p.to_dict();assert all(m[0]==0 for m in dd);return fmpq_poly([dd.get((0,i),0)for i in range(max((m[1]for m in dd),default=0)+1)])
U=fmpq_mpoly_ctx.get(('t',),ordering='lex');sf=fmpq_mpoly(D['discriminant_squarefree_part'],U);D8=fmpq_poly([sf.to_dict().get((i,),0)for i in range(9)]);checks={'h2_infinity_resultant':infty.compose(2*one,t),'other_h_infinity_resultant_norm':norm(infty)}
# q1 nondegenerate and determinant-prefactor nonzero at all branches ensures the usual pencil criterion.
Csrc=fmpq_mpoly_ctx.get(('hh','y','t','z'),ordering='lex');C=fmpq_mpoly(D['pencil_cubic'],Csrc);lc=zero
for m,c in C.to_dict().items():
 if m[1]==0 and m[3]==3:lc+=ctx.from_dict({(m[0],m[2]):c})
checks['other_h_pencil_leading_coefficient_norm']=norm(lc);pref=h**4*(t-2)*(t+2)*h*(2*h**3+1);checks['h2_pencil_prefactor']=pref.compose(2*one,t);checks['other_h_pencil_prefactor_norm']=norm(pref)
report={}
for k,p in checks.items():
 u=uv(p);g,aa,bb=D8.xgcd(u);assert g==1
 report[k]={'polynomial':str(p),'gcd_D8':'1','degree':u.degree(),'Bezout_D8':str(aa),'Bezout_polynomial':str(bb)}
print({k:(v['degree'],v['gcd_D8'])for k,v in report.items()},flush=True);Path('work/3628_branch_boundary_report.json').write_text(json.dumps(report,indent=2)+'\n')
