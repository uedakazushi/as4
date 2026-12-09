from pathlib import Path
import sys,json,time,sympy as S
sys.path.insert(0,'code');from diagonal_projective_candidate_models import construct
from exact_iterated_quadratic_algebra import full_norm
n,h=S.symbols('n h');D=S.Poly((n*n-1)*(n-3)*(3*n-5)*(n-5)*(n-7)*(2*n+3)*(n*n-2*n-7)*(2*n*n-n+1),n).sqf_part().monic();records=[]
def reduced_support(expr,branch):
 num,den=S.cancel(expr).as_numer_denom();a=num if branch=='h1' else S.resultant(h*h+(1-n)*h+1,num,h);b=den if branch=='h1' else S.resultant(h*h+(1-n)*h+1,den,h);A=S.Poly(a,n).sqf_part().monic();B=S.Poly(b,n).sqf_part().monic();return A.exquo(A.gcd(D)),B.exquo(B.gcd(D)),str(S.factor(a)),str(S.factor(b))
for branch in ['h1','quadratic']:
 model=construct(Path.cwd(),branch);B,H,F=model['B'],model['H'],model['F'];param=B.parameters[0];A,b,c=model['conic_coefficients_B'];lam=model['discriminant_scale_B'];assert F(H.generator)==(2*F(H(c))*model['V'][11]+F(H(b)))/F(H(lam));assert model['f']==F.generator
 vals={'H_discriminant':H.square,'F_discriminant_norm':full_norm(model['f']),'h1_gJ_fixed_obstruction' if branch=='h1' else 'quad_J_fixed_obstruction':full_norm(2*model['V'][11]-4*(model['n']-2)) if branch=='h1' else full_norm(model['h']-1/model['h'])};checks={}
 for key,value in vals.items():
  expr=B.to_sympy(value).subs(param,n if branch=='h1' else h);rnum,rden,num,den=reduced_support(expr,branch);print('RAMIFICATION_SUPPORT',branch,key,expr,rnum.as_expr(),rden.as_expr(),flush=True);assert rden.as_expr()==1
  if key=='H_discriminant' and branch=='quadratic':assert rnum==S.Poly(2*n*n+n-5,n).monic()
  else:assert rnum.as_expr()==1
  checks[key]={'expression':str(S.factor(expr)),'numerator_norm_to_n':num,'denominator_norm_to_n':den,'remaining_support_outside_degree11_exceptions':str(rnum.as_expr())}
 records.append({'branch':branch,'all_candidate_extension_generators_recovered_from_original_projective_coordinates':True,'checks':checks})
report={'status':'PASS_DIAGONAL_CANDIDATE_GENERATOR_RECOVERY_AND_ONLY_REMAINING_RAMIFICATION_QUADRATIC_COLLISION','records':records,'remaining_nonreduced_coefficients_on_degree11_open':'2n²+n−5=0','other_coefficients_on_degree11_open_reduced_length':12};Path('work/4717_diagonal_ramification_support.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],flush=True)
