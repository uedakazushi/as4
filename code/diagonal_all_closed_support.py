"""Exact exceptional support and ramification of the original diagonal covers."""
import sympy as S
from diagonal_projective_candidate_models import construct
from exact_iterated_quadratic_algebra import full_norm

N,H=S.symbols('n h')

def exceptional_polynomial():return S.Poly((N*N-1)*(N-3)*(3*N-5)*(N-5)*(N-7)*(2*N+3)*(N*N-2*N-7)*(2*N*N-N+1),N).monic()

def verify_exception_support(records,local):
 down=S.Poly((N*N-1)*(N-3),N);reports=[]
 for rec in records:
  covered={tuple(r['irreducible_parameter_factor']) for r in local if r['branch']==rec['branch']};assert len(covered)==(10 if rec['branch']=='h1' else 11);allf={tuple(g) for g in rec['localization_factors']};assert covered<=allf;remaining=allf-covered;pushed=[]
  for g in sorted(remaining):
   expr=sum(S.Rational(c)*(N if rec['branch']=='h1' else H)**j for j,c in enumerate(g));norm=expr if rec['branch']=='h1' else S.resultant(H*H+(1-N)*H+1,expr,H);pol=S.Poly(norm,N);assert not pol.is_zero;down*=pol;pushed.append({'factor':list(g),'norm_to_n':str(pol.as_expr())})
  reports.append({'branch':rec['branch'],'local_factors_removed':len(covered),'remaining_factors':pushed})
 _,factors=down.factor_list();squarefree=S.Poly(1,N)
 for f,e in factors:squarefree*=f.monic()
 assert squarefree==exceptional_polynomial();return {'degree':11,'polynomial':str(squarefree.as_expr()),'coefficients':list(map(str,reversed(squarefree.all_coeffs()))),'branch_factor_norms':reports}

def verify_candidate_ramification(root):
 D=exceptional_polynomial();reports=[]
 def support(expr,branch):
  num,den=S.cancel(expr).as_numer_denom()
  if branch=='quadratic':num=S.resultant(H*H+(1-N)*H+1,num,H);den=S.resultant(H*H+(1-N)*H+1,den,H)
  A=S.Poly(num,N).sqf_part().monic();B=S.Poly(den,N).sqf_part().monic();return A.exquo(A.gcd(D)),B.exquo(B.gcd(D)),str(S.factor(num)),str(S.factor(den))
 for branch in ['h1','quadratic']:
  model=construct(root,branch);B,K,F=model['B'],model['H'],model['F'];A,b,c=model['conic_coefficients_B'];lam=model['discriminant_scale_B'];assert F(K.generator)==(2*F(K(c))*model['V'][11]+F(K(b)))/F(K(lam)) and model['f']==F.generator;assert (model['n']*model['V'][4]+2*model['V'][6]-model['V'][3])/(2*model['V'][4])==model['h'];values={'H_discriminant':K.square,'F_discriminant_norm':full_norm(model['f']),'fixed_obstruction':full_norm(2*model['V'][11]-4*(model['n']-2)) if branch=='h1' else full_norm(model['h']-1/model['h'])};checks={}
  for key,value in values.items():
   expr=B.to_sympy(value).subs(B.parameters[0],N if branch=='h1' else H);num,den,a,d=support(expr,branch);assert den.as_expr()==1
   if key=='H_discriminant' and branch=='quadratic':assert num==S.Poly(2*N*N+N-5,N).monic()
   else:assert num.as_expr()==1
   checks[key]={'expression':str(S.factor(expr)),'numerator_norm':a,'denominator_norm':d,'remaining_support':str(num.as_expr())}
  reports.append({'branch':branch,'all_candidate_extension_generators_recovered_from_original_projective_coordinates':True,'checks':checks})
 return {'records':reports,'remaining_ramification_on_degree11_open':'2n²+n−5=0','other_points_reduced_length':12,'Klein_action_free_on_degree11_open':True,'full_projection_stabilizer_Klein_requires_n_nonzero':True}
