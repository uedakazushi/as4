"""Exact generic filtrations and complete-fiber local norm-unit minor covers.

Finite-field ZERO checks never supply characteristic-zero rank upper bounds.
Those bounds are replayed over the generic function fields first; positive
full norms then certify Cramer bases locally at the recorded QQ irreducibles.
"""
from pathlib import Path
import json,time,contextlib
import sympy as S
from flint import fmpq,fmpq_poly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction,NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from diagonal_projective_candidate_models import construct
from apolar_finite_filtration_basis_trace import certify,NonUnitPivotError
from finite_split_fiber_product import Product

def encode(v):
 if isinstance(v,GaussianMultivariateFraction):return {'real':[[int(ex[0]),str(c)] for ex,c in v.real.to_dict().items()],'imag':[[int(ex[0]),str(c)] for ex,c in v.imag.to_dict().items()],'den':[[int(ex[0]),str(c)] for ex,c in v.den.to_dict().items()]}
 return [encode(v.a),encode(v.b)]

def decode(v,F):
 if isinstance(F,GaussianMultivariateFunctionField):
  def p(entries):return F.context.from_dict({(int(ex),):fmpq(c) for ex,c in entries})
  return GaussianMultivariateFraction(F,p(v['real']),p(v['imag']),p(v['den']))
 return F(decode(v[0],F.base))+F.generator*F(decode(v[1],F.base))

def qmod(c,p):
 c=fmpq(c);return int(c.numerator)*pow(int(c.denominator)%p,-1,p)%p

def ev(v,at,roots,p):
 if isinstance(v,dict):
  def pol(es):return sum(qmod(c,p)*pow(at,int(ex),p) for ex,c in es)%p
  return (pol(v['real'])+roots[0]*pol(v['imag']))*pow(pol(v['den']),-1,p)%p
 return (ev(v[0],at,roots[:-1],p)+roots[-1]*ev(v[1],at,roots[:-1],p))%p

def depth(v):return 0 if isinstance(v,dict) else 1+depth(v[0])

def factor_keys(polynomial):
 assert polynomial
 return {tuple(map(str,(g/g.leading_coefficient()).coeffs())) for g,e in polynomial.factor()[1] if g.degree()>0}

def replay_generic_branch(root,record,ref):
 st=time.monotonic();model=construct(root,record['branch']);B,H,F=model['B'],model['H'],model['F'];assert H.square==decode(record['s_discriminant'],B) and F.square==decode(record['f_square'],H);Q=F if record['auxiliary_square'] is None else IteratedQuadraticAlgebra(F,decode(record['auxiliary_square'],F));points=[[decode(v,Q) for v in row] for row in record['points']];prime,at,im,km,fm,qm=record['embedding'];assert S.isprime(prime) and (im*im+1)%prime==0
 def sample_level(v,roots):return ev(encode(v),at,roots,prime)
 assert km*km%prime==sample_level(H.square,[im]) and fm*fm%prime==sample_level(F.square,[im,km]);roots=[im,km,fm]
 if Q is not F:assert qm*qm%prime==sample_level(Q.square,roots);roots.append(qm)
 def sample(v):return sample_level(v,roots)
 spaces={int(j):[points[k] for k in ids] for j,ids in ref['ideal_point_subsets'].items()};table={int(j):tuple(v) for j,v in ref['filtration'].items()};result=certify([Q(v) for v in model['tensor']],Q,sample,prime,spaces,points,table,int(ref['full']));norms=result.pop('pivot_norms');assert json.loads(json.dumps(result))==record['filtration'] and len(norms)==197;fullnorms=[full_norm(v) for v in norms];assert all(fullnorms) and fullnorms==[decode(v,B) for v in record['full_pivot_norms']]
 denominators={};numerators={}
 def walk(v):
  if isinstance(v,GaussianMultivariateFraction):denominators[str(v.den)]=v.den
  else:walk(v.a);walk(v.b)
 for v in [H.square,F.square,model['P'],model['s'],model['f'],model['normalization_scale']]+model['V']+model['tensor']+[v for row in points for v in row]+norms:walk(v)
 if Q is not F:walk(Q.square)
 for v in fullnorms+[full_norm(model[k]) for k in ['P','s','f','normalization_scale']]:numerators[str(v.real*v.real+v.imag*v.imag)]=v.real*v.real+v.imag*v.imag;walk(v)
 factors=set()
 for pol in list(denominators.values())+list(numerators.values()):
  d=pol.to_dict();degree=max(ex[0] for ex in d);factors|=factor_keys(fmpq_poly([d.get((j,),0) for j in range(degree+1)]))
 assert factors=={tuple(g) for g in record['localization_factors']};report={'branch':record['branch'],'fresh_all_original_C_borderPf_linears_and256_tensor_coefficients':True,'generic_finite_filtration':result,'full_nonzero_pivot_norms':197,'localization_factors':[list(g) for g in sorted(factors)],'squarefree_degree':sum(len(g)-1 for g in factors),'seconds':time.monotonic()-st};print('PASS_GENERIC_PROJECTIVE_DIAGONAL_FINITE_KOSZUL_AND_EXACT_LOCALIZATION',record['branch'],report['squarefree_degree'],time.monotonic()-st,flush=True)
 return report,model

def replay_local_cover(root,record,local,generic_report,model,ref):
 branch=record['branch'];assert local['branch']==branch;g=fmpq_poly(list(map(fmpq,local['irreducible_parameter_factor'])));ff=g.factor()[1];assert len(ff)==1 and ff[0][0].degree()==g.degree() and ff[0][1]==1;prime,at=local['prime'],local['parameter_root'];assert S.isprime(prime) and prime%4==1 and sum(qmod(c,prime)*pow(at,j,prime) for j,c in enumerate(g.coeffs()))%prime==0;roots=local['all_split_embedding_roots']
 def rr(d):
  r=list(map(int,S.sqrt_mod(d%prime,prime,all_roots=True)))
  if r==[0]:r=[0,0]
  assert len(r)==2;return r
 expected=[]
 for im in rr(-1):
  for km in rr(ev(record['s_discriminant'],at,[im],prime)):
   for fm in rr(ev(record['f_square'],at,[im,km],prime)):
    if record['auxiliary_square'] is None:expected.append([im,km,fm])
    else:
     for qm in rr(ev(record['auxiliary_square'],at,[im,km,fm],prime)):expected.append([im,km,fm,qm])
 assert roots==expected and len(roots)==(8 if record['auxiliary_square'] is None else 16)
 def scalar(v,e):return ev(v,at,e[:depth(v)+1],prime)
 # Every actual projective coordinate is regular, not only the tensor image.
 for v in map(encode,model['V']):
  for e in roots:scalar(v,e)
 for v in map(encode,[full_norm(model[k]) for k in ['P','f','normalization_scale']]):assert all(scalar(v,e) for e in roots)
 assert branch=='h1' or at%prime
 field=Product(prime,len(roots));images=lambda v:field.vec([scalar(v,e) for e in roots]);points=[[images(v) for v in row] for row in record['points']];spaces={int(j):[points[k] for k in ids] for j,ids in ref['ideal_point_subsets'].items()};table={int(j):tuple(v) for j,v in ref['filtration'].items()}
 def unit(value):
  if not value:raise NonUnitPivotError('norm vanishes in complete split fiber')
 result=certify([images(encode(v)) for v in model['tensor']],field,lambda v:v.v[0],prime,spaces,points,table,int(ref['full']),unit_callback=unit,unit_pivot_search=True);norms=result.pop('pivot_norms');assert json.loads(json.dumps(result))==local['finite_filtration'] and result['basis_trace']==generic_report['generic_finite_filtration']['basis_trace'];assert len(norms)==197 and norms==local['full_norm_unit_minor_values'] and all(norms);print('PASS_LOCAL_COMPLETE_FIBER_197_UNIT_NORMS_AND154_GENERIC_RANKS',branch,g.degree(),prime,at,flush=True)
 return {'branch':branch,'parameter_factor':local['irreducible_parameter_factor'],'prime':prime,'root':at,'all_embedding_count':len(roots),'unit_norms':197,'generic_basis_ranks_matched':154,'all_original_V_coordinates_regular':True}
