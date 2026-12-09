"""Original source identities force two conics after the six derived linears."""
import itertools,json
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly

def small_model_sources(source_data,conic_strings):
 ctx=fmpq_mpoly_ctx.get(('qq','ss','ff','zz'));q,s,f,z=ctx.gens();delta=4*q*(q+1)
 W=[2*delta*f,2*((7*q*q-1)*s+q*q*z),2*q*((5*q*q+6*q-5)*s-q*q*z),delta*s,delta*f,q*((q*q+4*q-3)*s-q*q*z),-(q*q+4*q-3)*s+q*q*z,q*delta*f,delta*z]
 def primitive(poly):
  if not poly:return poly
  groups={}
  for m,c in poly.to_dict().items():groups.setdefault(m[1:],{})[int(m[0])]=c
  h=None
  for cs in groups.values():
   p=fmpq_poly([cs.get(j,fmpq(0))for j in range(max(cs)+1)]);h=p if h is None else h.gcd(p)
  lift=ctx.from_dict({(j,0,0,0):c for j,c in enumerate(h.coeffs())if c});out,rem=divmod(poly,lift);assert not rem;return out
 Q=[primitive(p.compose(q,*W))for p in source_data['Q']];Pf=[primitive(p.compose(q,*W))for p in source_data['Pf']];P=primitive(source_data['P'].compose(q,*W));conics=[primitive(fmpq_mpoly(a,ctx))for a in conic_strings];variables=[s,f,z];mons=[]
 for ts in itertools.combinations_with_replacement(range(3),3):
  m=ctx.constant(1)
  for j in ts:m=m*variables[j]
  mons.append(m)
 sources=[p*m for p in Q for m in mons]+[p*v for p in Pf for v in variables];targets=[P*a for a in conics]
 return {'context':ctx,'sources':sources,'targets':targets,'conics':conics,'P':P,'W':W}

def verify_small_model(source_data,inp):
 data=small_model_sources(source_data,inp['conics']);ctx=data['context'];zero=ctx.constant(0);one=ctx.constant(1);q,s,f,z=ctx.gens();records=[]
 for rec in inp['identities']:
  target=data['targets'][rec['target_index']];den=fmpq_mpoly(rec['common_denominator'],ctx);assert den and all(not any(m[1:])for m in den.to_dict());acc=-den*target
  for key,c in zip(inp['source_basis_keys'],rec['source_numerators']):
   coef=fmpq_mpoly(c,ctx);assert all(not any(m[1:])for m in coef.to_dict());acc=acc+coef*data['sources'][key]
  assert not acc and acc+one;records.append({'target_index':rec['target_index'],'all_original_QQ_q_coefficients_zero':True,'sources':len(inp['source_basis_keys'])})
 c1,c2=data['conics'];boundary=[p.compose(q,s,f,zero)for p in [c1,c2]]
 assert boundary[0]and boundary[1]
 for p,var in zip(boundary,[s,f]):
  quotient,rem=divmod(p,var*var);assert not rem and quotient and all(not any(m[1:])for m in quotient.to_dict())
 return {'status':'PASS_ORIGINAL_P_TIMES_BOTH_MODEL_CONICS_IDENTITIES','identities':records,'no_projective_Zzero_points_from_two_nonzero_square_coefficients':True}
