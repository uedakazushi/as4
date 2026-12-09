from pathlib import Path
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mpoly_ctx,nmod_poly,fmpz_mod_poly_ctx,fq_default_ctx,fq_default_poly_ctx
import json,math,time
start=time.monotonic();inp=json.load(open('work/7818_frozen_generic_L_denominator_S21_division.json'));qc=fmpq_mpoly_ctx.get(('k','tau'));D=fmpq_mpoly(inp['records'][0]['remaining_denominator'],qc);co=D.to_dict();den=math.lcm(*(int(q.denominator)for q in co.values()));ints={(int(i),int(j)):int(q.numerator)*(den//int(q.denominator))for(i,j),q in co.items()};g=math.gcd(*(abs(n)for n in ints.values()));ints={e:n//g for e,n in ints.items()};rev={(39-i,j):n for(i,j),n in ints.items()}
p=1009;nc=nmod_mpoly_ctx.get(('k','tau'),p);A=nc.from_dict({e:n%p for e,n in ints.items()});B=nc.from_dict({e:n%p for e,n in rev.items()});res=A.resultant(B,'tau');v=[0]*(int(res.degrees()[0])+1)
for(i,j),n in res.to_dict().items():assert not j;v[int(i)]=int(n)
R=nmod_poly(v,p);unit,factors=R.factor();product=nmod_poly([int(unit)],p)
for f,m in factors:product*=f**m
assert product==R
Path('work/8058_GF_resultant_factorization_p1009.json').write_text(json.dumps(dict(p=p,unit=int(unit),factors=[dict(degree=int(f.degree()),multiplicity=m,coefficients=[int(n)for n in f.coeffs()])for f,m in factors]),indent=2)+'\n')
records=[];point=None
for f,m in sorted(factors,key=lambda x:x[0].degree()):
 degree=int(f.degree())
 if degree==1:continue
 print('EXTENSION_FACTOR_START',degree,time.monotonic()-start,flush=True)
 field=fq_default_ctx(modulus=fmpz_mod_poly_ctx(p)([int(n)for n in f.coeffs()]),fq_type='FQ_NMOD');pc=fq_default_poly_ctx(field);alpha=field.gen();ap=[alpha**i for i in range(40)]
 def eval_k(poly,dx=0,dy=0):
  coeff=[field(0)for _ in range(40)]
  for(i,j),n in poly.items():
   if i<dx or j<dy:continue
   if dx:n*=i
   if dy:n*=j
   coeff[j-dy]+=field(n%p)*ap[i-dx]
  return pc(coeff)
 U=eval_k(ints);V=eval_k(rev);G=U.gcd(V);record=dict(degree=degree,common_tau_polynomial_degree=int(G.degree()));records.append(record)
 if G.degree()!=1:continue
 beta=-G[0]/G[1]
 assert U(beta)==V(beta)==0
 values=[alpha,beta,beta-2,beta-4,alpha**2-alpha*beta+2*alpha+1,alpha-1,alpha+1,(alpha+5)*beta-6*alpha+6,(5*alpha+1)*beta+6*alpha-6,alpha-2,2*alpha-1,alpha-8,8*alpha-1,alpha-3,3*alpha-1,alpha-5,5*alpha-1,alpha+2,2*alpha+1,alpha+5,5*alpha+1]
 record['zero_S21_factor_indices']=[i for i,a in enumerate(values)if not a]
 if not all(values):print('EXTENSION_POINT_ON_KNOWN_BOUNDARY',degree,record['zero_S21_factor_indices'],flush=True);continue
 jac=[[eval_k(poly,dx=1)(beta),eval_k(poly,dy=1)(beta)]for poly in [ints,rev]];det=jac[0][0]*jac[1][1]-jac[0][1]*jac[1][0];record['jacobian_nonzero']=bool(det)
 if not det:continue
 serial=lambda a:[int(n)for n in a.to_list()]
 point=dict(p=p,extension_degree=degree,irreducible_k_polynomial=[int(n)for n in f.coeffs()],tau_coordinates=serial(beta),all21_factor_coordinates=[serial(a)for a in values],jacobian_coordinates=[[serial(a)for a in row]for row in jac],jacobian_determinant_coordinates=serial(det),primitive_D_integer_terms=[[i,j,str(n)]for(i,j),n in ints.items()],reciprocal_D_integer_terms=[[i,j,str(n)]for(i,j),n in rev.items()])
 break
result=dict(status='SIMPLE_EXTENSION_FIELD_COMMON_DENOMINATOR_POINT_OUTSIDE_ALL_S21_FACTORS_HENSEL_PROOF_PENDING'if point else'NO_SIMPLE_EXTENSION_POINT_FOUND',point=point,factor_records=records,seconds=time.monotonic()-start,char0_unit_ideal_obstruction_requires_independent_verification_and_Hensel_argument=True,original_AS_or_module_counterexample_claim=False)
Path('work/8058_extension_common_denominator_point.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],None if point is None else point['extension_degree'],time.monotonic()-start,flush=True)
