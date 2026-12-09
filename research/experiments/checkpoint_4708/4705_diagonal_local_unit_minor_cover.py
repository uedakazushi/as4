from pathlib import Path
import sys,json,runpy,contextlib,time,itertools,functools,sympy as S
from flint import fmpq,fmpq_poly,nmod_poly
sys.path.insert(0,'code');sys.path.insert(0,'work')
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from exact_iterated_quadratic_algebra import full_norm
product_api=runpy.run_path('work/4705_local_product_field.py');Product=product_api['Product']
api=runpy.run_path('work/4704_apolar_basis_trace.py');certify=api['certify'];NonUnitPivotError=api['NonUnitPivotError']
construct=runpy.run_path('work/4694_generic_diagonal_projective_model.py')['construct']
st=time.monotonic();records=json.load(open('work/4694_generic_diagonal_projective_filtration.json'));roles=json.load(open('work/4703_diagonal_factor_roles.json'));ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));out=[]
def encode(v):
 if isinstance(v,GaussianMultivariateFraction):return {'real':[[int(ex[0]),str(c)] for ex,c in v.real.to_dict().items()],'imag':[[int(ex[0]),str(c)] for ex,c in v.imag.to_dict().items()],'den':[[int(ex[0]),str(c)] for ex,c in v.den.to_dict().items()]}
 return [encode(v.a),encode(v.b)]
def qmod(c,p):
 c=fmpq(c);return int(c.numerator)*pow(int(c.denominator)%p,-1,p)%p
def ev_base(v,at,im,p):
 def pp(es):return sum(qmod(c,p)*pow(at,int(ex),p) for ex,c in es)%p
 return (pp(v['real'])+im*pp(v['imag']))*pow(pp(v['den']),-1,p)%p
def ev(v,at,roots,p):
 if isinstance(v,dict):return ev_base(v,at,roots[0],p)
 assert len(roots)>=2
 return (ev(v[0],at,roots[:-1],p)+roots[-1]*ev(v[1],at,roots[:-1],p))%p
def depth(v):return 0 if isinstance(v,dict) else 1+depth(v[0])
def sqrtroots(d,p):
 rr=list(map(int,S.sqrt_mod(int(d),p,all_roots=True)))
 if rr==[0]:rr=[0,0]
 if len(rr)!=2:raise ValueError('fiber does not split')
 return rr
for rec in records:
 branch=rec['branch']
 if len(sys.argv)>1 and branch not in sys.argv[1:]:continue
 model=construct(Path.cwd(),branch);tensor=list(map(encode,model['tensor']));units=list(map(encode,[full_norm(model['P']),full_norm(model['f']),full_norm(model['normalization_scale'])]));rr=next(r for r in roles if r['branch']==branch);bad=rr['factor_roles']['matrix_minor_only']
 if branch=='quadratic':bad=[g for g in bad if g!=['1/2','1/2','1']]
 for gi,g in enumerate(bad):
  G=fmpq_poly(list(map(fmpq,g)));fac=G.factor()[1];assert len(fac)==1 and fac[0][0].degree()==G.degree() and fac[0][1]==1;success=False;failures=[]
  for prime in S.primerange(1009,50000):
   prime=int(prime)
   if prime%4!=1:continue
   try:gp=nmod_poly([qmod(c,prime) for c in g],prime);ats=[int(a) for a,e in gp.roots()]
   except (ValueError,ZeroDivisionError):continue
   for at in ats:
    try:
     embeddings=[]
     for im in sqrtroots(-1,prime):
      for k in sqrtroots(ev(rec['s_discriminant'],at,[im],prime),prime):
       for f in sqrtroots(ev(rec['f_square'],at,[im,k],prime),prime):
        if rec['auxiliary_square'] is None:embeddings.append([im,k,f])
        else:
         for q in sqrtroots(ev(rec['auxiliary_square'],at,[im,k,f],prime),prime):embeddings.append([im,k,f,q])
     assert len(embeddings)==(8 if rec['auxiliary_square'] is None else 16)
     # All original model units, including the normalization scale, in every branch.
     for v in units:assert all(ev(v,at,[e[0]],prime) for e in embeddings)
     field=Product(prime,len(embeddings));images=lambda v:field.vec([ev(v,at,e[:depth(v)+1],prime) for e in embeddings]);w=[images(v) for v in tensor];points=[[images(v) for v in row] for row in rec['points']];spaces={int(j):[points[k] for k in ids] for j,ids in ref['ideal_point_subsets'].items()};table={int(j):tuple(v) for j,v in ref['filtration'].items()};sample=lambda v:v.v[0]
    except (ValueError,ZeroDivisionError,AssertionError):continue
    def unit(v):
     if not v:raise NonUnitPivotError('zero norm in complete split fiber')
    try:
     with open('work/4705_latest_finite_colons.txt','w') as log,contextlib.redirect_stdout(log):result=certify(w,field,sample,prime,spaces,points,table,int(ref['full']),unit_callback=unit,unit_pivot_search=True)
    except (NonUnitPivotError,AssertionError,StopIteration,ZeroDivisionError) as exc:
     failures.append([prime,at,type(exc).__name__,str(exc)[:200]]);print('LOCAL_MINOR_ATTEMPT_REJECTED',branch,gi,G.degree(),failures[-1],flush=True)
     if len(failures)>=12:break
     continue
    norms=result.pop('pivot_norms');assert len(norms)==197 and all(norms);report={'branch':branch,'irreducible_parameter_factor':g,'prime':prime,'parameter_root':at,'all_split_embedding_roots':embeddings,'full_norm_unit_minor_values':norms,'finite_filtration':result,'prior_rejected_attempts':failures,'status':'POSITIVE_COMPLETE_SPLIT_FIBER_UNIT_MINORS_GENERIC_RANK_TRACE_COMPARISON_PENDING'};out.append(report);Path('work/4705_diagonal_local_unit_minor_cover.json').write_text(json.dumps(out,separators=(',',':'))+'\n');print('PASS_ALL197_LOCAL_UNIT_MINORS',branch,gi,int(G.degree()),prime,at,'embeddings',len(embeddings),'basis_calls',len(result['basis_trace']),time.monotonic()-st,flush=True);success=True;break
   if success or len(failures)>=12:break
  if not success:raise AssertionError(('NO_COMPLETE_SPLIT_UNIT_MINOR_COVER',branch,g,failures))
print('ALL_REQUESTED_LOCAL_UNIT_MINOR_COVERS_RETURNED',len(out),time.monotonic()-st,flush=True)
