from pathlib import Path
exec(Path('work/5439_zminus_third_generic_filtration_run.py').read_text().split('p=1009;')[0])
from finite_split_fiber_product import Product
from apolar_finite_filtration_basis_trace import NonUnitPivotError
from flint import fmpq_poly,fmpq
ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));table={int(j):tuple(v)for j,v in ref['filtration'].items()};generic=json.load(gzip.open('work/5439_zminus_third_generic_filtration.json.gz'))['finite_filtration'];todo=json.load(open('work/5444_zminus_third_reflection_gcd.json'))['residual_bad_factors'];results=[]
for fi,(co,mul)in enumerate(todo):
 q=fmpq_poly([fmpq(c)for c in co]);assert len(q.factor()[1])==1
 found=False;attempts=[]
 for p in list(sp.primerange(13,1500)):
  if p%12!=1:continue
  def rat(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
  for at in range(p):
   if sum(rat(c)*pow(at,j,p)for j,c in enumerate(q.coeffs()))%p:continue
   def ev(v,roots):
    if isinstance(v,GaussianMultivariateFraction):
     pol=lambda pp:sum(rat(c)*pow(at,int(ex[0]),p)for ex,c in pp.to_dict().items())%p
     return(pol(v.real)+roots[0]*pol(v.imag))*pow(pol(v.den),-1,p)%p
    return(ev(v.a,roots[:-1])+roots[-1]*ev(v.b,roots[:-1]))%p
   try:
    embeddings=[]
    for im,rm in itertools.product(map(int,sp.sqrt_mod(-1,p,all_roots=True)),map(int,sp.sqrt_mod(3,p,all_roots=True))):
     qs=list(map(int,sp.sqrt_mod(ev(Q.square,[im,rm]),p,all_roots=True)))
     if len(qs)!=2 or not all(qs):raise ValueError('not_etale_split')
     embeddings.extend([im,rm,qm]for qm in qs)
    assert len(embeddings)==8
    field=Product(p,8);image=lambda v:field.vec([ev(v,e)for e in embeddings]);pp=[[image(v)for v in row]for row in points];ww=[image(Q(v))for v in W]
    assert all(any(c.v[j]for c in row)for row in pp for j in range(8))
    spaces={int(j):[pp[k]for k in ids]for j,ids in ref['ideal_point_subsets'].items()}
    def unit(nn):
     if not nn:raise NonUnitPivotError('zero norm')
    rr=certify(ww,field,lambda v:v.v[0],p,spaces,pp,table,int(ref['full']),unit_callback=unit,unit_pivot_search=True);norms=rr.pop('pivot_norms');assert rr['basis_trace']==generic['basis_trace'];assert len(norms)==197 and all(norms)
    results.append({'factor':co,'prime':p,'parameter_root':at,'embeddings':embeddings,'all197_norms':norms,'finite_filtration':rr});print('LOCAL_ALL_EMBEDDINGS_UNIT_COVER_PASS',fi,p,at,time.monotonic()-st,flush=True);found=True;break
   except(ZeroDivisionError,ValueError,AssertionError,StopIteration)as ex:
    attempts.append([p,at,type(ex).__name__,str(ex)[:120]])
   if len(attempts)>20:break
  if found or len(attempts)>20:break
 if not found:results.append({'factor':co,'FAILED':attempts});print('LOCAL_COVER_NOT_FOUND',fi,attempts,flush=True)
Path('work/5445_zminus_third_local_unit_cover.json').write_text(json.dumps({'results':results,'seconds':time.monotonic()-st},indent=2)+'\n')
