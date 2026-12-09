from pathlib import Path
exec(Path('work/5441_uniform_coordinate_filtration_run.py').read_text().split('p=1009;')[0])
from flint import fmpq_mpoly,fmpq_poly,fmpq,nmod_poly
from finite_split_fiber_product import Product
from apolar_finite_filtration_basis_trace import NonUnitPivotError
case_ref=json.load(open('work/5466_main_closed_exception_cases.json'));generic=json.load(gzip.open('work/5441_uniform_coordinate_filtration.json.gz'))['finite_filtration'];pc=K.context;PU,PT=pc.gens();PZ=pc.constant(0)
gg={};exec(Path('work/5452_main_finite_exception_bound.py').read_text().split('badsets=')[0],gg);allow=[fmpq_mpoly(s,pc)for s in sorted(gg['allowedset'])]
ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));table={int(j):tuple(v)for j,v in ref['filtration'].items()};results=[]
for ci,case in enumerate(case_ref['cases']):
 if case['kind']!='simple':continue
 q=fmpq_poly([fmpq(c)for c in case['q']]);assert len(q.factor()[1])==1;qm=pc.from_dict({(0,j):co for j,co in enumerate(q.coeffs())if co});ff=fmpq_mpoly(case['f'],pc);ggg=fmpq_mpoly(case['g'],pc);done=False;failures=[]
 for p in sp.primerange(101,2000):
  if p%4!=1:continue
  def rat(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
  try:qmod=nmod_poly([rat(c)for c in q.coeffs()],p)
  except ValueError:continue
  for troot,mul in qmod.roots():
   troot=int(troot)
   if mul!=1:continue
   def fiber(pol):
    du=max(0,int(pol.degrees()[0]));row=[0]*(du+1)
    for ex,co in pol.to_dict().items():row[int(ex[0])]=(row[int(ex[0])]+rat(co)*pow(troot,int(ex[1]),p))%p
    return nmod_poly(row,p)
   try:
    fm,gm=fiber(ff),fiber(ggg)
    if fm.degree()!=int(ff.degrees()[0])or gm.degree()!=int(ggg.degrees()[0]):continue
    common=fm.gcd(gm)
    if common.degree()!=1:continue
    uroot=int(-common[0]*pow(int(common[1]),-1,p))%p
    def polmod(pol):return sum(rat(c)*pow(uroot,int(ex[0]),p)*pow(troot,int(ex[1]),p)for ex,c in pol.to_dict().items())%p
    zero_allow=[h for h in allow if not polmod(h)]
    exact_exclusion=None
    for h in zero_allow:
     if all(not ((ff.resultant(ggg+j*h,0))%qm)for j in range(int(ff.degrees()[0])+1)):
      exact_exclusion=str(h);break
    if exact_exclusion is not None:
     results.append({'case_index':ci,'status':'EXACT_KNOWN_OR_EXCLUDED_COMPONENT','vanishing_allowed_factor':exact_exclusion});done=True;print('EXACT_COMPONENT_REMOVED',ci,time.monotonic()-st,flush=True);break
    if zero_allow:continue
    def ev(v,roots):
     if isinstance(v,GaussianMultivariateFraction):return(polmod(v.real)+roots[0]*polmod(v.imag))*pow(polmod(v.den),-1,p)%p
     return(ev(v.a,roots[:-1])+roots[-1]*ev(v.b,roots[:-1]))%p
    embeddings=[]
    for im in map(int,sp.sqrt_mod(-1,p,all_roots=True)):
     qs=list(map(int,sp.sqrt_mod(ev(Q.square,[im]),p,all_roots=True)))
     if len(qs)!=2 or not all(qs):raise ValueError('point_quad_not_etale_split')
     embeddings.extend([im,qm0]for qm0 in qs)
    assert len(embeddings)==4
    field=Product(p,4);image=lambda v:field.vec([ev(v,e)for e in embeddings]);points_mod=[[image(v)for v in row]for row in points];Wmod=[image(Q(v))for v in W]
    data={'representatives':{deg:[{word:image(co)for word,co in row.items()}for row in rows]for deg,rows in Qdata['representatives'].items()},'coordinates':{deg:[[image(co)for co in row]for row in rows]for deg,rows in Qdata['coordinates'].items()}}
    spaces={int(j):[points_mod[k]for k in ids]for j,ids in ref['ideal_point_subsets'].items()}
    def unit(nn):
     if not nn:raise NonUnitPivotError('zero norm')
    rr=certify(Wmod,field,lambda v:v.v[0],p,spaces,points_mod,table,int(ref['full']),coordinate_data=data,unit_callback=unit,unit_pivot_search=True);norms=rr.pop('pivot_norms');assert rr['basis_trace']==generic['basis_trace']and len(norms)==189 and all(norms)
    results.append({'case_index':ci,'status':'PASS_ALL_FOUR_LOCAL_UNIT_COVER','prime':p,'u':uroot,'t':troot,'embeddings':embeddings,'all189_norms':norms,'finite_filtration':rr});done=True;print('MAIN_SIMPLE_CLOSED_UNIT_PASS',ci,'qdegree',q.degree(),p,uroot,troot,time.monotonic()-st,flush=True);break
   except(ZeroDivisionError,ValueError,AssertionError,StopIteration)as ex:
    failures.append([p,troot,type(ex).__name__,str(ex)[:100]])
   if len(failures)>15:break
  if done or len(failures)>15:break
 if not done:results.append({'case_index':ci,'status':'NOT_COVERED','failures':failures});print('CASE_NOT_COVERED',ci,failures[-3:],time.monotonic()-st,flush=True)
 Path('work/5467_main_simple_local_unit_covers.json').write_text(json.dumps({'results':results,'seconds':time.monotonic()-st},indent=2)+'\n')
print('ALL_SIMPLE_CASES_FINISHED',len(results),time.monotonic()-st,flush=True)
