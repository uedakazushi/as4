from pathlib import Path
exec(Path('work/5441_uniform_coordinate_filtration_run.py').read_text().split('p=1009;')[0])
from flint import fmpq_mpoly,fmpq_poly,fmpq,nmod_poly
import sys;sys.path.insert(0,"work")
import importlib.util
_spec=importlib.util.spec_from_file_location("quadratic_residue_product", "work/5471_quadratic_residue_product.py");_qr=importlib.util.module_from_spec(_spec);_spec.loader.exec_module(_qr);Product=_qr.Product;QuadFinite=_qr.QuadFinite;certify=_qr.quadratic_pivot_certificate()
from apolar_finite_filtration_basis_trace import NonUnitPivotError
cases=json.load(open('work/5468_main_vertical_case_reduction.json'))['cases'];generic=json.load(gzip.open('work/5441_uniform_coordinate_filtration.json.gz'))['finite_filtration'];pc=K.context
gg={};exec(Path('work/5452_main_finite_exception_bound.py').read_text().split('badsets=')[0],gg);allow=[fmpq_mpoly(s,pc)for s in sorted(gg['allowedset'])];ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));table={int(j):tuple(v)for j,v in ref['filtration'].items()};results=[]
for case in cases:
 if case['case_index']not in[8,9,41,51]:continue
 ci=case['case_index']
 if case['u_degree']==0:results.append({'case_index':ci,'status':'EXACT_KNOWN_OR_EXCLUDED_COMPONENT'});continue
 q=fmpq_poly([fmpq(c)for c in case['q']]);hh=fmpq_mpoly(case['h'],pc);assert len(q.factor()[1])==1;done=False;fails=[]
 for p in sp.primerange(101,3000):
  if p%4!=1:continue
  def rat(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
  try:qmod=nmod_poly([rat(c)for c in q.coeffs()],p)
  except ValueError:continue
  for tr,m in qmod.roots():
   tr=int(tr)
   if m!=1:continue
   row=[0]*(case['u_degree']+1)
   try:
    for ex,co in hh.to_dict().items():row[int(ex[0])]=(row[int(ex[0])]+rat(co)*pow(tr,int(ex[1]),p))%p
    hmod=nmod_poly(row,p)
    if hmod.degree()!=case['u_degree']:continue
    roots=sorted((int(ur),int(mm))for ur,mm in hmod.roots())
    if len(roots)!=case['u_degree']or any(mm!=1 for ur,mm in roots):continue
    def polmod(pol,ur):return sum(rat(c)*pow(ur,int(ex[0]),p)*pow(tr,int(ex[1]),p)for ex,c in pol.to_dict().items())%p
    if any(not polmod(h,ur)for h in allow for ur,mm in roots):continue
    base=QuadFinite(p,next(d for d in range(2,p)if pow(d,(p-1)//2,p)==p-1))
    def ev(v,e):
     if isinstance(v,GaussianMultivariateFraction):return base((polmod(v.real,e[0])+e[1]*polmod(v.imag,e[0]))*pow(polmod(v.den,e[0]),-1,p)%p)
     return ev(v.a,e[:-1])+e[-1]*ev(v.b,e[:-1])
    embeddings=[]
    for ur,mm in roots:
     for im in map(int,sp.sqrt_mod(-1,p,all_roots=True)):
      val=ev(Q.square,[ur,im]);assert not val.b and val.a
      rr=sp.sqrt_mod(val.a,p,all_roots=True)
      if rr:qs=[base(int(vv))for vv in rr]
      else:
       rr=sp.sqrt_mod(val.a*pow(base.delta,-1,p)%p,p,all_roots=True);assert len(rr)==2;qs=[base.pair(0,int(vv))for vv in rr]
      embeddings.extend([ur,im,qm]for qm in qs)
    n=4*case['u_degree'];assert len(embeddings)==n
    field=Product(base,n);image=lambda v:field.vec([ev(v,e)for e in embeddings]);pp=[[image(v)for v in row]for row in points];ww=[image(Q(v))for v in W]
    data={'representatives':{deg:[{word:image(co)for word,co in row.items()}for row in rows]for deg,rows in Qdata['representatives'].items()},'coordinates':{deg:[[image(co)for co in row]for row in rows]for deg,rows in Qdata['coordinates'].items()}}
    spaces={int(j):[pp[k]for k in ids]for j,ids in ref['ideal_point_subsets'].items()}
    def unit(nn):
     if not nn:raise NonUnitPivotError('zero all embeddings norm')
    rr=certify(ww,field,lambda v:v.v[0],p,spaces,pp,table,int(ref['full']),coordinate_data=data,unit_callback=unit,unit_pivot_search=True);norms=rr.pop('pivot_norms');assert rr['basis_trace']==generic['basis_trace']and len(norms)==189 and all(norms)
    results.append({'case_index':ci,'status':'PASS_ALL_VERTICAL_COMPONENTS_LOCAL_UNIT_COVER','prime':p,'t':tr,'all_u_roots':[ur for ur,mm in roots],'quadratic_nonsquare':base.delta,'embeddings':[[ur,im,[v.a,v.b]]for ur,im,v in embeddings],'all189_norms':norms,'finite_filtration':rr});done=True;print('ALL_VERTICAL_CLOSED_UNIT_PASS',ci,'u_degree',case['u_degree'],'all_embeddings',n,p,tr,time.monotonic()-st,flush=True);break
   except(ZeroDivisionError,ValueError,AssertionError,StopIteration)as ex:fails.append([p,tr,type(ex).__name__,str(ex)[:120]])
   if len(fails)>20:break
  if done or len(fails)>20:break
 if not done:results.append({'case_index':ci,'status':'NOT_COVERED','failures':fails});print('VERTICAL_CASE_NOT_COVERED',ci,fails[-3:],time.monotonic()-st,flush=True)
 Path('work/5471_main_vertical_quadratic_covers.json').write_text(json.dumps({'results':results,'seconds':time.monotonic()-st},indent=2)+'\n')
print('ALL_VERTICAL_CASES_FINISHED',len(results),time.monotonic()-st,flush=True)
