from pathlib import Path
exec(Path('work/5563_Zmi_native_Gaussian_localization.py').read_text())
from flint import nmod_poly,nmod_mat
from finite_split_fiber_product import Product
from apolar_finite_filtration_basis_trace import NonUnitPivotError
leaves=[]
def gather(v):
 if isinstance(v,GaussianMultivariateFraction):leaves.append(v)
 else:gather(v.a);gather(v.b)
for v in ww+[v for sp in spaces.values()for row in sp for v in row]+[v for pt in newpoints for v in pt]+[Q0.square]:gather(v)
for rows in data['representatives'].values():
 for row in rows:
  for v in row.values():gather(v)
for rows in data['coordinates'].values():
 for row in rows:
  for v in row:gather(v)
remaining=dict(res);reps=[]
while remaining:
 k0,q=next(iter(remaining.items()));qr=reciprocal(q);kr=key(qr);assert kr in remaining and kr!=k0
 def poles(f):return sum(not nz(divrem(parts(v)[1],f)[1])for v in leaves)
 p1,p2=poles(q),poles(qr)
 if p1 and not p2:q,qr=qr,q;p1,p2=p2,p1
 assert not p1,('BOTH_RECIPROCAL_INPUT_CHARTS_HAVE_POLES',enc(q),p1,p2)
 remaining.pop(k0);remaining.pop(kr);reps.append(q)
print('GAUSSIAN_RECIPROCAL_REGULAR_REPRESENTATIVES',len(reps),time.monotonic()-st,flush=True)
reports=[];generic=result
for ci,q in enumerate(reps):
 ff=norm(q).factor()[1];assert len(ff)==1 and ff[0][0].degree()==4 and ff[0][1]==1
 found=False;errors=[]
 for p in map(int,S.primerange(193,5000)):
  if p%4!=1:continue
  def rat(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
  for im in map(int,S.sqrt_mod(-1,p,all_roots=True)):
   def peval(pp,at):return sum(rat(c)*pow(at,j,p)for j,c in enumerate(pp.coeffs()))%p
   def geval(gp,at):return(peval(gp[0],at)+im*peval(gp[1],at))%p
   try:qm=nmod_poly([(rat(q[0][j])+im*rat(q[1][j]))%p for j in range(deg(q)+1)],p)
   except(ValueError,ZeroDivisionError):continue
   assert qm.degree()==2
   for at,mu in qm.roots():
    at=int(at)
    if int(mu)!=1 or any(not geval(a,at)for a in[(fmpq_poly([0,1]),z),(fmpq_poly([-1,1]),z),(fmpq_poly([1,1]),z),r1,r2]):continue
    try:
     def leaf(v):
      n,d=parts(v);return geval(n,at)*pow(geval(d,at),-1,p)%p
     roots=list(map(int,S.sqrt_mod(leaf(Q0.square),p,all_roots=True)))
     if len(roots)!=2 or not all(roots):continue
     def ev(v,rt):
      if isinstance(v,GaussianMultivariateFraction):return leaf(v)
      return(ev(v.a,rt)+rt*ev(v.b,rt))%p
     Bp=Product(p,2);image=lambda v:Bp.vec([ev(v,rt)for rt in roots]);wps=[image(v)for v in ww];sps={j:[[image(v)for v in row]for row in rows]for j,rows in spaces.items()};pts=[[image(v)for v in row]for row in newpoints];edge_weights={}
     for sj,(smaller,letter,target)in table.items():
      rows=sps[sj];chosen=False
      for tt in range(13):
       weights=[pow(tt,j,p)for j in range(len(rows))];candidate=[sum((rows[j][c]*weights[j]for j in range(len(rows))),Bp.zero)for c in range(4)]
       if all(nmod_mat([[v.v[ee]for v in row]for row in sps[smaller]]+[[v.v[ee]for v in candidate]],p).rank()==len(rows)for ee in range(2)):
        pts[letter]=candidate;edge_weights[sj]=weights;chosen=True;break
      assert chosen
     dd={'representatives':{d:[{word:image(c)for word,c in row.items()}for row in rows]for d,rows in data['representatives'].items()},'coordinates':{d:[[image(c)for c in row]for row in rows]for d,rows in data['coordinates'].items()}}
     def unit(n):
      if not n:raise NonUnitPivotError('zero norm over the TWO point-extension embeddings')
     out=certify(wps,Bp,lambda v:v.v[0],p,sps,pts,table,int(ref['full']),coordinate_data=dd,unit_callback=unit,unit_pivot_search=True);ns=out.pop('pivot_norms');assert len(ns)==189 and all(ns);assert out['basis_trace']==generic['basis_trace']and out['ideal_dimensions']==generic['ideal_dimensions']
     reports.append({'q_Gaussian':enc(q),'prime':p,'i':im,'u':at,'all_two_eta_roots':roots,'edge_weights':edge_weights,'finite_filtration':out,'all189_positive_Gaussian_base_norms':ns});found=True;print('PASS_GAUSSIAN_DVR_LOCAL_CASE',ci,p,im,at,roots,time.monotonic()-st,flush=True);break
    except(ValueError,ZeroDivisionError,NonUnitPivotError,AssertionError)as exc:errors.append([p,im,at,type(exc).__name__,str(exc)[:150]])
   if found:break
  if found:break
 if not found:raise AssertionError(('GAUSSIAN_LOCAL_CASE_UNCOVERED',ci,errors[-8:]))
Path('work/5564_Zmi_Gaussian_closed_units.json').write_text(json.dumps({'status':'PASS_Z_MINUS_I_ALL_CLOSED_GAUSSIAN_BASE_KOSZUL_AS_OFF_ORIGINAL_DISCRIMINANT','base':'QQ(i)','point_extension_embeddings':2,'reciprocal_cases':reports,'seconds':time.monotonic()-st},indent=2)+'\n');print('PASS_ALL_CLOSED_Z_MINUS_I_GAUSSIAN_BASE',time.monotonic()-st,flush=True)
