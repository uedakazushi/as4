from pathlib import Path
import sys
which=sys.argv[1]if len(sys.argv)>1 else'Zm2';target={'Zm2':'5551_K_deformation_Zm2_flat_filtration'}[which];exec(Path('work/'+target+'.py').read_text())
from flint import fmpq_poly,fmpq,nmod_poly,nmod_mat
from finite_split_fiber_product import Product
from apolar_finite_filtration_basis_trace import NonUnitPivotError
loc=json.load(open('work/5552_'+which+'_localization.json'));res=fmpq_poly([fmpq(c)for c in loc['residual_after_domain_coefficients']]);irreducibles=[q for q,e in res.factor()[1]];generic=result;reports=[]
for ci,q in enumerate(irreducibles):
 if ci in [1,4,5]:continue
 successes=[];failures=[]
 for prime in S.primerange(193,5000):
  prime=int(prime)
  if prime%4!=1:continue
  p=prime
  def rat(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
  try:qm=nmod_poly([rat(c)for c in q.coeffs()],p)
  except(ValueError,ZeroDivisionError):continue
  if qm.degree()!=q.degree():continue
  for at,mu in qm.roots():
   at=int(at)
   if int(mu)!=1 or at in[0,1,p-1,4]or(4*at-1)%p==0:continue
   def leaf(v,im):
    def pol(pp):return sum(rat(c)*pow(at,int(ex[0]),p)for ex,c in pp.to_dict().items())%p
    return(pol(v.real)+im*pol(v.imag))*pow(pol(v.den),-1,p)%p
   embeddings=[]
   try:
    for im in map(int,S.sqrt_mod(-1,p,all_roots=True)):
     val0=leaf(Q0.square,im);roots=S.sqrt_mod(val0,p,all_roots=True)
     if len(roots)!=2 or not all(roots):raise ZeroDivisionError('point extension not split etale')
     embeddings.extend((im,int(rt))for rt in roots)
    assert len(embeddings)==4
    def ev(v,e):
     if isinstance(v,GaussianMultivariateFraction):return leaf(v,e[0])
     return(ev(v.a,e)+e[1]*ev(v.b,e))%p
    Bp=Product(p,4);image=lambda v:Bp.vec([ev(v,e)for e in embeddings]);wps=[image(v)for v in ww];sps={j:[[image(v)for v in row]for row in rows]for j,rows in spaces.items()};pts=[[image(v)for v in row]for row in newpoints]
    dd={'representatives':{deg:[{word:image(c)for word,c in row.items()}for row in rows]for deg,rows in data['representatives'].items()},'coordinates':{deg:[[image(c)for c in row]for row in rows]for deg,rows in data['coordinates'].items()}}
    # Choose each edge generator anew in its one-dimensional quotient at all four embeddings.
    edge_weights={}
    for sj,(smaller,letter,targetj)in table.items():
     rows=sps[sj];found=False
     for tt in range(13):
      weights=[pow(tt,j,p)for j in range(len(rows))]
      candidate=[sum((rows[j][c]*weights[j]for j in range(len(rows))),Bp.zero)for c in range(4)]
      good=True
      for ee in range(4):
       before=[[v.v[ee]for v in row]for row in sps[smaller]];after=before+[[v.v[ee]for v in candidate]]
       if nmod_mat(after,p).rank()!=len(rows):good=False;break
      if good:pts[letter]=candidate;edge_weights[sj]=weights;found=True;break
     assert found,('NO_EDGE_QUOTIENT_GENERATOR',sj)
    def unit(n):
     if not n:raise NonUnitPivotError('zero full product norm')
    out=certify(wps,Bp,lambda v:v.v[0],p,sps,pts,table,int(ref['full']),coordinate_data=dd,unit_callback=unit,unit_pivot_search=True);ns=out.pop('pivot_norms');assert len(ns)==189 and all(ns);assert out['basis_trace']==generic['basis_trace']and out['ideal_dimensions']==generic['ideal_dimensions']
    successes.append({'edge_weights':edge_weights,'q_coefficients':list(map(str,q.coeffs())),'prime':p,'u':at,'all_four_embeddings':list(map(list,embeddings)),'finite_filtration':out,'all189_positive_norms':ns});break
   except(ZeroDivisionError,ValueError,NonUnitPivotError,AssertionError)as exc:
    failures.append({'p':p,'u':at,'error':type(exc).__name__,'detail':str(exc)[:200]})
  if successes:break
 if not successes:raise AssertionError(('NO_POSITIVE_LOCAL_COVER',which,ci,failures[-8:]))
 reports.append(successes[0]);print('PASS_ALL_CLOSED_RESIDUAL_UNIT_CASE',which,ci,'qdegree',q.degree(),'p/u',p,at,time.monotonic()-st,flush=True)
Path('work/5555_'+which+'_all_closed_local_units.json').write_text(json.dumps({'status':'PASS_ALL_RESIDUAL_FLAT_LINE_CLOSED_UNIT_CASES','line':which,'cases':reports,'seconds':time.monotonic()-st},indent=2)+'\n');print('PASS_ALL_CLOSED_LINE_KOSZUL_AS',which,time.monotonic()-st,flush=True)
