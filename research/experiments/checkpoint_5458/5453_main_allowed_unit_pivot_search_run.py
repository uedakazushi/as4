from pathlib import Path
exec(Path('work/5434_rational_surface_generic_point.py').read_text().split("report={'status'")[0])
exec('B2=['+Path('work/5440_uniform_apolar_coordinates_probe.py').read_text().split('B2=[',1)[1])
Qdata={'representatives':{deg:[{word:Q(co)for word,co in row.items()}for row in rows]for deg,rows in coordinate_data['representatives'].items()},'coordinates':{deg:[[Q(co)for co in row]for row in rows]for deg,rows in coordinate_data['coordinates'].items()}}
from first_I_resonant_fzero_uniform_Koszul import null
from exact_iterated_quadratic_algebra import full_norm
from apolar_finite_filtration_basis_trace import certify
RQ=[[Q(c)for c in row]for row in R]
def nextpoint(v):
 MM=[[sum((RQ[4*i+j][k]*v[j]for j in range(4)),Q.zero)for i in range(4)]for k in range(6)];ker=null(MM,4,Q);assert len(ker)==1
 pnt=ker[0];j=next(j for j in [chart,3-chart,1,2]if pnt[j]);return[c/pnt[j]for c in pnt]
points=[[Q(c)for c in up],[Q(c)for c in um]];first=[c/psi[chart]for c in psi];vv=first
for j in range(4):points.append(vv);vv=nextpoint(vv);print('POINT_CYCLE_STEP',j,time.monotonic()-st,flush=True)
assert vv==first
assert all(points[j]!=points[k]for j in range(6)for k in range(j));print('SIX_DISTINCT_CYCLE_READY',time.monotonic()-st,flush=True)
p=1009;im=int(sp.sqrt_mod(-1,p,all_roots=True)[0])
def scalar(co):return int(co.numerator)*pow(int(co.denominator),-1,p)%p
@functools.cache
def evpoly(pol,at):return sum(scalar(co)*pow(at[0],int(ex[0]),p)*pow(at[1],int(ex[1]),p)for ex,co in pol.to_dict().items())%p
# FLINT polynomials are unhashable in some versions; cache canonical repr instead.
_poly_cache={}
def ep(pol,at):
 key=(str(pol),at)
 if key not in _poly_cache:_poly_cache[key]=sum(scalar(co)*pow(at[0],int(ex[0]),p)*pow(at[1],int(ex[1]),p)for ex,co in pol.to_dict().items())%p
 return _poly_cache[key]
def leaf(v,at):return(ep(v.real,at)+im*ep(v.imag,at))*pow(ep(v.den,at),-1,p)%p
for at in itertools.product(range(2,12),range(1,15)):
 try:
  rm=0;fsample=lambda v:leaf(v,at)
  dmod=fsample(Q.square);roots=sp.sqrt_mod(dmod,p,all_roots=True)
  if not roots or not dmod:continue
  qm=int(roots[0]);sample=lambda v:(fsample(v.a)+qm*fsample(v.b))%p
  sampled=[[sample(c)for c in point]for point in points];assert len(set(map(tuple,sampled)))==6
  assert all(sample(Q(c))or True for c in W);break
 except(ZeroDivisionError,ValueError,AssertionError):continue
else:raise AssertionError('NO_MODULAR_SAMPLE')
print('MODULAR_PIVOT_SAMPLE_READY',p,im,at,rm,qm,sampled,time.monotonic()-st,flush=True)
ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));spaces={int(j):[points[k]for k in ids]for j,ids in ref['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()}
from flint import fmpq_mpoly
from apolar_finite_filtration_basis_trace import NonUnitPivotError
gg={};exec(Path('work/5452_main_finite_exception_bound.py').read_text().split('badsets=')[0],gg)
Allowed=K.context.constant(1)
for pol in sorted(gg['allowedset']):Allowed*=fmpq_mpoly(pol,K.context)
_allowed_norm_cache={};nreject=0
def allowed_unit(nn):
 global nreject
 nn=full_norm(nn);assert isinstance(nn,GaussianMultivariateFraction)
 key=(str(nn.real),str(nn.imag),str(nn.den))
 if key not in _allowed_norm_cache:
  bad=nn.real*nn.real+nn.imag*nn.imag
  assert bad
  while (ggcd:=bad.gcd(Allowed)).degrees()!=(0,0):bad=bad//ggcd
  _allowed_norm_cache[key]=bad.degrees()==(0,0)
 if not _allowed_norm_cache[key]:
  nreject+=1
  if nreject<=4:print('NONALLOWED_PIVOT_REJECTED',nreject,time.monotonic()-st,flush=True)
  raise NonUnitPivotError('outside stated coefficient/Gamma/z1 opens')
print('ALLOWED_UNIT_SEARCH_READY',time.monotonic()-st,flush=True)
res=certify([Q(v)for v in W],Q,sample,p,spaces,points,table,int(ref['full']),coordinate_data=Qdata,unit_callback=allowed_unit,unit_pivot_search=True);norms=res.pop('pivot_norms');assert all(full_norm(v)for v in norms)
print('GENERIC_KOSZUL_FILTRATION_PASS',len(norms),len(res['basis_trace']),time.monotonic()-st,flush=True)
report={'status':'PASS_GENERIC_SUNIT_RATIONAL_SURFACE_KOSZUL_FILTRATION','embedding':[p,im,list(at),rm,qm],'points':[[encode(c)for c in point]for point in points],'finite_filtration':res,'norm_count':len(norms),'pivot_norms':list(map(encode,norms)),'uniform_all_closed_AS':False,'seconds':time.monotonic()-st}
with gzip.GzipFile('work/5453_main_allowed_unit_pivot_search.json.gz','wb',mtime=0)as fp:fp.write((json.dumps(report,separators=(',',':'))+'\n').encode())
