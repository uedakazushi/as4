from pathlib import Path
p=Path('work/5441_uniform_coordinate_filtration_run.py').read_text()
marker="res=certify([Q(v)for v in W],Q,sample,p,spaces,points,table,int(ref['full']),coordinate_data=Qdata)"
code="""from flint import fmpq_mpoly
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
res=certify([Q(v)for v in W],Q,sample,p,spaces,points,table,int(ref['full']),coordinate_data=Qdata,unit_callback=allowed_unit,unit_pivot_search=True)"""
assert marker in p;p=p.replace(marker,code).replace('5441_uniform_coordinate_filtration.json.gz','5453_main_allowed_unit_pivot_search.json.gz');Path('work/5453_main_allowed_unit_pivot_search_run.py').write_text(p)
