from pathlib import Path
import gzip,json,hashlib,time,sys
from flint import fmpq,fmpq_poly
ROOT=Path.cwd();start=time.monotonic();path=ROOT/'code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_t_zero_plane_generic_complete.py';source=path.read_text();cut=source.index('    lit=json.loads');fragment=source[:cut]+"    return cols\n";env={'__name__':'fresh_diagonal_original_sources','__file__':str(path)};exec(compile(fragment,str(path),'exec'),env);raw=env['verify_memberships']();cols={}
for key,col in raw.items():
 d={}
 for r,p in col.items():
  dd={}
  for m,c in p.to_dict().items():dd[sum(m)]=dd.get(sum(m),fmpq(0))+c
  z=fmpq_poly([dd.get(e,fmpq(0))for e in range(max(dd,default=-1)+1)])
  if z:d[r]=z
 cols[key]=d
print('FRESH_DIAGONAL_ORIGINAL_826_SOURCES_AND_482_QQ_UNIT_OPERATIONS',time.monotonic()-start,flush=True)
# Reversible scratch serialization solely for literal checks; permanent verifier will inline verification.
out={str(k):{str(r):[str(c)for c in z.coeffs()]for r,z in col.items()}for k,col in cols.items()};Path('work/4566_fresh_diagonal_residual.json.gz').write_bytes(gzip.compress(json.dumps(out).encode(),mtime=0));print('FRESH_DIAGONAL_SAVED',time.monotonic()-start,flush=True)
