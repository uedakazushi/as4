import runpy,json,gzip
from pathlib import Path
ns=runpy.run_path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py',init_globals={'AS4_WRITE_CERTIFICATE':False})
def ep(poly):return[[int(m[0]),str(c)]for m,c in poly.to_dict().items()]
def eb(c):return{'real':ep(c.real),'imag':ep(c.imag),'den':ep(c.den)}
def ef(c):return[eb(b)for b in [c.a.a,c.a.b,c.b.a,c.b.b]]
out=Path('work/2394_generic_descended_W.json.gz');out.write_bytes(gzip.compress(json.dumps({'scope':'Original allparameter verified generic family descendedW cache','W':[ef(c)for c in ns['descended']]},separators=(',',':')).encode(),9,mtime=0));print('VERIFIED_DESCENDED_W_CACHE_READY',out.stat().st_size,flush=True)
