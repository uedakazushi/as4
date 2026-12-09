from pathlib import Path
import json,time,sympy as s,sys,gzip
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_fixed_projection_kernel import PAIRS
st=time.monotonic();d=json.loads(Path('work/3323_formIII_double_parity_sparse.json').read_text());ell=s.Symbol('ell');B=s.Matrix([[s.sympify(c)for c in row]for row in d['kernel_polynomial']]);colf=[]
for j in range(12):
 cf=s.factor(s.gcd_list(list(B[:,j])));colf.append(cf);B[:,j]=(B[:,j]/cf).applyfunc(s.cancel)
print('COLUMN_CONTENTS',colf,'nonzero',sum(c!=0 for c in B),'degree',max(s.degree(c,ell)for c in B if c!=0),flush=True)
rf=[s.Integer(1)]*12
for i in range(12):
 rows=[k for k,ij in enumerate(PAIRS)if i in ij];cf=s.factor(s.gcd_list([B[k,j]for k in rows for j in range(12)]));rf[i]=cf
 if cf!=1:
  for k in rows:B[k,:]=(B[k,:]/cf).applyfunc(s.cancel)
print('FRAME_ROW_CONTENTS',rf,'degree',max(s.degree(c,ell)for c in B if c!=0),flush=True)
new=native_pfaffians(B,(ell,),());pf=[p for ix,p in new['sources']];P=new['SS'];print('PRIMITIVE_NATIVE',sum(len(p.to_dict())for p in pf),'Pterms',len(P.to_dict()),time.monotonic()-st,flush=True)
rec={'status':'EXACT_COLUMN_FRAME_UNIT_CONTENT_REDUCTION_NOT_NECESSITY','column_contents':list(map(str,colf)),'frame_row_contents':list(map(str,rf)),'kernel_polynomial':[[str(c)for c in row]for row in B.tolist()],'compact_sign':d['compact_sign'],'frame_sign':d['frame_sign'],'pf_parity':d['pf_parity'],'pf_terms':sum(len(p.to_dict())for p in pf),'Pterms':len(P.to_dict()),'seconds':time.monotonic()-st};Path('work/3326_formIII_primitive_sparse_kernel.json').write_text(json.dumps(rec,indent=2)+'\n');Path('work/3326_formIII_primitive_sparse_kernel.data.json.gz').write_bytes(gzip.compress(json.dumps({'P':str(P),'pf':[str(p)for p in pf]}).encode()))
