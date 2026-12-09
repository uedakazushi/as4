from pathlib import Path
import json,time,sympy as s,sys,gzip
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
st=time.monotonic();d=json.loads(Path('work/3326_formIII_primitive_sparse_kernel.json').read_text());ell=s.Symbol('ell');B=s.Matrix([[s.sympify(c)for c in row]for row in d['kernel_polynomial']]);rows=list(B.subs(ell,2).T.rref()[1]);D=B.extract(rows,range(12));det=s.factor(D.det());print('PARITY_FREE_MINOR',rows,det,flush=True);Di=D.inv().applyfunc(s.cancel);F=(B*Di).applyfunc(s.cancel);den=s.factor(s.lcm([s.denom(c)for c in F]));print('PARITY_FREE_KERNEL','nonzero',sum(c!=0 for c in F),'den',den,'maxnumdegree',max(s.degree(s.fraction(c)[0],ell)for c in F if c!=0),flush=True)
# Preserve compact parity through the free coordinates.
from scalar_quarter_fixed_projection_kernel import PAIRS
cs=[d['frame_sign'][PAIRS[k][0]]*d['frame_sign'][PAIRS[k][1]]for k in rows];assert all(F[i,j]==0 for i,(a,b)in enumerate(PAIRS)for j in range(12)if cs[j]!=d['frame_sign'][a]*d['frame_sign'][b])
rec={'status':'EXACT_GENERIC_PARITY_FREE_COORDINATE_DISCOVERY_NOT_NECESSITY','free_rows':rows,'minor_det':str(det),'free_transform':[[str(c)for c in row]for row in D.tolist()],'kernel_denominator':str(den),'kernel_rational':[[str(c)for c in row]for row in F.tolist()],'compact_sign':cs,'frame_sign':d['frame_sign'],'pf_parity':d['pf_parity'],'seconds':time.monotonic()-st};Path('work/3327_formIII_parity_free_kernel.json').write_text(json.dumps(rec,indent=2)+'\n')
