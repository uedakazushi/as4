from pathlib import Path
import json,sympy as s,time
from flint import fmpq_poly,fmpq
import sys
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS
st=time.monotonic();ell=s.Symbol('ell');reports=[]
for num,name in [(3346,'pair_Darboux_native_det'),(3347,'parity_pair_normalization')]:
 path=Path('work/'+str(num)+'_formIII_'+name+'.json');d=json.loads(path.read_text());B=s.Matrix([[s.sympify(c)for c in row]for row in d['kernel_polynomial']]);contents=[]
 for i in range(12):
  rows=[k for k,ij in enumerate(PAIRS)if i in ij];cf=s.factor(s.gcd_list([B[k,j]for k in rows for j in range(12)]));contents.append(cf)
  if cf!=1:
   for k in rows:B[k,:]=(B[k,:]/cf).applyfunc(s.cancel)
 rec={'input':str(path),'row_contents':list(map(str,contents)),'nonzero':sum(c!=0 for c in B),'coefficient_terms':sum(len(s.Poly(c,ell).terms())for c in B if c!=0),'maxparamdegree':max(s.degree(c,ell)for c in B if c!=0),'kernel_polynomial':[[str(c)for c in row]for row in B.tolist()]};reports.append(rec);print('ROW_CONTENT_REDUCTION',num,{k:v for k,v in rec.items()if k not in ['kernel_polynomial']},time.monotonic()-st,flush=True)
Path('work/3349_formIII_pair_row_contents.json').write_text(json.dumps({'status':'EXACT_UNIT_CONTENT_DISCOVERY_NOT_NECESSITY','results':reports,'seconds':time.monotonic()-st},indent=2,default=int)+'\n')
