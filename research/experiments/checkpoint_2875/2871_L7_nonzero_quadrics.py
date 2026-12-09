from pathlib import Path
import json,time,sys,itertools,sympy as s
from flint import nmod_mat
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta=s.symbols('xi eta',real=True);j=json.loads(Path('work/2865_reduced_L7_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in j['canonical_kernel']]);nn=native_pfaffians(N,(xi,eta),(eta,));g=nn['context'].gens();P=nn['SS'];
def expr(poly):return s.Poly.from_dict({m:s.Rational(str(c))for m,c in poly.to_dict().items()},list(s.symbols('v0:11'))+[xi,eta],domain=s.QQ).as_expr()
records=[]
for ix,p in nn['sources']:
 if not p:continue
 val=int(min(m[7]for m in p.to_dict()))
 if val>=2:
  pp=p//(g[7]**val);co=s.factor(expr(pp));records.append({'indices':list(ix),'L7_valuation':val,'divided_expression':str(co)});print('HIGH_L7_VALUATION_PF',list(ix),val,co,flush=True)
tail=nn['pfaffian'](tuple(range(6,12)));print('COMMUTATOR_BLOCK_PFAFFIAN',s.factor(expr(tail)),flush=True)
Path('work/2871_L7_nonzero_quadrics.json').write_text(json.dumps({'status':'EXACT_ORIGINAL_HIGH_VALUATION_PF','records':records,'P_SS':str(s.factor(expr(P))),'P_KK':str(s.factor(expr(tail))),'seconds':time.monotonic()-start},indent=2)+'\n')
