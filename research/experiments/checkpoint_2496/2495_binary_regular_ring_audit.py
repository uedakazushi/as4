"""Exact regular coefficient-ring and etale-norm audit for raw rank certificates."""
import sys,json,gzip,time
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import fmpq,fmpq_poly
start_audit=time.monotonic();setup_path=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.py');source=setup_path.read_text();exec(compile(source[:source.index('point_minors=[]')],str(setup_path),'exec'));TT=t*t;low_expr=t*(TT-1)*(TT-2)*(TT-4)*(4*TT-7)*(TT-7)*(TT*TT-25*TT+36)*(625*TT*TT-3074*TT+7921)*(TT*TT-8*TT+25)*(TT*TT-4*TT+9)*(TT*TT-20*TT+28)
def upoly(poly):
 dd=poly.to_dict();out=[fmpq(0)]*(max((int(m[0])for m in dd),default=0)+1)
 for m,c in dd.items():out[int(m[0])]=c
 return fmpq_poly(out)
LOW=upoly(B(low_expr).real)
def strip(poly):
 while poly and poly.degree()>0:
  gg=poly.gcd(LOW)
  if gg.degree()==0:break
  poly,remainder=divmod(poly,gg);assert not remainder
 return poly
def components(co):
 if hasattr(co,'F'):return components(co.a)+components(co.b)
 return[co]
seen=set();checked=0
values=list(wd)+[co for row in points for co in row]+[H.square,F.square,G.square,Q.square,ns['f'],ns['g'],ns['mu'],ns['lambdaF']]
values += [ns['function']('v'+str(j),ns['old']['v'+str(j)])for j in [0,4,7]]+[ns['function']('v'+str(j)+'Z',ns['new']['v'+str(j)+'Z'])for j in [3,5,6,10]]
for co in values:
 for baseco in components(co):
  key=tuple((int(m[0]),str(c))for m,c in sorted(baseco.den.to_dict().items()))
  if key in seen:continue
  seen.add(key);assert strip(upoly(baseco.den)).degree()==0;checked+=1
print('RAW_INPUT_ALL_BASE_COEFFICIENT_DENOMINATORS_SUPPORTED_ON_LOW',checked,flush=True)
units={}
for name,co in [('eta_square',H.square),('r_square',F.square),('delta_square',G.square),('aux_square',Q.square),('cubic_f',ns['f']),('scaled_P',ns['P'].co[0]),('J_cubic_g',ns['g'])]:
 depth=0
 while hasattr(co,'F'):co=co.norm();depth+=1
 num=upoly(co.real*co.real+co.imag*co.imag)if co.imag else upoly(co.real);den=upoly(co.den*co.den)if co.imag else upoly(co.den);assert num and strip(num).degree()==0 and strip(den).degree()==0;units[name]={'norm_depth':depth,'norm_numerator_degree':num.degree(),'norm_denominator_degree':den.degree()};print('RAW_RING_NORM_UNIT_OFF_LOW',name,units[name],flush=True)
# The fixed symmetric extraction is an isomorphism on every diagonal transform of U6.
extract=s.zeros(6,16)
for row,indices in enumerate([[1,4],[3,12],[7,13],[11,14],[15],[5]]):
 for col in indices:extract[row,col]=1
q=s.Symbol('q',nonzero=True);weights=[0,-1,2,1];diag=s.diag(*[q**(weights[i]+weights[j])for i in range(4)for j in range(4)]);frame=ns['frame'];bridge=extract*diag*frame[:,:6];assert(bridge-s.diag(q**-1,q,1,q**3,q**2,q**-2)).applyfunc(s.expand)==s.zeros(6);assert(extract*diag*frame[:,6:]).applyfunc(s.expand)==s.zeros(6);assert s.simplify(bridge.det()-q**3)==0
report={'status':'PASS_REGULAR_RING_AND_INTRINSIC_UNITS','scope':'All original coefficient denominators and tower/f/P/J norms are supported on LOW, plus exact symmetric-extraction bridge detq³. Uniformrawrank/globalclassificationnotyetintegrated.','LOW_polynomial':str(low_expr),'LOW_coefficients_ascending':[str(LOW[j])for j in range(LOW.degree()+1)],'unique_input_base_denominators_checked':checked,'unit_norms':units,'symmetric_extraction_indices':[[1,4],[3,12],[7,13],[11,14],[15],[5]],'diagonal_bridge_determinant':'q³','seconds':time.monotonic()-start_audit};Path('work/2495_binary_regular_ring_audit.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS RAW_REGULAR_RING_FULL_AUDIT',time.monotonic()-start_audit,flush=True)
