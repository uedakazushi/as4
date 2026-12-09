import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from itertools import product
qsource=Path('code/exact_multivariate_hilbert.py').read_text().split('def quotient(',1)[1].split('\ndef hilbert(',1)[0];qsource='def quotient('+qsource;qsource=qsource.replace('value=row[col]','value=row[col];TRACE_PIVOTS.append(value)')
ns={'TRACE_PIVOTS':[]};exec(qsource,ns);source=Path('work/2054_diagonal_zero_native_main.py').read_text().replace('from exact_multivariate_hilbert import quotient','');exec(source,ns);K=ns['K'];m2=ns['m2'];quotient=ns['quotient'];trace=ns['TRACE_PIVOTS'];factors=set()
for co in trace:
 for pp in [co.real*co.real+co.imag*co.imag,co.den]:
  if pp:
   for fac,multiplicity in pp.factor()[1]:factors.add(str(fac))
print('MAIN_CUBIC_QUOTIENT_PIVOT_FACTORS',factors,flush=True)
rels=[[(j,k,m2[4*j+k].get(col,K.zero)) for j,k in product(range(4),repeat=2) if m2[4*j+k].get(col,K.zero)] for col in range(10)];mult={i:{i:K.one} for i in range(4)};dims=[1,4];reports=[]
for n in range(2,6):
 data={}
 for prefix in range(dims[n-2]):
  for ell,rel in enumerate(rels):
   row={}
   for i,j,co in rel:
    for k,coef in mult[4*prefix+i].items():row[4*k+j]=row.get(4*k+j,K.zero)+co*coef
   row={j:co for j,co in row.items() if co}
   if row:data[len(rels)*prefix+ell]=row
 mult,free,piv=quotient(data,4*dims[n-1],K);dims.append(len(free));reports.append({'degree':n,'dimension':len(free)});print('MAIN_DUAL_QUADRATIC_DEGREE',n,len(free),flush=True)
assert dims==[1,4,6,4,1,0]
allfactors=set()
for co in trace:
 for pp in [co.real*co.real+co.imag*co.imag,co.den]:
  if pp:
   for fac,multiplicity in pp.factor()[1]:allfactors.add(str(fac))
r={'status':'PASS','scope':'Generic-field full dual Hilbert and recorded exact pivot factors;uniformity only after identifying inverted factors','dims':dims,'initial_cubic_pivot_factors':sorted(factors),'all_primal_and_dual_pivot_norm_factors':sorted(allfactors),'pivot_count':len(trace)};Path('work/2058_diagonal_zero_main_dual_units.json').write_text(json.dumps(r,indent=2)+'\n');print('MAIN_DUAL_HILBERT_ALL_PASS',dims,allfactors,flush=True)
