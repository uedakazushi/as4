from pathlib import Path
from flint import fmpz_mpoly
import json,itertools,time
h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);start=time.monotonic();D=json.load(open('work/7477_virtual260_four_row_localized_Groebner_diagnostic.json'));rows=[];targets=set()
SF=[S.Poly.from_dict({tuple(map(int,m)):int(c)for m,c in f.to_dict().items()},(k,t),domain='QQ').as_expr()for f in sf]
for row in D['rows']:
 G=S.groebner([S.sympify(x,locals={'k':k,'tau':t})for x in row['QQ_Groebner_basis']],k,t,order='grevlex',domain='QQ');found=[]
 for a in range(15):
  for b in range(a+1,15):
   for m,n in [(1,1),(1,2),(2,1),(2,2),(1,3),(3,1)]:
    if not G.reduce(S.expand(SF[a]**m*SF[b]**n))[1]:
     F=sf[a]**m*sf[b]**n;found.append(dict(factors=[[a,m],[b,n]],target=str(F),degree=int(F.total_degree())));targets.add(str(F))
 found.sort(key=lambda r:(r['degree'],sum(m for i,m in r['factors']),r['factors']));rows.append(dict(row=row['row'],minimal_products=found[:12],known_factor_pair_products_in_ideal=len(found)));print('MINIMAL_FACTOR_PRODUCTS',row['row'],found[:4],flush=True)
Path('work/7479_minimal_known_factor_product_targets.json').write_text(json.dumps(dict(rows=rows,seconds=time.monotonic()-start,scope='Exact QQ Groebner normal forms only; explicit source weights pending.'),indent=2)+'\n');small=sorted(targets,key=lambda x:(fmpz_mpoly(x,ctx).total_degree(),len(x)));Path('work/7479_known_unit_pair_product_targets.json').write_text(json.dumps(small,indent=2)+'\n')
