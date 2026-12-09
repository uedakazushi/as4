from pathlib import Path
from flint import fmpz_mpoly
import json,time
h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);start=time.monotonic();D=json.load(open('work/7476_virtual260_four_previous_local_unit_rows.json'));audit=json.load(open('work/7471_virtual260_bounded_source_pool_gcd_audit.json'));eligible=set(audit['gcd_one_rows']);SFP=[S.Poly.from_dict({tuple(map(int,m)):int(c)for m,c in f.to_dict().items()},(k,t),domain='QQ').as_expr()for f in sf];SP=S.Poly(S.prod(SFP),k,t).as_expr();reports=[]
for row in D['pools']:
 if row['row']not in eligible:continue
 polynomials=[fmpz_mpoly(x['N'],ctx)for x in row['entries']];P=[S.Poly.from_dict({tuple(map(int,m)):int(c)for m,c in f.to_dict().items()},(k,t),domain='QQ').as_expr()for f in polynomials];G=S.groebner(P,k,t,order='grevlex',domain='QQ');unit=any(p.is_one for p in G.polys);dimension=0;nilpotent=None;single=[]
 if not unit:
  assert G.is_zero_dimensional;leading=[tuple(p.LM(order=G.order).exponents)for p in G.polys];kb=min(a for a,b in leading if b==0);tb=min(b for a,b in leading if a==0);basis=[(a,b)for a in range(kb)for b in range(tb)if not any(a>=x and b>=y for x,y in leading)];dimension=len(basis);assert dimension
  R=G.reduce(SP)[1];power=S.Integer(1)
  for m in range(1,dimension+1):
   power=G.reduce(S.expand(power*R))[1]
   if not power:nilpotent=m;break
  for i,F in enumerate(SFP):
   rem=G.reduce(F)[1];value=S.Integer(1)
   for m in range(1,min(dimension,6)+1):
    value=G.reduce(S.expand(value*rem))[1]
    if not value:single.append(dict(known_factor_index=i,power=m));break
 report=dict(row=row['row'],source_pool_count=len(P),QQ_Groebner_basis=[str(p.as_expr())for p in G.polys],finite_QQ_quotient_dimension=dimension,ideal_already_QQ_unit=unit,known_SF_product_nilpotence_index=nilpotent,localized_pool_ideal_unit_diagnostic=unit or nilpotent is not None,single_known_factor_power_targets=single);reports.append(report);print('POOL_GB',row['row'],'dim',dimension,'localized_unit',report['localized_pool_ideal_unit_diagnostic'],'single',single,flush=True)
r=dict(status='EXACT_SMALL_SOURCE_POOL_LOCALIZED_GROEBNER_DISCOVERY_DIAGNOSTIC_EXPLICIT_SOURCE_WEIGHTS_PENDING',rows=reports,seconds=time.monotonic()-start,scope='Saved small pools only. Normal-form/nilpotence diagnostics, no full source vector or allowed matrix transform. Any positive unit needs explicit original source weights and independent exact identities before use.');Path('work/7477_virtual260_four_row_localized_Groebner_diagnostic.json').write_text(json.dumps(r,indent=2)+'\n')
