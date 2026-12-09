from pathlib import Path
import json,itertools
base={};exec(Path('work/8020_find_QQ_known_unit_polynomial_combinations.py').read_text().split('units=targets();data=')[0],base)
S=base['S'];k,t=base['k'],base['t'];SF=base['SF'];out=base['targets']();seen={tuple(sorted((a,b,str(q))for(a,b),q in u['terms'].items()))for u in out}
for i,j in itertools.combinations_with_replacement(range(21),2):
 for a,b in [(0,0),(1,0),(0,1)]:
  powers=[0]*21;powers[i]+=1;powers[j]+=1;powers[0]+=a;powers[1]+=b
  poly=S.Poly(S.prod(f**e for f,e in zip(SF,powers)),k,t,domain='ZZ')
  terms={(a,b):int(n)for(a,b),n in poly.terms()};token=tuple(sorted((a,b,str(q))for(a,b),q in terms.items()))
  if token in seen:continue
  seen.add(token);out.append(dict(terms=terms,powers=powers,label=str(poly.as_expr())))
out.sort(key=lambda u:(len(u['terms']),max(sum(ex)for ex in u['terms']),u['label']))
Path('work/8039_approved_pair_product_unit_targets.json').write_text(json.dumps(dict(status='EXPLICIT_PRODUCTS_OF_ONLY_THE_21_APPROVED_FACTORS',targets=[dict(powers=u['powers'],label=u['label'])for u in out],count=len(out),new_localization_factors=[]),indent=2)+'\n')
print('APPROVED_PAIR_PRODUCT_TARGETS',len(out))
