from pathlib import Path
import re,json,itertools
reports=[]
for prefix in('1532_lambda3_allzero_odd_v2one','1533_lambda3_allzero_v2_integer_GF','1536_lambda3_allzero_singular_graph_GF'):
 path=Path('work')/(prefix+'.out');supports=[];names=['v3','v4','v5','v7','v8','v9','v10','v13','z']
 with path.open()as f:
  for line in f:
   if line.startswith('#')or not line.strip()or line.strip()in(']',']:'):continue
   first=re.split('[+-]',line.strip().lstrip('[- '),maxsplit=1)[0];support=set(re.findall(r'\b(v\d+|z)\b',first));assert support,first[:100];supports.append(support)
 free=[]
 for bits in itertools.product((0,1),repeat=len(names)):
  subset={q for q,b in zip(names,bits)if b}
  if not any(ss<=subset for ss in supports):free.append(subset)
 dim=max(map(len,free));maximal=[sorted(ss)for ss in free if len(ss)==dim];print('LEADING_DIMENSION',prefix,'GB',len(supports),'DIM',dim,'FREE_BASES',maximal,flush=True);reports.append({'case':prefix,'dimension_from_leading_monomial_ideal':dim,'maximal_free_variable_sets':maximal,'scope':'AssumestheGF/QQprintedGBisvalid,discoveryonly'})
Path('work/1537_lambda3_allzero_leading_dimension_report.json').write_text(json.dumps(reports,indent=2)+'\n')
