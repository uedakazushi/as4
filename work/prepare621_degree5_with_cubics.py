from pathlib import Path
text=Path('work/explore620_macaulay_localization.py').read_text();pos=text.index('nonzero=');text=text[:pos]+'''cubics=json.loads(Path('research_inputs/scalar_quarter_twelve_weight_pfaffian_cubics.json').read_text())
inputs +=[RH.from_expr(s.sympify(rec['polynomial'].replace('^','**'),locals=dict(zip(map(str,symbols),symbols))))for rec in cubics]
from itertools import combinations_with_replacement
quadratic_multipliers=[variables[a]*variables[b]for a,b in combinations_with_replacement(range(15),2)]
'''+text[pos:];text=text.replace('for k,mm in enumerate([RH.one]+variables):','for k,mm in enumerate([RH.one]+variables+(quadratic_multipliers if max(map(sum,pp))<=3 else [])):');text=text.replace('620_localization.json','621_localization.json');Path('work/explore621_with_cubics.py').write_text(text)
