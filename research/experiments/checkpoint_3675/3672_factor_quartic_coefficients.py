from pathlib import Path
import json,sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly
D=json.load(open('work/3671_explicit_quartic_report.json'));pc=fmpq_mpoly_ctx.get(('u','d','w'),ordering='lex');out=[]
for j,text in enumerate(D['monic_quartic_coefficients_ascending']):
 ex=S.sympify(text);n,de=S.fraction(ex);a=fmpq_mpoly(str(n).replace('**','^'),pc);b=fmpq_mpoly(str(de).replace('**','^'),pc);an,af=a.factor();bn,bf=b.factor();record={'degree':j,'numerator':str(a),'denominator':str(b),'numerator_factor_unit':str(an),'numerator_factors':[[str(q),int(k)]for q,k in af],'denominator_factor_unit':str(bn),'denominator_factors':[[str(q),int(k)]for q,k in bf]};out.append(record);print(j,'N',str(an),[(str(q),int(k))for q,k in af],'D',str(bn),[(str(q),int(k))for q,k in bf],flush=True)
Path('work/3672_factored_quartic_coefficients.json').write_text(json.dumps(out,indent=2)+'\n')
