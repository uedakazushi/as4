import sympy as s,json
from pathlib import Path
from flint import fmpq_mpoly_ctx,fmpq
lines=Path('work/1287_lambda3_lowzero_reduced/twozero.in').read_text().splitlines();variables=tuple(lines[0].split(','));v=s.symbols(' '.join(variables));loc=dict(zip(variables,v));K=fmpq_mpoly_ctx.get(variables,ordering='lex');out=[]
for j,text in enumerate(''.join(lines[2:]).split(',')):
 p=s.Poly(s.sympify(text.replace('^','**'),locals=loc),*v,domain=s.QQ);fp=K.from_dict({m:fmpq(int(c.p),int(c.q))for m,c in p.terms()});co,factors=fp.factor();rec={'index':j,'coefficient':str(co),'factors':[[str(q),e]for q,e in factors]};out.append(rec);print(j,rec,flush=True)
Path('work/1292_lambda3_twozero_factored_Pf_report.json').write_text(json.dumps(out,indent=2)+'\n')
