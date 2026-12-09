from pathlib import Path
import sympy as s,json
h=s.Symbol('h');p=s.sympify(Path('work/1228_lambda3_QQ_low23_lex_basis.txt').read_text().split(',')[0].replace('^','**'),locals={'h':h});print('QQ_FACTOR',s.factor(p),flush=True);print('QQI_FACTOR',s.factor(p,extension=s.I),flush=True);Path('work/1230_lambda3_QQ_low23_factor_report.json').write_text(json.dumps({'QQ':str(s.factor(p)),'QQI':str(s.factor(p,extension=s.I))},indent=2)+'\n')
