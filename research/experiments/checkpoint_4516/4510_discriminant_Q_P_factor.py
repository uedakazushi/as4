from pathlib import Path
import json,sympy as S,time
st=time.monotonic();D=json.load(open('work/4508_discriminant_mu3_sources.json'));out={}
for name,ss in [('P',D['P'])]+[('Q'+str(j),q)for j,q in enumerate(D['Q'])]:
 p=S.sympify(ss.replace('^','**'));z=S.factor(p);out[name]=str(z);print(name,z,flush=True)
Path('work/4510_discriminant_Q_P_factor.json').write_text(json.dumps(out,indent=2)+'\n');print('DONE',time.monotonic()-st)
