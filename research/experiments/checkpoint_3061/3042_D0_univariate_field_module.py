from pathlib import Path
p=Path('work/3038_raw_height_aware_D0_univariate_module.py').read_text();cut=p.index('pending=[');exec(compile(p[:cut],'raw_D0_sources','exec'))
from collections import defaultdict
rows=[r.p for r in sources];mons=sorted(set(m[:12]for p in rows for m in p.monoms()));index={m:i+1 for i,m in enumerate(mons)}
def vector(p):
 groups=defaultdict(list)
 for m,c in p.to_dict().items():
  assert m[-1]==0
  cc=str(c);power=int(m[-2]);term=cc if not power else '('+cc+')*xi'+('^'+str(power)if power!=1 else '')
  groups[m[:12]].append(term)
 return '+'.join('('+ '+'.join(v)+')*gen('+str(index[m])+')'for m,v in sorted(groups.items()))or '0*gen(1)'
P=transform_polynomial(nn['SS']);forms=[g[3]-g[5],g[1]-g[10]+(3-g[-2])*g[9]+(g[-2]**2/2+2*g[-2])*g[11],g[4]-g[10]+2*g[9]+(g[-2]+g[-2]**2/4)*g[11],g[7]-g[10]-2*g[9]-3*g[-2]*g[11],2*g[9]+g[-2]*g[11]]
lines=['ring r=(0,xi),(z),(c,dp);','option(noredSB);option(noredTail);','module M='+',\n'.join(vector(p)for p in rows)+';','print("RAW964_BUILT");','module G=std(M);','print("STD_DONE");print(size(G));']
for i,f in enumerate(forms):
 lines+=['vector T'+str(i)+'='+vector(P*f)+';', 'print("TARGET_'+str(i)+'");print(reduce(T'+str(i)+',G)==0);']
lines+=['quit;'];out=Path('work/3042_D0_univariate_field_module.sing');out.write_text('\n'.join(lines)+'\n');print('UNIV_FIELD_INPUT',len(rows),len(mons),out.stat().st_size,time.monotonic()-start,flush=True)
