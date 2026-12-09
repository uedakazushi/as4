from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();r=json.load(open('work/4753_universal_cubic_eigenblock.json'));pc=fmpq_mpoly_ctx.get(('h','y','t'));z=pc.constant(0);cols=[[fmpq_mpoly(s,pc) for s in col] for col in r['eigenbasis_columns']];usedrows=set();done=[]
def primitive(col):
 g=z
 for a in col:g=g.gcd(a)
 assert g
 v=[a//g for a in col];assert all(b*g==a for a,b in zip(col,v));lc=next(a.leading_coefficient() for a in v if a);return [a/lc for a in v]
for k in range(5):
 cols=[primitive(c) for c in cols];cand=[(sum(len(a.to_dict()) for a in col),j,i) for j,col in enumerate(cols) for i,a in enumerate(col) if i not in usedrows and a and all(not any(e) for e in a.to_dict())]
 if not cand:print('NO_CONSTANT_PIVOT',k,flush=True);break
 _,j,i=min(cand);v=cols.pop(j);c=v[i];v=[a/c for a in v];usedrows.add(i);done.append((i,v));cols=[[a-w[i]*b for a,b in zip(w,v)] for w in cols];print('CONSTANT_EIGENBASIS_PIVOT',k,i,sum(len(a.to_dict()) for a in v),flush=True)
cols=[v for i,v in done]+list(map(primitive,cols));assert len(cols)==5
# Independent replay of original cleared eigenoperator checks this basis too.
src=Path('work/4753_universal_cubic_eigenblock.py').read_text().split('G=nmod_mat(')[0];env={'__file__':str(Path('work/4753_universal_cubic_eigenblock.py').resolve())};exec(compile(src,'fresh_eigenoperator','exec'),env);A=env['A'];M=[[cols[j][i] for j in range(5)] for i in range(15)];assert env['matmul'](A,M,z)==[[z]*5 for _ in range(15)];GM=env['nmod_mat']([[env['ev'](a) for a in row] for row in M],env['p']);assert GM.rank()==5
report={'status':'PASS_SIMPLIFIED_UNIVERSAL_CUBIC_EIGENBASIS','eigenbasis_columns':[[str(a) for a in col] for col in cols],'constant_pivot_rows':[i for i,v in done],'all_original15_equations_zero':True,'positive_GF_rank':5,'seconds':time.monotonic()-st};Path('work/4754_simplified_eigenbasis.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
