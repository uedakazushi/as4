import json,sympy as s
from pathlib import Path
j=json.load(open('work/279_path_clean.json'));B=s.Matrix(j['B']);t=s.symbols('t:7');cases={'A':{t[6]:1,t[2]:0,t[5]:0,t[0]:-t[1]*t[3]},'B':{t[6]:0,t[2]:1,t[3]:-t[5],t[4]:-t[1]*t[5]},'C1a':{t[6]:0,t[2]:0,t[5]:0,t[1]:0},'C1b':{t[6]:0,t[2]:0,t[5]:0,t[3]:0},'C2':{t[6]:0,t[2]:0,t[5]:1,t[3]:-1,t[1]:0},'C3p':{t[6]:0,t[2]:0,t[5]:1,t[3]:-1+s.I,t[1]:-1-s.I},'C3m':{t[6]:0,t[2]:0,t[5]:1,t[3]:-1-s.I,t[1]:-1+s.I}}
out=[]
for name,sub in cases.items():
 BB=B.subs(sub,simultaneous=True).applyfunc(s.expand);sy=sorted(BB.free_symbols,key=str);print(name,'SSrowrank',BB[:5,:].rank(),'B',BB.rank(),'free',sy,flush=True);ker=BB[:5,:].T.nullspace();print('rowkernel',[list(v)for v in ker],flush=True)
 out.append({'case':name,'substitution':{str(k):str(v)for k,v in sub.items()},'symmetric_row_kernel':list(map(list,ker)),'B':BB.tolist()})
Path('work/279_path_reduced.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
