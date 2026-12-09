import sys,os,subprocess,resource;sys.path.insert(0,'code')
from pathlib import Path
from functools import lru_cache
from scalar_quarter_finite_three_model import build_model
D=build_model(False,'simple3_flag_full');C=D['matrix'];v=D['symbols'];s=__import__('sympy')
@lru_cache(None)
def pf(ids):
 if not ids:return s.Integer(1)
 return s.expand(sum((-1)**(j+1)*C[ids[0],ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))))
q=s.Matrix([(-1)**(j+5)*pf(tuple(t for t in range(6)if t not in(j,5)))if j<5 else 0 for j in range(6)]);targets=C[6:,:6]*q
folder=Path('work/1093_simple_full_square_remainders');folder.mkdir(exist_ok=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def fmt(pp):
 terms=[]
 for mon,co in s.Poly(pp,*v,domain=s.QQ).terms():
  word='*'.join(str(var)+('^'+str(e)if e>1 else'')for var,e in zip(v,mon)if e);terms.append(str(co)+('*'+word if word else''))
 return '+'.join(terms).replace('+-','-')or'0'
for name,su in(('off2',{0:1,2:1}),('off3',{0:1,2:0,3:1})):
 G=Path('work/1086_simple_full_torus_scan/simple3_flag_full_'+name+'_basis.txt').read_text().strip();ring=Path('work/1086_simple_full_torus_scan/simple3_flag_full_'+name+'.sing').read_text().split('ideal J=')[0];tt=[s.expand(q.subs({v[j]:co for j,co in su.items()}))for q in targets];script=ring+'ideal G=std(ideal('+G+'));ideal T='+','.join(fmt(q)for q in tt)+';ideal RED=reduce(T,G);print("REMAINDERS");RED;print("SQUARE_REMAINDER_DONE");quit;';path=folder/(name+'.sing');path.write_text(script);r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','--cpus=1','-q',str(path)],env=env,capture_output=True,text=True,timeout=30);print(name,r.stdout,r.stderr,flush=True);assert r.returncode==0 and'SQUARE_REMAINDER_DONE'in r.stdout and not r.stderr.strip()and not any(x.lstrip().startswith('?')for x in r.stdout.splitlines())
