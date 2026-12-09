import sys,json,os,subprocess,resource,time
sys.path.insert(0,'code')
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from concurrent.futures import ThreadPoolExecutor,as_completed
import sympy as s
from sympy.polys.rings import ring
from scalar_quarter_finite_three_model import build_model
D=build_model(False,'simple3_lambda3');sv=D['symbols'];rec=json.loads(Path('work/1214_lambda3_quadratic_syzygy_structure_report.json').read_text());B=s.Matrix([[s.sympify(co,locals={str(x):x for x in sv})for co in row]for row in rec['skew_matrix']]);coordinates=[B[j,k]for j,k in combinations(range(5),2)]+[sv[j]for j in(5,10,12,13,14)];M=s.Matrix([[s.diff(q,x)for x in sv]for q in coordinates]);assert M.det()!=0;CASE=sys.argv[1]if len(sys.argv)>1 else'odd';y=s.symbols('y:5');h=s.Symbol('h')
if CASE=='odd':
 b=s.symbols('b:5');vv=s.Matrix([0,1,b[0],b[1],b[2],b[0]*b[2],b[1]*b[2],b[3],b[4],b[0]*b[4]-b[1]*b[3],*y])
elif CASE=='even':
 b=s.symbols('b:2');vv=s.Matrix([0,0,0,0,0,0,0,1,b[0],b[1],*y])
else:
 b=();vv=s.Matrix([0]*10+list(y))
V=(M.inv()*vv).applyfunc(s.expand);C=D['matrix'].subs(dict(zip(sv,V)),simultaneous=True).applyfunc(s.expand);R,*variables=ring([*b,*y,h],s.QQ);CP=[[R.from_expr(C[j,k])for k in range(12)]for j in range(12)]
@lru_cache(None)
def pf(ids):
 if not ids:return R.one
 return sum(((-1)**(j+1)*CP[ids[0]][ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))),R.zero)
P=pf(tuple(range(6)));polys=[]
for a,b0 in combinations(range(6,12),2):
 p=pf(tuple(range(6))+(a,b0))
 if p:polys.append(p)
print('GRASSMANN_CHART_POLYNOMIALS',len(polys),'PTERMS',len(P),'SIZES',[len(p)for p in polys],flush=True);G=polys[0]
for p in polys[1:]:G=G.gcd(p)
print('COMMON_PFAFFIAN_FACTOR',str(G),'YDEGREES',[max(sum(m[len(b):len(b)+5])for m in p.monoms())for p in polys],flush=True);folder=Path('work/1218_lambda3_Grassmann_'+CASE);folder.mkdir(exist_ok=True);Path('work/1218_lambda3_Grassmann_'+CASE+'_data.json').write_text(json.dumps({'v_coordinates':list(map(str,V)),'SS_Pfaffian':str(P),'bordered_Pfaffians':list(map(str,polys)),'common_factor':str(G)},indent=2)+'\n');env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def run(char):
 target=folder/(str(char)+'_basis.txt');target.unlink(missing_ok=True);items=[str(p).replace('**','^')for p in polys]+['h*('+str(P).replace('**','^')+')-1'];script='ring r='+str(char)+',('+','.join(map(str,variables))+'),dp;ideal J='+','.join(items)+';ideal G=slimgb(J);print("UNIT");reduce(poly(1),G)==0;print("DIM");dim(G);print("SIZE");ncols(G);if(ncols(G)<200){write("'+str(target.resolve())+'",string(G));}print("GRASSMANN_CHART_DONE");quit;';path=folder/(str(char)+'.sing');path.write_text(script)
 try:
  r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','--cpus=1','-q',str(path)],env=env,capture_output=True,text=True,timeout=35);out=r.stdout+'\nSTDERR\n'+r.stderr;ok=r.returncode==0 and'GRASSMANN_CHART_DONE'in r.stdout and not r.stderr.strip()and not any(q.lstrip().startswith('?')for q in r.stdout.splitlines());print('CHAR',char,'PASS'if ok else'FAIL',out[:250],flush=True)
 except subprocess.TimeoutExpired:out='TIMEOUT';print('CHAR',char,out,flush=True)
 (folder/(str(char)+'.stdout')).write_text(out)
with ThreadPoolExecutor(max_workers=2)as pool:
 for f in as_completed([pool.submit(run,char)for char in(0,1009)]):f.result()
