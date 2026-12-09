"""Original saturated Pfaffian chart after the two independently QQ-certified necessities."""
import sys,json,gzip,time,itertools,os,subprocess,hashlib
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();z=s.Symbol('z',real=True);data=json.loads(gzip.decompress(Path('work/2615_reduced_y_line_basis.json.gz').read_bytes()));N=s.Matrix([[s.sympify(c,locals={'z':z})for c in row]for row in data['polynomial_kernel']]);N[:,10]=N[:,10]+s.Rational(3,4)*N[:,4]+N[:,8]
nn=native_pfaffians(N,(z,),());P=nn['SS'];pf=[nn['pfaffian'](tuple(range(6))+ix)for ix in itertools.combinations(range(6,12),2)];case=sys.argv[1]if len(sys.argv)>1 else 'all';variables=['h']+['v'+str(j)for j in range(12)]+['z'];equations=list(map(str,pf))+['v11-1','v2-1','v7+v9','h*z*('+str(P)+')-1']
if case=='v9zero':equations+=['v9']
elif case=='v9unit':
 variables=['t']+variables;equations+=['t*v9-1']
source='ring r=0,('+','.join(variables)+'),dp;\noption(redSB);\nideal J='+','.join(equations)+';\nideal G=slimgb(J);\nprint("ORIGINAL_QQ_PF_CHART_DONE");\nprint(ncols(G));\nprint(dim(G));\nprint(G);\nideal C=reduce(J,G);\nint j;for(j=1;j<=ncols(C);j++){if(C[j]!=0){ERROR("InputNotIncluded");}}\nprint("ALL_ORIGINAL_INPUTS_INCLUDED");\nquit;\n'
p=Path('work/2687_y_original_v11_'+case+'.sing');p.write_text(source);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
try:
 proc=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(p)],env=env,capture_output=True,text=True,timeout=45);Path('work/2687_y_original_v11_'+case+'_raw.txt').write_text(proc.stdout+proc.stderr);print('ORIGINAL_QQ_CHART',case,proc.returncode,'errors',[l for l in proc.stdout.splitlines()if l.lstrip().startswith('?')],proc.stdout[:3500],time.monotonic()-start,flush=True)
except subprocess.TimeoutExpired as exc:
 Path('work/2687_y_original_v11_'+case+'_raw.txt').write_bytes((exc.stdout or b'')+(exc.stderr or b''));print('ORIGINAL_QQ_CHART_TIMEOUT',case,time.monotonic()-start,flush=True)
