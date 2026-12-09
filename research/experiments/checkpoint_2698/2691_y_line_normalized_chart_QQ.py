"""Conditional elimination: the 46 guessed quadrics are NOT yet necessary."""
import sys,json,gzip,time,itertools,os,subprocess,hashlib
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from scalar_quarter_native_pfaffians import native_pfaffians
from flint import fmpq
start=time.monotonic();z=s.Symbol('z',real=True)
data=json.loads(gzip.decompress(Path('work/2615_reduced_y_line_basis.json.gz').read_bytes()))
N=s.Matrix([[s.sympify(c,locals={'z':z}) for c in row]for row in data['polynomial_kernel']]);N[:,10]=N[:,10]+s.Rational(3,4)*N[:,4]+N[:,8]
nn=native_pfaffians(N,(z,),());ctx=nn['context'];g=ctx.gens();P=nn['SS']
discovery=json.loads(gzip.decompress(Path('work/2618_y_line_global_quadrics_discovery.json.gz').read_bytes()))
qs=[ctx.from_dict({tuple(mon):fmpq(co) for mon,co in q['terms']}) for q in discovery['records'][0]['proposals']]
pf=[nn['pfaffian'](tuple(range(6))+ix) for ix in itertools.combinations(range(6,12),2)]
expr=lambda p:str(p)
polynomials=qs+pf
variables=['h','t']+['v'+str(j)for j in range(12)]+['z']
case=sys.argv[1] if len(sys.argv)>1 else 'all'
source='ring r=0,('+','.join(variables)+'),dp;\noption(redSB);\nideal J='+','.join(expr(p) for p in polynomials)+',h*z*('+expr(P)+')-1'
if case=='v11zero':source+=',v11'
elif case=='v11unit':source+=',t*v11-1'
elif case=='v11normalized':source+=',v11-1,t-1'
source+=';\nideal G=slimgb(J);\nideal T=v2-1,v7+v9,2*v4-v8+2*z,v5-z*v9-3,z*v5+4*z*v6+v10,z*v10-z^2-v9,z*v3-v5-v6+1,v1-v10+5*z,v9^2+4*z,2*z^2*v8-z^3+2*z*v9+1,14*v8^2+18*v8*v10+5*v10^2+7*v0+34*v3-2*v9;\nideal R=reduce(T,G);int k;for(k=1;k<=ncols(R);k++){if(R[k]!=0){ERROR("TargetNotInOriginalConditionalIdeal");}}\nprint("ALL_ELEVEN_NORMAL_FORM_TARGETS_INCLUDED_CONDITIONAL_ON_QUADRICS");\nprint("CONDITIONAL_QQ_DONE");\nprint(ncols(G));\nprint(dim(G));\nprint(G);\nideal C=reduce(J,G);\nint j;for(j=1;j<=ncols(C);j++){if(C[j]!=0){ERROR("InputNotIncluded");}}\nprint("ALL_ORIGINAL_INPUTS_INCLUDED");\nquit;\n'
path=Path('work/2691_y_line_conditional_'+case+'.sing');path.write_text(source)
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
try:
 p=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,capture_output=True,text=True,timeout=45)
 Path('work/2691_y_line_conditional_'+case+'_raw.txt').write_text(p.stdout+p.stderr)
 print('CONDITIONAL_ONLY',case,'code',p.returncode,'errors',[l for l in p.stdout.splitlines()if l.lstrip().startswith('?')], 'output',p.stdout[:2500], 'seconds',time.monotonic()-start,flush=True)
except subprocess.TimeoutExpired as e:
 Path('work/2691_y_line_conditional_'+case+'_raw.txt').write_bytes((e.stdout or b'')+(e.stderr or b''));print('CONDITIONAL_ONLY_TIMEOUT',case,time.monotonic()-start,flush=True)
