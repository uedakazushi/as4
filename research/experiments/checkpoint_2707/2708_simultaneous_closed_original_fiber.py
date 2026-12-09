"""Strict original fixed (x,y)=(1,1) Pfaffian fiber; discovery only, not a whole-locus result."""
import sys,json,time,itertools,os,subprocess
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();mode=sys.argv[1]if len(sys.argv)>1 else 'GF';assert mode in ['GF','QQ'];x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];data=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());ch=next(row for row in data['charts']if row['chart']=='v_one');N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({x:1,y:1,u:1,w:0})for c in row]for row in ch['polynomial_kernel']]);assert not any(c.free_symbols for c in N)
nn=native_pfaffians(N,(s.Symbol('unused'),),());P=nn['SS'];pf=[nn['pfaffian'](tuple(range(6))+pair)for pair in itertools.combinations(range(6,12),2)];prime=1009 if mode=='GF'else 0;source='ring r='+str(prime)+',(h,'+','.join('v'+str(j)for j in range(12))+'),dp;\noption(redSB);\nideal J='+','.join(map(str,pf))+',h*('+str(P)+')-1;\nideal G=slimgb(J);\nprint("ORIGINAL_SIMULTANEOUS_FIBER_DONE");print(ncols(G));print(dim(G));print(G);ideal C=reduce(J,G);int j;for(j=1;j<=ncols(C);j++){if(C[j]!=0){ERROR("OriginalInputNotIncluded");}}print("ALL_ORIGINAL_FIBER_INPUTS_INCLUDED");quit;\n';path=Path('work/2708_original_x1_y1_'+mode+'.sing');path.write_text(source);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
try:
 a=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],capture_output=True,text=True,env=env,timeout=20 if mode=='GF'else 45);Path('work/2708_original_x1_y1_'+mode+'_raw.txt').write_text(a.stdout+a.stderr);errors=[line for line in a.stdout.splitlines()if line.lstrip().startswith('?')];assert a.returncode==0 and not errors and'ALL_ORIGINAL_FIBER_INPUTS_INCLUDED'in a.stdout;print('STRICT_ORIGINAL_CLOSED_FIBER',mode,'PASS',a.stdout[:2500],time.monotonic()-start,flush=True)
except subprocess.TimeoutExpired as exc:
 Path('work/2708_original_x1_y1_'+mode+'_raw.txt').write_bytes((exc.stdout or b'')+(exc.stderr or b''));print('ORIGINAL_CLOSED_FIBER_TIMEOUT',mode,time.monotonic()-start,flush=True)
