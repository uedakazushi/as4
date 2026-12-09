import sys,json,subprocess,os
sys.path.insert(0,'code')
from pathlib import Path
from flint import fmpq_mpoly_ctx,fmpq
from exact_msolve_input import parse_expanded_integer_polynomial,write_native_msolve_input
names=['x','z'];ctx=fmpq_mpoly_ctx.get(tuple(names),ordering='lex');x,z=ctx.gens();env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-msolve/root/usr/lib/x86_64-linux-gnu:/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu');records=[]
for case,polys,ch in [('quadratic',[x*(x+1)-2],0),('saturation',[z*(x+1)-1,x-1],0),('finite_fraction',[x/2-1,x-2,z],1009)]:
 base='work/1868_'+case;meta=write_native_msolve_input(base+'.in',names,polys,ch);rr=subprocess.run(['/workspace/as4-msolve/root/usr/bin/msolve','-f',base+'.in','-o',base+'.out','-t','1','-g','2','-l','2','-c','0'],env=env,capture_output=True,text=True,timeout=20);assert rr.returncode==0;out=Path(base+'.out').read_text();print('NATIVE_ADAPTER_CONTROL',case,out.strip(),flush=True);records.append({'name':case,'input':Path(base+'.in').read_text(),'output':out,'metadata':meta})
assert 'x^2+x-2' in records[0]['output'];assert '2*z-1' in records[1]['output']
import sympy as s
xx,zz=s.symbols('x z');txt=records[2]['output'];pp=s.sympify(txt[txt.index('['):].split(']:')[0]+']',locals={'x':xx,'z':zz});assert {s.Poly(q,xx,zz,modulus=1009).monic().as_expr() for q in pp}=={xx-2,zz}
for invalid in ['x*(x+1)','x^2/2','x^-1','unknown+1','x+']:
 try:parse_expanded_integer_polynomial(invalid,names)
 except AssertionError:continue
 raise AssertionError(('Unsafe grammar accepted',invalid))
Path('work/1868_native_msolve_controls.json').write_text(json.dumps(records,indent=2)+'\n');print('PASS native exact msolve serializer and rejected unsafe grammar',flush=True)
