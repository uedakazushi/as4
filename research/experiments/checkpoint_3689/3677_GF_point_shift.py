from pathlib import Path
import json,itertools,os,subprocess,time
from flint import nmod_mpoly_ctx
D=json.load(open('work/3676_generic_GF_point_scheme_input.json'));p=D['p'];R=D['R'];ctx=nmod_mpoly_ctx.get(('a','b','c','d'),p,ordering='lex');vs=ctx.gens();M=[[sum((R[4*i+j][col]*vs[i]for i in range(4)),ctx.constant(0))for j in range(4)]for col in range(6)]
def det(rows):
 n=len(rows);q=ctx.constant(0)
 for pm in itertools.permutations(range(n)):
  z=ctx.constant((-1)**sum(pm[a]>pm[b]for a in range(n)for b in range(a+1,n))%p)
  for i,j in enumerate(pm):z*=rows[i][j]
  q+=z
 return q
base=Path('work/3676_generic_GF_point_scheme.sing').read_text().split('forXXX')[0];base=base[:base.index('print("GF_POINT_SCHEME_DONE")')];base+= '\nideal A=std(I,a-1);\nideal JA=jacob(A);\nmatrix JJ=jacob(A);\nideal S=minor(JJ,3),A;\nprint("MAIN_SMOOTH="+string(reduce(1,std(S))));\n'
for rows in itertools.combinations(range(6),3):
 q=[((-1)**j)*det([[M[r][k]for k in range(4)if k!=j]for r in rows])for j in range(4)]
 # Map of projective coordinates represented by signed 3x3 minors. Reduce after every composition.
 qs=q;tag=''.join(map(str,rows));base+='ideal Q'+tag+'='+','.join(map(str,qs))+';\nideal U'+tag+'=std(A,Q'+tag+'[1]);\nprint("CHART_'+tag+'_UNIT="+string(reduce(1,U'+tag+')));\n'
 if rows==(0,1,2):
  base+='ideal CUR=1,b,c,d;\nideal NEXT;\nmap step=r,CUR;\n'
  for j in range(4):base+='step=r,CUR; NEXT=step(Q'+tag+'); CUR=reduce(NEXT,A);\n'
  base+='ideal ERR=CUR[2]-b*CUR[1],CUR[3]-c*CUR[1],CUR[4]-d*CUR[1];\nprint("SHIFT4_ERR="+string(reduce(ERR,A)));\n'
base+='print("SHIFT_DONE");quit;\n';path=Path('work/3677_GF_point_shift.sing');path.write_text(base);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';st=time.monotonic();r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,capture_output=True,text=True,timeout=45);Path('work/3677_GF_point_shift.txt').write_text(r.stdout+r.stderr);print(r.stdout,r.stderr,flush=True);print('SECONDS',time.monotonic()-st);assert r.returncode==0 and'?'not in r.stdout and'SHIFT_DONE'in r.stdout
