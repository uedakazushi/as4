import json,time,os,subprocess
from pathlib import Path
from flint import fmpq_mpoly_ctx,fmpq_mpoly
s=time.monotonic();pc=fmpq_mpoly_ctx.get(('xi','eta'),ordering='lex');r=json.loads(Path('work/3232_global_frame_coordinate_analysis.json').read_text());H=fmpq_mpoly(r['H'],pc);A=[fmpq_mpoly(p,pc)for p in r['common_A']];xi,eta=pc.gens();F=xi*eta*(xi**2-4*eta)*(eta-xi+1)*(9*eta-2*xi**2-xi+1)
sel=[];seen=set()
for rec in r['primitive_coordinate_info']:
 k=rec['index'];p=A[k]%H
 if not p:continue
 p=p/p.leading_coefficient()
 if str(p)in seen:continue
 seen.add(str(p));sel.append(k)
print('NONZERO_DISTINCT_RESIDUES',len(sel),'indices',sel,flush=True)
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
# All selected coefficients differ from original by H multiples and rational units only.
for char in ['1000000007','0']:
 code='ring R='+char+',(xi,eta),dp;short=0;option(redSB);ideal J='+','.join([str(H)]+[str(A[k]%H)for k in sel])+';ideal G=std(J);print("DIM "+string(dim(G)));print("SIZE "+string(size(G)));int i;for(i=1;i<=ncols(G);i++){print("GB "+string(G[i]));}poly F='+str(F)+';print("F_REMAINDER "+string(reduce(F,G)));quit;\n';path=Path('work/3233_scalar_'+char+'.sing');path.write_text(code)
 try:out=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,capture_output=True,text=True,timeout=45)
 except subprocess.TimeoutExpired as e:Path('work/3233_scalar_'+char+'.txt').write_bytes((e.stdout or b'')+b'\nTIMEOUT45\n');print('TIMEOUT',char,time.monotonic()-s,flush=True);continue
 Path('work/3233_scalar_'+char+'.txt').write_text(out.stdout+'\nSTDERR\n'+out.stderr);print('CAS',char,'return',out.returncode,'bytes',len(out.stdout),'prefix',out.stdout[:1500],time.monotonic()-s,flush=True)
Path('work/3233_selection.json').write_text(json.dumps({'indices':sel,'seconds':time.monotonic()-s},indent=2)+'\n')
