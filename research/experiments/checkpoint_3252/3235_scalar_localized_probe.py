import json,time,subprocess,os
from pathlib import Path
from flint import fmpq_mpoly_ctx,fmpq_mpoly
s=time.monotonic();pc=fmpq_mpoly_ctx.get(('xi','eta'),ordering='lex');r=json.loads(Path('work/3232_global_frame_coordinate_analysis.json').read_text());H=fmpq_mpoly(r['H'],pc);xi,eta=pc.gens();F=xi*eta*(xi**2-4*eta)*(eta-xi+1)*(9*eta-2*xi**2-xi+1);polys=[];seen=set()
for item in r['primitive_coordinate_info']:
 p=fmpq_mpoly(item['primitive_nonunit_polynomial'],pc)%H
 if not p:continue
 p=p/p.leading_coefficient()
 if str(p)not in seen:seen.add(str(p));polys.append(p)
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
for char in ['1000000007','0']:
 code='ring R='+char+',(hh,xi,eta),dp;short=0;option(redSB);ideal J='+','.join([str(H)]+[str(p)for p in polys])+',hh*('+str(F)+')-1;ideal G=std(J);print("DIM "+string(dim(G)));print("SIZE "+string(size(G)));if(dim(G)==0){print("VDIM "+string(vdim(G)));}print("UNIT "+string(reduce(1,G)));quit;\n';path=Path('work/3235_localized_'+char+'.sing');path.write_text(code)
 try:out=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,capture_output=True,text=True,timeout=40)
 except subprocess.TimeoutExpired as e:Path('work/3235_localized_'+char+'.txt').write_bytes((e.stdout or b'')+b'\nTIMEOUT40\n');print('TIMEOUT',char,time.monotonic()-s,flush=True);continue
 Path('work/3235_localized_'+char+'.txt').write_text(out.stdout+'\nSTDERR\n'+out.stderr);print('CAS',char,out.returncode,out.stdout[:1000],time.monotonic()-s,flush=True)
