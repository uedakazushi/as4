from pathlib import Path
import json,subprocess,os,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
s=time.monotonic();pc=fmpq_mpoly_ctx.get(('xi','eta'),ordering='lex');xi,eta=pc.gens();F=xi*eta*(xi**2-4*eta)*(eta-xi+1)*(9*eta-2*xi**2-xi+1)
paths=['work/3200_target_0_flat_identity.json','work/3236_frame_40_target_0.json','work/3236_frame_48_target_0.json','work/3238_frame62_40_target_0.json','work/3239_two_source_frame_target_0.json','work/3244_frame83_39_target_0.json','work/3248_frame62_39_target_0.json'];polys=[fmpq_mpoly(json.loads(Path(p).read_text())['nonunit_multiplier_H'],pc)for p in paths];print('H_degrees',[int(p.total_degree())for p in polys],flush=True)
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
for char in ['1000000007','0']:
 code='ring R='+char+',(hh,xi,eta),dp;short=0;option(redSB);ideal J='+','.join(str(p)for p in polys)+',hh*('+str(F)+')-1;ideal G=std(J);print("DIM "+string(dim(G)));print("SIZE "+string(size(G)));if(dim(G)==0){print("VDIM "+string(vdim(G)));}print("ONE_REMAINDER "+string(reduce(1,G)));quit;\n';path=Path('work/3250_frame_cover_with_both39_'+char+'.sing');path.write_text(code)
 try:out=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,capture_output=True,text=True,timeout=40)
 except subprocess.TimeoutExpired as e:Path('work/3250_frame_cover_with_both39_'+char+'.txt').write_bytes((e.stdout or b'')+b'\nTIMEOUT40\n');print('TIMEOUT',char,time.monotonic()-s,flush=True);continue
 Path('work/3250_frame_cover_with_both39_'+char+'.txt').write_text(out.stdout+'\nSTDERR\n'+out.stderr);print('CAS',char,out.returncode,out.stdout[:500],time.monotonic()-s,flush=True)
