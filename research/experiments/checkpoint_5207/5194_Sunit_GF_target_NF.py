from pathlib import Path
import os,subprocess,resource,time,json
st=time.monotonic();data=json.load(open('work/5193_Sunit_original_setup.json'));base=Path('work/5194_Sunit_GF_target_NF');script='ring rr=65537,('+','.join(data['variables'])+'),dp;\nshort=0;\nideal II='+',\n'.join(data['sources'])+';\nprint("GB_BEGIN");\nideal GG=std(II);\nprint("GB_SIZE "+string(size(GG)));\npoly PP='+data['P']+';\n'
for i,t in enumerate(data['targets']):
 script+='poly tt'+str(i)+'='+t+';\nprint("NF_TARGET_'+str(i)+' "+string(reduce(tt'+str(i)+',GG)));\nprint("NF_P_TARGET_'+str(i)+' "+string(reduce(PP*tt'+str(i)+',GG)));\n'
script+='quit;\n';base.with_suffix('.sing').write_text(script)
env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu:/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu/singular/MOD',SINGULARPATH='/workspace/as4/work/singular_runtime/root/usr/share/singular/LIB')
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 r=subprocess.run(['work/singular_runtime/root/usr/bin/Singular','-q',str(base.with_suffix('.sing'))],env=env,capture_output=True,text=True,timeout=45,preexec_fn=limit);base.with_suffix('.stdout').write_text(r.stdout);base.with_suffix('.stderr').write_text(r.stderr);print('SUNIT_GF_TARGET_NF_EXIT',r.returncode,time.monotonic()-st,r.stdout[:2500],r.stderr[-300:],flush=True)
except subprocess.TimeoutExpired as ex:
 base.with_suffix('.stdout').write_bytes(ex.stdout or b'');base.with_suffix('.stderr').write_bytes(ex.stderr or b'');print('SUNIT_GF_TARGET_NF_TIMEOUT45',time.monotonic()-st,flush=True)
