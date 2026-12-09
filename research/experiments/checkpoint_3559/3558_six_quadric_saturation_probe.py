from pathlib import Path
import json,subprocess,os,time
st=time.monotonic()
s=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.py').read_text().split("report={'status'")[0].replace('ROOT=Path(__file__).resolve().parents[1]','ROOT=Path.cwd()');exec(compile(s,'freshsixQQ','exec'))
qs=[str(q.compose(*v[:-1],qc.constant(1),qc.constant(2),qc.constant(3),qc.constant(7)))for q in six];pp=str(P.compose(*v[:-1],qc.constant(1),qc.constant(2),qc.constant(3),qc.constant(7)))
lines=['LIB "elim.lib";','ring r=1009,('+','.join('v'+str(j)for j in range(11))+'),dp;','ideal I='+','.join(qs)+';','ideal G=std(I);','print("INITIAL_DIM");print(dim(G));print(size(G));','poly P='+pp+';','ideal S=sat(G,ideal(P))[1];','S=std(S);','print("SATURATED_DIM_SIZE");print(dim(S));print(size(S));','print(S);','print("SIX_QUADRIC_SATURATION_COMPLETE");quit;'];src=Path('work/3558_six_quadric_saturation.sing');src.write_text('\n'.join(lines)+'\n');env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
try:
 r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(src)],text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,env=env,timeout=90);status='COMPLETE'if r.returncode==0 and '?'not in r.stdout and 'SIX_QUADRIC_SATURATION_COMPLETE'in r.stdout else 'ERROR';Path('work/3558_saturation_output.txt').write_text(r.stdout)
except subprocess.TimeoutExpired as e:status='TIMEOUT';Path('work/3558_saturation_output.txt').write_text((e.stdout or b'').decode())
print(status,time.monotonic()-st,flush=True)
