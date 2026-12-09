from pathlib import Path
import os,subprocess,time,json
s=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_global_split_linear_kernel.py').read_text().split('# v4 is')[0].replace("point=inp['point']","point=[0,0,3]");exec(compile(s,'fresh_Q_GF_only','exec'))
C0=[[evaluateq if False else zero for j in range(12)]for i in range(12)]
# C and principal Pf P are available from the fresh setup.
P=pf(tuple(range(6)))
polys=Q+[P-1];sing='ring r='+str(p)+',('+','.join('u'+str(j)for j in range(9))+'),dp;\nshort=0;\nideal I='+','.join(str(q)for q in polys if q)+';\nideal G=std(I);\nprint("Q_ONLY_DIM="+string(dim(G)));\nprint("Q_ONLY_LENGTH="+string(vdim(G)));\nprint("GF_Q_PROBE_DONE");quit;\n';path=Path('work/4043_t_axis_GF_ideal_probe.sing');path.write_text(sing);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,capture_output=True,text=True,timeout=45);print(r.stdout,r.stderr);assert r.returncode==0 and'?'not in r.stdout and'GF_Q_PROBE_DONE'in r.stdout
