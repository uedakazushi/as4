import os,subprocess
from pathlib import Path
G=Path('work/1019_double110_modular/double3_lambda110_off0_basis.txt').read_text().strip();folder=Path('work/1043_double110_modular_radical');folder.mkdir(exist_ok=True);p=folder/'input.sing';p.write_text('LIB "primdec.lib";ring r=1009,(v0,v2,v3,v4,v5,v6,v7,v8,v9,v10,v11,v12,v13,v14,h),dp;ideal J='+G+';ideal R=radical(J);ideal G=std(R);print("DIM");dim(G);print("SIZE");ncols(G);write("'+str((folder/'basis.txt').resolve())+'",string(G));print("RADICAL_DONE");quit;\n');env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
try:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(p)],env=env,capture_output=True,text=True,timeout=55);print(r.stdout);print('STDERR',r.stderr,'RC',r.returncode)
except subprocess.TimeoutExpired:print('TIMEOUT')
