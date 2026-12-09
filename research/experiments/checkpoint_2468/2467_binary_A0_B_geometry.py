import sys,json,os,itertools
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_nonreduced_211_cas import replay
os.environ['AS4_SINGULAR']='/tmp/as4-cas-clean/root/usr/bin/Singular';j=json.loads(Path('work/2466_binary_A0_B_quadratic_space.json').read_text());r=j['results'][1];mons=r['pure_B_quadratic_monomials'];forms=[]
for row in r['pure_B_quadratic_kernel_vectors']:forms.append('+'.join(f'{a}*v{i}*v{k}'for a,(i,k)in zip(row,mons)if a))
src='LIB "primdec.lib";\nring R=1249,(v1,v2,v8,v9),dp;\nshort=0;\nideal I='+','.join(forms)+';\nideal G=std(I);\nG;\nprint("HOMOG_DIM="+string(dim(G)));\nlist L=minAssGTZ(I);L;\nideal J=std(I+ideal(3*v1+2*v8-1));\nJ;\nprint("D1_DIM="+string(dim(J)));\nprint("D1_LENGTH="+string(vdim(J)));\nideal Z=std(I+ideal(3*v1+2*v8));Z;\nprint("D0_DIM="+string(dim(Z)));\nprint("A0_GF_GEOMETRY_PASS");\nquit;\n';Path('work/2467_binary_A0_B_geometry.sing').write_text(src);result=replay(src,'A0_B_quadratic_geometry',subdir='binary_A0_discovery',marker='A0_GF_GEOMETRY_PASS',timeout=30,return_stdout=True);Path('work/2467_binary_A0_B_geometry.json').write_text(json.dumps({'scope':'GF ONLY discovery, notchar0classification','result':result},indent=2)+'\n');print(result['stdout'])
