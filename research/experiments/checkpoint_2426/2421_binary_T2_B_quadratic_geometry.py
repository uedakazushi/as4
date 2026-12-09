"""Finite-field geometry of the new four-dimensional B quadratic space."""
import sys,json,itertools,os
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_nonreduced_211_cas import replay
d=json.loads(Path('work/2419_binary_T2_B_quadratic_space.json').read_text());case=d['results'][1];p=d['prime'];tp=case['parameter_mod_p'];mon=list(itertools.combinations_with_replacement(range(4),2));qq=[]
for vec in case['pure_B_quadratic_kernel_vectors']:
 qq.append('+'.join(str(c)+'*b'+str(i)+'*b'+str(j)for(i,j),c in zip(mon,vec)if c))
script='ring R='+str(p)+',(b0,b1,b2,b3),dp;\nshort=0;option(redSB);\nLIB "primdec.lib";\nLIB "elim.lib";\nideal I='+','.join(qq)+';\nideal G=std(I);\nprint("B_QUAD_IDEAL_DIMENSION");dim(G);\nprint("B_QUAD_IDEAL_DEGREE");degree(G);\nG;\nlist PP=minAssGTZ(I);\nprint("B_MINIMAL_PRIMES");PP;\nideal H=b1-4*b3-'+str(tp)+'*(3*b0+2*b2);\nlist SS=sat(I,H);\nprint("B_OFF_OLD_PLANE_SATURATION");SS[1];\nprint("GF_T2_B_QUADRATIC_GEOMETRY_DISCOVERY_ONLY_PASS");\nquit;\n'
Path('work/2421_binary_T2_B_quadratic_geometry.sing').write_text(script);os.environ['AS4_SINGULAR']='/tmp/as4-cas-clean/root/usr/bin/Singular'
rec=replay(script,'T2_B_quadratic_geometry',subdir='binary_T2_discovery',marker='GF_T2_B_QUADRATIC_GEOMETRY_DISCOVERY_ONLY_PASS',timeout=30,return_stdout=True);rec['scope']='FINITE FIELD DISCOVERY ONLY; necessary quadratic space needsexactQQsqrt2 lift';Path('work/2421_binary_T2_B_quadratic_geometry.json').write_text(json.dumps(rec,indent=2)+'\n');print(rec['stdout'],flush=True)
