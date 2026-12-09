import sys,json,itertools,os,subprocess,time
from pathlib import Path
ns={};body=Path('work/2628_y_extra_GF_filtration_search.py').read_text().split('ideals={}')[0].replace('at=-2','at=-1');exec(body,ns);globals().update(ns)
from sympy.polys.rings import ring
RR,*p=ring(s.symbols('p:4'),s.GF(prime));M=[[sum((RR.domain.convert(coords[2][4*i+j][k])*p[j]for j in range(4)),RR.zero)for k in range(6)]for i in range(4)]
def det(cols):
 out=RR.zero
 for perm in itertools.permutations(range(4)):
  term=RR.domain.convert((-1)**sum(perm[i]>perm[j]for i in range(4)for j in range(i+1,4)))
  for i,j in enumerate(perm):term*=M[i][cols[j]]
  out+=term
 return out
equations=[det(cols).as_expr().subs({s.Symbol('p0'):1})for cols in itertools.combinations(range(6),4)]
source='ring r='+str(prime)+',(p1,p2,p3),dp;\nideal J='+','.join(str(s.expand(e)).replace('**','^')for e in equations)+';\noption(redSB);ideal G=std(J);\nprint("POINT_RANKDROP_DONE");print(ncols(G));print(dim(G));print(vdim(G));print(G);ring lex=1009,(p1,p2,p3),lp;ideal L=fglm(r,G);print("LEX_RANKDROP_R_MINUS_ONE");print(L);print(factorize(L[1]));quit;\n'
path=Path('work/2654_rminusone_rankdrop_points.sing');path.write_text(source)
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
res=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,capture_output=True,text=True,timeout=30);Path('work/2654_rminusone_rankdrop_points_raw.txt').write_text(res.stdout+res.stderr);print(res.stdout,res.stderr,flush=True)
