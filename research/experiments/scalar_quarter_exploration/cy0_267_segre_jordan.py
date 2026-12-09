import sys,json,itertools,time
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from verify_scalar_quarter_three_commutators_complete import pf
src=json.load(open('certificates/scalar_quarter_line_transverse_projections_certificate.json'))['all_six_projection_kernels'][0]; B0=s.Matrix(src['coefficient_matrix']);tt=s.symbols('t:7');h,x,y=s.symbols('h x y');out=[]
for T,U in itertools.product('0NS',repeat=2):
 sub={tt[0]:h,tt[1]:int(T=='N'),tt[2]:int(U=='N'),tt[3]:((x if T=='S' else 0)+(y if U=='S' else s.S.Zero))/2,tt[4]:((y if U=='S' else 0)-(x if T=='S' else s.S.Zero))/2,tt[5]:0,tt[6]:0}
 B=B0.subs(sub);vs=[h]+([x]if T=='S'else[])+([y]if U=='S'else[])
 pp=[s.factor(pf(B.extract(I,I))) for I in itertools.combinations(range(10),8)];G=s.groebner([p for p in pp if p],*vs,extension=s.I);ss=s.factor(pf(B[:4,:4]))
 p6=[s.factor(pf(B.extract(I,I))) for I in itertools.combinations(range(10),6)];g6=s.groebner([p for p in p6 if p],*vs,extension=s.I)
 print(T+U,'Pf8',list(G),'Pf6',list(g6),'SS',ss,flush=True)
 out.append({'case':T+U,'B':[[str(z) for z in row]for row in B.tolist()],'pf8':list(map(str,G)),'pf6':list(map(str,g6)),'SSpf':str(ss)})
Path('work/267_segre_jordan.json').write_text(json.dumps(out,indent=2)+'\n')
