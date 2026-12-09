"""Original closed six relations and point scheme over QQ(i), with explicit coefficient-field control."""
import sys,json,time,itertools,subprocess,os
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
start=time.monotonic();at=s.Rational(1,2);x=s.Symbol('x',real=True);literal=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_curve_generic_AS.json').read_text());vv=s.Matrix([s.cancel(s.sympify(c,locals={'x':x}).subs(x,at))for c in literal['u']]);xx,yy,u,w=s.symbols('x y u w',real=True);params=[xx,yy,u,w];ys=(at*at-1)/4;chart=next(c for c in json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text())['charts']if c['chart']=='v_one');N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({xx:at,yy:ys,u:1,w:0})for c in row]for row in chart['polynomial_kernel']]);C=s.zeros(12)
for co,(i,j)in zip(N*vv,PAIRS):C[i,j]=co;C[j,i]=-co
CC=DM.from_Matrix(C).convert_to(s.QQ_I);A=CC.extract(range(6),range(6));graph=CC.extract(range(12),range(6))*A.inv();assert(CC-graph*A*graph.transpose()).is_zero_matrix
a,b,c,d=Y;frame=DM.from_Matrix(s.Matrix.hstack(*[tensor_quad(q)for q in[a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+b*c+at*a*a+ys*a*c]],*[s.I*q for q in WEDGES])).convert_to(s.QQ_I);RR=frame*graph;WW=frame*CC*frame.transpose();W=[co for row in WW.to_list()for co in row];ii=s.QQ_I.convert(s.I);assert all(W[RIGHT[j]]+ii*W[j]==s.QQ_I.zero for j in range(256));rels=[[s.QQ_I.to_sympy(co)for co in row]for row in RR.to_list()]
Path('work/2730_half_original_data.json').write_text(json.dumps({'scope':'Original closed point s1/2 only; AS not yetproved','compact_u':list(map(str,vv)),'C':[[str(c)for c in row]for row in C.tolist()],'R':[[str(c)for c in row]for row in rels],'W':[str(s.QQ_I.to_sympy(co))for co in W]},separators=(',',':'))+'\n')
from sympy.polys.rings import ring
PR,*pp=ring(s.symbols('p:4'),s.QQ_I);M=[[sum((PR.domain.from_sympy(rels[4*i+j][k])*pp[j]for j in range(4)),PR.zero)for k in range(6)]for i in range(4)]
def det(cols):
 out=PR.zero
 for perm in itertools.permutations(range(4)):
  term=PR.domain.convert((-1)**sum(perm[i]>perm[j]for i in range(4)for j in range(i+1,4)))
  for i,j in enumerate(perm):term*=M[i][cols[j]]
  out+=term
 return out
equations=[det(cols).as_expr().subs({s.Symbol('p0'):1})for cols in itertools.combinations(range(6),4)];source='ring r=(0,ii),(p1,p2,p3),dp;minpoly=ii^2+1;number control=ii^2+1;if(control!=0){ERROR("CoefficientFieldControlFailed");}ideal J='+','.join(str(s.expand(p)).replace('**','^').replace('I','ii')for p in equations)+';option(redSB);ideal G=std(J);print("QQI_HALF_POINT_FIELD_CONTROL_PASS");print(dim(G));print(vdim(G));print(G);if(dim(G)!=0){ERROR("NotZeroDimensional");}ring lex=(0,ii),(p1,p2,p3),lp;minpoly=ii^2+1;ideal L=fglm(r,G);print("QQI_HALF_LEX");print(L);quit;\n';p=Path('work/2730_half_closed_QQi_points.sing');p.write_text(source);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';proc=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(p)],capture_output=True,text=True,env=env,timeout=45);Path('work/2730_half_closed_QQi_points_raw.txt').write_text(proc.stdout+proc.stderr);assert proc.returncode==0 and not any(line.lstrip().startswith('?')for line in proc.stdout.splitlines());assert 'QQI_HALF_POINT_FIELD_CONTROL_PASS'in proc.stdout and'QQI_HALF_LEX'in proc.stdout;print('ORIGINAL_HALF_QQI_POINT_SCHEME_PASS',time.monotonic()-start,flush=True);print(proc.stdout[:900],flush=True)
