"""Finite-field point discovery at the new closed simultaneous parameter s=1/2."""
import sys,json,time,itertools,subprocess,os
from pathlib import Path
import sympy as s
from flint import nmod_mat
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS,Y
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
start=time.monotonic();prime=1009;im=469;at=s.Rational(1,2);x=s.Symbol('x',real=True);lit=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_curve_generic_AS.json').read_text());vals=[s.cancel(s.sympify(c,locals={'x':x}).subs(x,at))for c in lit['u']];xx,yy,u,w=s.symbols('x y u w',real=True);params=[xx,yy,u,w];chart=next(c for c in json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text())['charts']if c['chart']=='v_one');ys=(at*at-1)/4;N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({xx:at,yy:ys,u:1,w:0})for c in row]for row in chart['polynomial_kernel']])
def mod(c):
 a,b=s.expand(c).as_real_imag()
 def rational(v):v=s.Rational(v);return int(v.p)*pow(int(v.q),-1,prime)%prime
 return(rational(a)+im*rational(b))%prime
CC=[[0]*12 for j in range(12)]
for co,(i,j)in zip(N*s.Matrix(vals),PAIRS):CC[i][j]=mod(co);CC[j][i]=-CC[i][j]%prime
A=nmod_mat([row[:6]for row in CC[:6]],prime);graph=nmod_mat([row[:6]for row in CC],prime)*A.inv();a,b,c,d=Y;frame0=s.Matrix.hstack(*[tensor_quad(q)for q in[a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+b*c+at*a*a+ys*a*c]],*[s.I*q for q in WEDGES]);frame=nmod_mat([[mod(co)for co in row]for row in frame0.tolist()],prime);R=frame*graph;WW=frame*nmod_mat(CC,prime)*frame.transpose();ww=[int(co)for row in WW.tolist()for co in row]
# Store original modular matrices for reproducible subsequent point/colon discovery.
Path('work/2727_simultaneous_half_GF_data.json').write_text(json.dumps({'status':'GF_DISCOVERY_ONLY','prime':prime,'i_mod':im,'s':'1/2','R':[[int(c)for c in row]for row in R.tolist()],'W':ww},separators=(',',':'))+'\n')
from sympy.polys.rings import ring
Ring,*p=ring(s.symbols('p:4'),s.GF(prime));M=[[sum((Ring.domain.convert(int(R[4*i+j,k]))*p[j]for j in range(4)),Ring.zero)for k in range(6)]for i in range(4)]
def det(cols):
 out=Ring.zero
 for perm in itertools.permutations(range(4)):
  term=Ring.domain.convert((-1)**sum(perm[i]>perm[j]for i in range(4)for j in range(i+1,4)))
  for i,j in enumerate(perm):term*=M[i][cols[j]]
  out+=term
 return out
polys=[det(cols).as_expr().subs({s.Symbol('p0'):1})for cols in itertools.combinations(range(6),4)];source='ring r=1009,(p1,p2,p3),dp;option(redSB);ideal J='+','.join(str(s.expand(p)).replace('**','^')for p in polys)+';ideal G=std(J);print("HALF_GF_POINT_LOCUS");print(dim(G));print(vdim(G));print(G);if(dim(G)==0){ring lex=1009,(p1,p2,p3),lp;ideal L=fglm(r,G);print("HALF_GF_LEX");print(L);}quit;\n';p=Path('work/2727_simultaneous_half_GF_points.sing');p.write_text(source);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';out=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(p)],capture_output=True,text=True,env=env,timeout=30);Path('work/2727_simultaneous_half_GF_points_raw.txt').write_text(out.stdout+out.stderr);assert out.returncode==0 and not any(line.lstrip().startswith('?')for line in out.stdout.splitlines());print('HALF_GF_POINT_GB_PASS',time.monotonic()-start,flush=True);print(out.stdout[:2500],flush=True)
