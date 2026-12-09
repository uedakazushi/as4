from pathlib import Path
import json,time,itertools,sys,os,subprocess
import sympy as s
from flint import fmpq_mpoly_ctx,fmpq
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import Y
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
st=time.monotonic();rho,u,v,w=s.symbols('rho u v w',real=True);d=json.loads(Path('work/3381_formIII_half_new_family.json').read_text());X=s.Matrix([[s.sympify(c,locals={'rho':rho})for c in row]for row in d['normalized_SS_to_wedge_graph']]);a,b,c,dd=Y;F=s.Matrix.hstack(*[tensor_quad(q)for q in [a*b,a*dd,b*dd-a*a,c*dd,dd*dd-a*c,b*c+a*a+s.Rational(1,2)*a*c]],*[s.I*q for q in WEDGES]);R=(F*s.eye(6).col_join(X)*(4*rho-1)).applyfunc(s.cancel);ctx=fmpq_mpoly_ctx.get(('rho','u','v','w'),ordering='lex');zero=ctx.constant(0);one=ctx.constant(1)
def pair(expr):
 re,im=s.expand(expr).as_real_imag()
 def cv(x):return ctx.from_dict({m:fmpq(str(c))for m,c in s.Poly(x,rho,u,v,w,domain=s.QQ).terms()})
 return cv(re),cv(im)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def mul(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
M=[[pair(sum(([1,u,v,w][i]*R[4*i+j,k]for i in range(4)),s.Integer(0)))for j in range(4)]for k in range(6)];polys=[]
for rows in itertools.combinations(range(6),4):
 det=(zero,zero)
 for perm in itertools.permutations(range(4)):
  co=(one,zero)
  for i,j in enumerate(perm):co=mul(co,M[rows[i]][j])
  if sum(perm[i]>perm[j]for i in range(4)for j in range(i+1,4))%2:co=(-co[0],-co[1])
  det=add(det,co)
 if det!=(zero,zero):polys.append(det)
print('GENERIC_HALF_POINT_MINORS_READY',len(polys),sum(len(a.to_dict())+len(b.to_dict())for a,b in polys),time.monotonic()-st,flush=True)
def ser(p,prime):
 terms=[]
 for m,c in p.to_dict().items():
  coeff=int(c.numerator)*pow(int(c.denominator),-1,prime)%prime if prime else c
  if coeff:terms.append('('+str(coeff)+')'+''.join('*'+var+('^'+str(int(e))if e!=1 else'')for var,e in zip(['rho','u','v','w'],m)if e))
 return '+'.join(terms)or'0'
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';reports=[]
for prime,limit in [(17,20),(0,60)]:
 code=('ring R=(17,rho),(u,v,w),lp;'if prime else'ring R=(0,rho),(ii,u,v,w),lp;')+'short=0;option(redSB);ideal I='+','.join(ser(a+4*b,prime)if prime else'('+ser(a,0)+')+ii*('+ser(b,0)+')'for a,b in polys)+(''if prime else',ii^2+1')+';ideal G=slimgb(I);print("DIM "+string(dim(G)));if(dim(G)==0){print("VDIM "+string(vdim(G)));}int j;for(j=1;j<=ncols(G);j++){print("GB "+string(G[j]));}quit;\n';name='work/3392_half_point_lex_'+str(prime);Path(name+'.sing').write_text(code)
 try:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',name+'.sing'],env=env,capture_output=True,text=True,timeout=limit)
 except subprocess.TimeoutExpired as e:Path(name+'.txt').write_bytes((e.stdout or b'')+b'\nTIMEOUT\n');rec={'characteristic':prime,'status':'TIMEOUT_NO_CONCLUSION','limit':limit}
 else:Path(name+'.txt').write_text(r.stdout+'\n'+r.stderr);rec={'characteristic':prime,'status':'GENERIC_POINT_COORDINATE_DISCOVERY_NOT_AS_PROOF','returncode':r.returncode,'summary':r.stdout[:4000],'errors':[l for l in r.stdout.splitlines()if l.lstrip().startswith('?')]};print(r.stdout[:4000],flush=True)
 reports.append(rec);Path('work/3392_half_generic_point_module_lex.json').write_text(json.dumps({'status':'GENERIC_POINT_GEOMETRY_DISCOVERY','results':reports,'seconds':time.monotonic()-st},indent=2,default=int)+'\n');print('GENERIC_POINT_GB_RESULT',rec,time.monotonic()-st,flush=True)
