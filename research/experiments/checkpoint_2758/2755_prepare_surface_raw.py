from pathlib import Path
src=Path('work/2749_curve_raw_cover.py').read_text();start=src.index('def verify_patch(');end=src.index('patch=verify_patch');body=src[start:end]
# Bivariate gcd is only a search aid; each lower rank cover must pass an actual saturated unit-ideal check.
body=body.replace("KK=s.QQ_I.frac_field(x);base_open=(x*x-1)*(x**3-3*x*x-x-5)*(x**3+x*x-x-9)","KK=s.QQ_I.frac_field(x,r);base_open=r*(x*x-r*r)*((x+3*r)*(x*x-r*r)-8)*((x+r)*(x-r)**2-8)")
body=body.replace('s.Poly(base_open*n3.numer.as_expr()*n3.denom.as_expr(),x,domain=s.QQ_I)','s.Poly(base_open*n3.numer.as_expr()*n3.denom.as_expr(),x,r,domain=s.QQ_I)').replace('s.Poly(poly.as_expr(),x,domain=s.QQ_I)','s.Poly(poly.as_expr(),x,r,domain=s.QQ_I)').replace('.degree()','.total_degree()')
body=body.replace("if common.total_degree()==0:","if common.total_degree()==0 and saturated_unit(minors,KK,allowed,label):")
head='''import sys,json,time,itertools,random,subprocess,os
from pathlib import Path
import sympy as s
from flint import nmod_mat
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from apolar_native_quadratic_filtration import Matrix
from scalar_quarter_fixed_projection_kernel import PAIRS
start=time.monotonic();x,r=s.symbols('x r',real=True);local={'x':x,'r':r,'I':s.I}
# Fresh polynomial graph reconstructs normalized relations in seconds.
src=Path('work/2752_surface_point_cover.py').read_text();src=src[:src.index('# Degree1 vector')];exec(compile(src,'<fresh_surface>','exec'),globals())
B0=B;RR0=RR;W0=W;cy=json.loads(Path('work/2753_surface_exact_cycle.json').read_text());base=cy['D'];F=NativeQuadraticFunctionField(B0,B0.from_sympy(s.sympify(base,locals=local)));B=B0;K=s.QQ_I.frac_field(x,r)
def fb(expr):return F(B.from_sympy(s.sympify(expr,locals=local)))
RR=[[F(co)for co in row]for row in RR0];wd=[F(co)for co in W0];cycle=[[fb(a)+fb(b)*F.generator for a,b in point]for point in cy['points']];points=[[F.zero,F.zero,F.one,F.zero],[F.zero,F.one,-F.one,F.zero]]+cycle
pr=json.loads(Path('work/2744_curve_exact_cycle.json').read_text());prime,im,em,at=pr['embedding'];rat_r=prime-1
literal=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_half_AS4.json').read_text());family=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_curve_generic_AS.json').read_text())
def rat(q):q=s.Rational(q);return int(q.p)*pow(int(q.q),-1,prime)%prime
def evpoly(poly):return sum(rat(s.Rational(str(co)))*pow(at,mon[0],prime)*pow(rat_r,mon[1],prime)for mon,co in poly.to_dict().items())%prime
def evB(c):return(evpoly(c.real)+im*evpoly(c.imag))*pow(evpoly(c.den),-1,prime)%prime
def sample(c):return(evB(c.a)+em*evB(c.b))%prime
assert(em*em-evB(F.square))%prime==0
# At r=-1, the explicit minus-square-root cycle matches the half-point certificate.
print('SURFACE_SAMPLE_POINTS',[[sample(co)for co in p]for p in cycle],flush=True)
oldtable={int(i):edge for i,edge in literal['table'].items()};spaces={0:[]};quotient_points=[];table={}
for idx in oldtable:spaces[idx]=[points[j]for j in literal['spans'][str(idx)]]
def rank(rows):return nmod_mat([[sample(co)for co in row]for row in rows],prime).rank()if rows else 0
for idx,(smaller,row,target)in oldtable.items():
 p=next(p for p in spaces[idx]if rank(spaces[smaller]+[p])==len(spaces[smaller])+1);quotient_points.append(p);table[idx]=(smaller,len(quotient_points)-1,target)
P=K.from_sympy(r*r*((x+3*r)*(x*x-r*r)-8)*((x+r)*(x-r)**2-8)**4/(32*(x+r)**5*(x-r)**6));ROOT=Path.cwd()
def det(M):
 n=len(M);ans=F.zero
 for perm in itertools.permutations(range(n)):
  co=F((-1)**sum(perm[i]>perm[j]for i in range(n)for j in range(i+1,n)))
  for i,j in enumerate(perm):co*=M[i][j]
  ans+=co
 return ans
saturation_records=[]
def saturated_unit(minors,KK,allowed,label):
 polys=[]
 for item in minors:
  pp=s.Poly(s.sympify(item['norm_numerator'],locals=local),x,r,domain=s.QQ_I)
  while pp.total_degree()>0:
   gg=pp.gcd(allowed)
   if gg.total_degree()==0:break
   pp=pp.exquo(gg)
  polys.append(pp.monic().as_expr())
 if any(p==1 for p in polys):saturation_records.append({'label':label,'method':'unit_residual_minor'});return True
 def sing(p):return str(p).replace('**','^').replace('I','ii')
 delta=r*(x*x-r*r)*((x+3*r)*(x*x-r*r)-8)*((x+r)*(x-r)**2-8)
 code='ring R=(0,ii),(x,r,z),dp;minpoly=ii^2+1;option(redSB);ideal I='+','.join(sing(p)for p in polys)+',z*('+sing(delta)+')-1;ideal G=std(I);if(size(G)==1 && G[1]==1){print("EXACT_SATURATED_UNIT");}else{print("NOT_UNIT");print(G);};quit;'
 Path('work/2755_current_rank_cover.sing').write_text(code)
 env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
 try:result=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q','work/2755_current_rank_cover.sing'],capture_output=True,text=True,env=env,timeout=15)
 except subprocess.TimeoutExpired:raise AssertionError(('SATURATION_TIMEOUT_NOT_PROOF',label,len(minors)))
 assert result.returncode==0 and '?'not in result.stdout,(label,result.stdout,result.stderr)
 passed='EXACT_SATURATED_UNIT'in result.stdout
 saturation_records.append({'label':label,'method':'QQi_saturated_unit_ideal','polynomials':list(map(str,polys)),'passed':passed,'raw':result.stdout})
 print('SURFACE_SATURATION',label,len(minors),passed,flush=True)
 if not passed:Path('work/2755_failed_saturation.json').write_text(json.dumps(saturation_records[-1],indent=2)+'\\n')
 return passed
'''
end="""patch=verify_patch([20,21,22,23]);Path('work/2755_surface_raw_cover.json').write_text(json.dumps({'status':'EXACT_ALL_CANDIDATE_CLOSED_SURFACE_RAW_RANK_COVER_PASS','patch':patch,'saturations':saturation_records,'seconds':time.monotonic()-start},separators=(',',':'))+'\\n');print('ALL_CLOSED_SURFACE_RAW_KOSZUL_COVER_PASS',time.monotonic()-start,flush=True)
"""
Path('work/2755_surface_raw_cover.py').write_text(head+body+end)
