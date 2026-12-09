"""Complete fixed projection via 58 original QQ identities, exact zero-chart ideals,
quartic-field growth exclusion, and the proved nonzero-coordinate chart.
"""
import gzip,hashlib,itertools,json,sys,time,os,shutil,subprocess,tempfile
from sympy.polys.matrices import DomainMatrix as DM
from pathlib import Path
from functools import lru_cache
import sympy as s
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
sys.path.insert(0,str(Path(__file__).resolve().parent))
from scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from exact_multivariate_hilbert import hilbert
from scalar_quarter_native_pfaffians import native_pfaffians
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_two_point_balanced_nondeg_form_II_fixed_x1_y1_complete'
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text())
for key in ['uniform_kernel_dependency','proved_nonzero_chart','witness_stream']:assert hashlib.sha256((ROOT/literal[key]).read_bytes()).hexdigest()==literal[key+'_sha256']
assert json.loads((ROOT/literal['proved_nonzero_chart']).read_text())['status']=='PASS_COMPLETE_ORIGINAL_FIXED_X1_Y1_U11_NONZERO_CANDIDATE_CHART'
x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];ch=next(c for c in json.loads((ROOT/literal['uniform_kernel_dependency']).read_text())['charts']if c['chart']=='v_one');N=s.Matrix([[s.sympify(co,locals={str(p):p for p in params}).subs({x:1,y:1,u:1,w:0})for co in row]for row in ch['polynomial_kernel']]);assert N.shape==(66,12)and not any(co.free_symbols for co in N)
nn=native_pfaffians(N,(s.Symbol('unused'),),());ctx=nn['context'];g=ctx.gens();P=nn['SS'];assert P
cache={};counts=[];seen=[]
with gzip.open(ROOT/literal['witness_stream'],'rt')as stream:
 for record in map(json.loads,stream):
  index=int(record['index']);assert index==len(seen);seen.append(index);q=fmpq_mpoly(record['target'],ctx);assert q==fmpq_mpoly(literal['quadratic_targets'][index],ctx)
  answer=ctx.constant(0);indices=set()
  for j,co in record['witness']:
   assert j not in indices;indices.add(j);co=fmpq(co);assert co
   if j not in cache:
    ix,k=literal['source_descriptors'][j];assert len(ix)==8 and len(set(ix))==8 and all(0<=h<12 for h in ix)and 0<=k<12;cache[j]=nn['pfaffian'](tuple(ix))*g[k]
   answer+=co*cache[j]
  assert answer==P*q;counts.append(len(indices));print('ORIGINAL_QQ_ZERO_CHART_NECESSITY_PASS',index,len(indices),flush=True)
assert seen==list(range(58))
pfs=[nn['pfaffian'](tuple(range(6))+pair)for pair in itertools.combinations(range(6,12),2)];targets=literal['quadratic_targets'];assert len(targets)==58
p='v8';q='v9';model=['v11','v10-1','v0+v8-1','v1-v8-2*v9+2','v2-v8-v9+1','v3+v8+v9-1','2*v4-v8','v5-1','v6-v8-v9','v7-v8-2*v9','v8^2+v9^2+2*v9-2','2*v8*v9+v9^2-v8-3*v9+2','h*('+str(P)+')-1'];base='ring R=0,(h,'+','.join('v'+str(j)for j in range(12))+'),dp;short=0;option(redSB);\n';original=','.join(targets+list(map(str,pfs))+['h*('+str(P)+')-1','v11']);singular=os.environ.get('AS4_SINGULAR')or shutil.which('Singular')or'/workspace/as4-cas/root/usr/bin/Singular';assert Path(singular).is_file();env=os.environ.copy();lib=Path(singular).resolve().parent.parent/'lib/x86_64-linux-gnu'
if lib.exists():env['LD_LIBRARY_PATH']=str(lib)+(':'+env['LD_LIBRARY_PATH']if env.get('LD_LIBRARY_PATH')else'');env['SINGULAR_PROCS_DIR']=str(lib/'singular/MOD')
version=subprocess.run([singular,'--dump-versiontuple'],env=env,text=True,capture_output=True,timeout=10);assert version.returncode==0 and version.stdout.strip().startswith('4.4.1');result=[]
for tag,fix in [('zero','v10'),('one','v10-1')]:
 source=base+'ideal J='+original+','+fix+';ideal G=slimgb(J);\n'
 if tag=='zero':source+='if(ncols(G)!=1 || G[1]!=1){ERROR("Expected unit ideal");};'
 else:source+='ideal M='+','.join(model)+';ideal GM=slimgb(M);ideal A=reduce(M,G);ideal B=reduce(J,GM);int j;for(j=1;j<=ncols(A);j++){if(A[j]!=0){ERROR("Model inclusion failed");}}for(j=1;j<=ncols(B);j++){if(B[j]!=0){ERROR("Original inclusion failed");}};'
 source+='print("EXACT_SELECTED_ZERO_CHART_'+tag.upper()+'_PASS");print(ncols(G));print(dim(G));print(G);quit;\n';
 with tempfile.TemporaryDirectory(prefix='as4-fixed-zero-')as folder:
  path=Path(folder)/'input.sing';path.write_text(source);rr=subprocess.run([singular,'-q',str(path)],env=env,text=True,capture_output=True,timeout=30)
 assert rr.returncode==0 and not any(l.lstrip().startswith('?')for l in rr.stdout.splitlines())and('EXACT_SELECTED_ZERO_CHART_'+tag.upper()+'_PASS')in rr.stdout,(rr.stdout,rr.stderr);result.append({'tag':tag,'source':source,'output':rr.stdout});print('EXACT_SELECTED_ZERO_CHART_CASE_PASS',tag,time.monotonic()-start,flush=True)
z=s.Symbol('z');f=5*z**4-2*z**3-2*z*z-2*z+2;pol=s.Poly(s.expand(f.subs(z,z-s.I)*f.subs(z,z+s.I)),z,domain=s.QQ);assert pol.is_irreducible;assert s.Poly(f,z,domain=s.QQ_I).is_irreducible;F=s.QQ.algebraic_field((pol,z));aa=F.unit;ff=s.Poly(s.expand(f.subs(z,z-s.I)),z,domain=s.QQ_I);A=sum(s.expand(c).as_real_imag()[0]*z**j for(j,),c in ff.terms());B=sum(s.expand(c).as_real_imag()[1]*z**j for(j,),c in ff.terms())
def ev(poly):
 pp=s.Poly(poly,z,domain=s.QQ);return sum((F.from_sympy(c)*aa**j for(j,),c in pp.terms()),F.zero)
ii=-ev(A)/ev(B);q=aa-ii;assert ii*ii==-F.one and 5*q**4-2*q**3-2*q*q-2*q+2==F.zero;p=-(q-1)*(q-2)/(2*q-1);assert p*p+q*q+2*q-2==F.zero and 2*p*q+q*q-p-3*q+2==F.zero
values=[1-p,p+2*q-2,p+q-1,1-p-q,p/2,F.one,p+q,p+2*q,p,q,F.one,F.zero];C=[[F.zero for j in range(12)]for i in range(12)]
for row,(i,j)in zip(N.tolist(),PAIRS):co=sum((F.from_sympy(c)*v for c,v in zip(row,values)),F.zero);C[i][j]=co;C[j][i]=-co
@lru_cache(None)
def pf(ix):
 if not ix:return F.one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),F.zero)
P=pf(tuple(range(6)));assert P
for i,j in itertools.combinations(range(6,12),2):assert not pf(tuple(range(6))+(i,j))
CC=DM(C,(12,12),F);AA=CC.extract(range(6),range(6));graph=CC.extract(range(12),range(6))*AA.inv();assert(CC-graph*AA*graph.transpose()).is_zero_matrix
a,b,c,d=Y;frame0=s.Matrix.hstack(*[tensor_quad(v)for v in[a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+b*c+a*a+a*c]],*[s.I*v for v in WEDGES])
def gauss(co):re,im=s.expand(co).as_real_imag();return F.from_sympy(re)+ii*F.from_sympy(im)
frame=DM([[gauss(co)for co in row]for row in frame0.tolist()],(16,12),F);RR=(frame*graph).to_list();WW=frame*CC*frame.transpose();wd=[co for row in WW.to_list()for co in row];assert all(wd[RIGHT[j]]+ii*wd[j]==F.zero for j in range(256));print('EXACT_QUARTIC_FIELD_ORIGINAL_CANDIDATE_PASS',time.monotonic()-start,flush=True)
relations=[[(i,j,RR[4*i+j][k])for i,j in itertools.product(range(4),repeat=2)if RR[4*i+j][k]]for k in range(6)];H,steps=hilbert(relations,F,6);print('EXACT_ZERO_CHART_PRIMAL_H',H,time.monotonic()-start,flush=True)
def ser(co):return list(map(str,co.to_list()))
assert H==[1,4,10,20,35,56,88]
# Both conics eliminate to the separable irreducible quartic, with no denominator boundary.
qq,pp=s.symbols('qq pp');quartic=s.Poly(5*qq**4-2*qq**3-2*qq**2-2*qq+2,qq,domain=s.QQ)
assert quartic.is_irreducible and s.Poly(quartic.as_expr(),qq,domain=s.QQ_I).is_irreducible and quartic.discriminant()!=0 and quartic.eval(s.Rational(1,2))!=0
C1=pp*pp+qq*qq+2*qq-2;C2=2*pp*qq+qq*qq-pp-3*qq+2;pformula=-(qq-1)*(qq-2)/(2*qq-1);assert s.cancel(C1.subs(pp,pformula)*(2*qq-1)**2-quartic.as_expr())==0 and s.cancel(C2.subs(pp,pformula))==0
report={'status':'PASS_COMPLETE_ORIGINAL_FIXED_X1_Y1_AS_CLASSIFICATION','scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'original_QQ_membership_identities':58,'nonzero_witness_coefficients':counts,'exact_zero_chart_CAS_cases':result,'singular_version':version.stdout.strip(),'zero_chart_normalization':'u10=0 gives exact unit ideal; therefore normalize u10=1','zero_chart_candidates':4,'zero_chart_conics':['p²+q²+2q-2','2pq+q²-p-3q+2'],'zero_chart_quartic':str(quartic.as_expr()),'quartic_discriminant':str(quartic.discriminant()),'primitive_degree8':str(pol.as_expr()),'i_as_primitive':ser(ii),'q_as_primitive':ser(q),'P_as_primitive':ser(P),'zero_chart_H':H,'growth_steps':steps,'growth_exclusion':'A6=88 exceeds target84 for every embedding fixing QQ(i); the quartic is irreducible over QQ(i)','remaining_AS_classes':2,'nonzero_chart_dependency':literal['proved_nonzero_chart'],'Aut_gr_of_AS_classes':'Gm','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Only fixed projection x=y=1, P nonzero, for a fixed cyclic sign; all-parameter original candidate coverage and global AS4 classification remain open.','Independent audit and novelty research remain open.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,separators=(',',':'))+'\n');print('PASS_COMPLETE_FIXED_PROJECTION_AS_CLASSIFICATION',time.monotonic()-start,flush=True)
