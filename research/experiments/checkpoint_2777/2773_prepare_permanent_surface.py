from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_surface_uniform_AS';proof=json.loads(Path('work/2770_surface_raw_cover.json').read_text());assert proof['status']=='EXACT_ALL_CANDIDATE_CLOSED_SURFACE_RAW_RANK_COVER_PASS';cy=json.loads(Path('work/2753_surface_exact_cycle.json').read_text());half=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_half_AS4.json').read_text());pr=json.loads(Path('work/2744_curve_exact_cycle.json').read_text());family='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_surface_generic_AS.json'
records=[]
for rec in proof['patch']['rank_covers']:
 rr={k:v for k,v in rec.items()if k!='minors'};unit=next((m for m in rec['minors']if m['residual_numerator']=='1'),None);rr['minors']=[unit]if unit is not None else rec['minors'];records.append(rr)
assert len(records)==39 and sum(len(r['minors'])for r in records)==49
inp={'family_input':family,'family_input_sha256':hashlib.sha256(Path(family).read_bytes()).hexdigest(),'point_square':cy['D'],'points':[[['0','0'],['0','0'],['1','0'],['0','0']],[['0','0'],['1','0'],['-1','0'],['0','0']]]+cy['points'],'embedding':pr['embedding'],'spans':half['spans'],'table':half['table'],'full':36,'degree3_minor_patches':[[20,21,22,23]],'candidate_open':'r*(x*x-r*r)*((x+3*r)*(x*x-r*r)-8)*((x+r)*(x-r)**2-8)','rank_covers':records,'scope':'All candidate closed fibers of the explicit two-parameter simultaneous surface, including ramification. No completeness of original candidate chart or global classification.'};Path('research_inputs/'+slug+'.json').write_text(json.dumps(inp,indent=2)+'\n')
original=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_surface_generic_AS.py').read_text();a=original.index("x,r=s.symbols('x r'");b=original.index("print('PASS_ALL_ORIGINAL_SURFACE");fresh=original[a:b].replace('literal[','family[')
head='''"""All candidate closed simultaneous-surface fibers are Koszul AS4.

Fresh original C/R/W; regular apolar coordinates; 39 raw rank covers by 49
specified minors; five exact characteristic-zero saturated unit ideals;
all colon equalities from ideal dimensions and exact inclusions.
"""
import hashlib,itertools,json,os,shutil,subprocess,sys,tempfile,time
from pathlib import Path
from functools import lru_cache
import sympy as s
from flint import fmpq,fmpq_mpoly_ctx,nmod_mat
sys.path.insert(0,str(Path(__file__).resolve().parent))
from scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction,NativeQuadraticFunctionField
from apolar_native_quadratic_filtration import Matrix
ROOT=Path(__file__).resolve().parents[1]
SLUG='''+repr(slug)+'''
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text());assert hashlib.sha256((ROOT/literal['family_input']).read_bytes()).hexdigest()==literal['family_input_sha256'];family=json.loads((ROOT/literal['family_input']).read_text());assert hashlib.sha256((ROOT/family['uniform_kernel_dependency']).read_bytes()).hexdigest()==family['uniform_kernel_dependency_sha256']
'''+fresh+'''
graph=[[B.one if i==j else B.zero for j in range(6)]for i in range(6)]
for i in range(6,12):graph.append([pb(sum((C[i][k]*cofactor[k][j]for k in range(6)),ctx.constant(0)))/pb(Pscaled)for j in range(6)])
RR0=(frame*Matrix(graph,6,B)).data;W0=[co/pb(DP)for co in W]
K=s.QQ_I.frac_field(x,r);ds=s.sympify(literal['point_square'],locals={'x':x,'r':r});assert ds.subs(r,0)==0 and s.diff(ds,r).subs(r,0)!=0;F=NativeQuadraticFunctionField(B,B.from_sympy(ds))
def fb(expr):return F(B.from_sympy(s.sympify(expr,locals={'x':x,'r':r,'I':s.I})))
RR=[[F(co)for co in row]for row in RR0];wd=[F(co)for co in W0];points=[[fb(a)+fb(b)*F.generator for a,b in point]for point in literal['points']];assert points[:2]==[[F.zero,F.zero,F.one,F.zero],[F.zero,F.one,-F.one,F.zero]];cycle=points[2:];assert len(cycle)==4
for p,q in zip(cycle,cycle[1:]+cycle[:1]):assert all(not sum((q[i]*p[j]*RR[4*i+j][k]for i in range(4)for j in range(4)),F.zero)for k in range(6))
prime,im,em,at=literal['embedding'];assert s.isprime(prime)and(im*im+1)%prime==0;rat_r=prime-1
local={'x':x,'r':r,'I':s.I}
def rat(q):q=s.Rational(q);return int(q.p)*pow(int(q.q),-1,prime)%prime
def evpoly(poly):return sum(rat(s.Rational(str(co)))*pow(at,mon[0],prime)*pow(rat_r,mon[1],prime)for mon,co in poly.to_dict().items())%prime
def evB(c):return(evpoly(c.real)+im*evpoly(c.imag))*pow(evpoly(c.den),-1,prime)%prime
def sample(c):return(evB(c.a)+em*evB(c.b))%prime
assert(em*em-evB(F.square))%prime==0
oldtable={int(i):edge for i,edge in literal['table'].items()};spaces={0:[]};table={i:(edge[0],0,edge[2])for i,edge in oldtable.items()}
for idx in table:spaces[idx]=[points[j]for j in literal['spans'][str(idx)]]
P=pb(Pscaled)/(pb(DP)**3)
# Raw typed fractions suffice for the stronger real-denominator audit. No slow
# Gaussian gcd is needed: every accepted raw denominator is a candidate unit.
def raw_fraction(target,value):
 value=B(value);R=target.field.ring;ii=s.QQ_I.from_sympy(s.I)
 def ratco(co):return s.QQ_I.convert(s.QQ(int(co.numerator),int(co.denominator)),s.QQ)
 num={mon:ratco(co)for mon,co in value.real.to_dict().items()}
 for mon,co in value.imag.to_dict().items():num[mon]=num.get(mon,s.QQ_I.zero)+ii*ratco(co)
 den={mon:ratco(co)for mon,co in value.den.to_dict().items()}
 return target.field.raw_new(R.from_dict(num),R.from_dict(den))
B.to_fraction_field=raw_fraction
'''
proto=Path('work/2770_surface_ideal_dimension_cover.py').read_text();a=proto.index('def det(M):');b=proto.index('saturation_records=[]',a);det=proto[a:b]
a=proto.index('def verify_patch(');b=proto.index('patch=verify_patch',a);body=proto[a:b];body=body.replace('D3=det(D3mat);assert D3.norm()','D3=det(D3mat);assert D3==fb(((x+r)*(x-r)**2-8)**4/(64*(x-r)**6*(x+r)**4));assert D3.norm()')
a=body.index(' def rankcert(');b=body.index(' for point in points:',a)
rank=''' def rankcert(M,label,uniform=True,variants=None):
  for row in M.data:
   for co in row:regular(co)
  rr=piv(M.transpose().data,M.rows);rank=len(rr)
  if not rank:assert M.is_zero();return 0
  BB=M.extract(rr,range(M.cols));cc=piv(BB.data,M.cols)
  if rank<min(M.rows,M.cols):
   BI=inverse(BB.extract(range(rank),cc));assert M.equals(M.extract(range(M.rows),cc)*BI*BB),('UPPER',label)
  if not uniform:return rank
  rec=templates[tuple(label)];assert rec['shape']==[M.rows,M.cols]and rec['rank']==rank
  residuals=[];minors=[]
  for item in rec['minors']:
   assert item['variant']==0
   square=M.extract(item['rows'],item['cols']);assert square.rows==square.cols==rank
   dd=det(square.data);nn=dd.norm();assert nn;assert native_unit(nn.den)
   pp=norm_residual(nn);residuals.append(pp);minors.append({'rows':item['rows'],'cols':item['cols'],'residual_numerator':str(pp.as_expr())})
  if not any(pp.total_degree()==0 for pp in residuals):unit_certificates.append(exact_unit(residuals,label))
  records.append({'label':label,'shape':[M.rows,M.cols],'rank':rank,'minors':minors});print('UNIFORM_SURFACE_RAW_RANK_PASS',label,flush=True)
  return rank
'''
body=body[:a]+rank+body[b:];body=body.replace("return {'patch_rows':patch_rows", "return {'patch_rows':patch_rows")
cas='''templates={tuple(rec['label']):rec for rec in literal['rank_covers']};assert len(templates)==39
unit_certificates=[]
def exact_unit(polys,label):
 def sing(p):
  terms=[]
  for mon,co in p.terms():
   re,im=s.expand(co).as_real_imag();coef='('+str(re)+'+('+str(im)+')*ii)';factors=['('+str(v)+'^'+str(int(e))+')'for v,e in zip([x,r],mon)if e];terms.append(coef+('*'+'*'.join(factors)if factors else ''))
  return '+'.join(terms)if terms else '0'
 delta=s.Poly(s.sympify(literal['candidate_open'],locals=local),x,r,domain=s.QQ_I)
 source='ring R=(0,ii),(x,r,z),dp;minpoly=ii^2+1;short=0;option(redSB);ideal J='+','.join(sing(p)for p in polys)+',z*('+sing(delta)+')-1;ideal G=std(J);if(size(G)!=1 || G[1]!=1){ERROR("Expected exact unit ideal");}print("EXACT_SURFACE_UNIT_PASS");quit;'
 singular=os.environ.get('AS4_SINGULAR')or shutil.which('Singular')or'/workspace/as4-cas/root/usr/bin/Singular';assert Path(singular).is_file(),'Exact Singular is required for five explicit unit-ideal replays'
 env=os.environ.copy();lib=Path(singular).resolve().parent.parent/'lib/x86_64-linux-gnu'
 if lib.exists():env['LD_LIBRARY_PATH']=str(lib)+(':'+env['LD_LIBRARY_PATH']if env.get('LD_LIBRARY_PATH')else'');env['SINGULAR_PROCS_DIR']=str(lib/'singular/MOD')
 version=subprocess.run([singular,'--dump-versiontuple'],env=env,text=True,capture_output=True,timeout=10);assert version.returncode==0 and version.stdout.strip().startswith('4.4.1')
 with tempfile.TemporaryDirectory(prefix='as4-surface-unit-')as folder:
  path=Path(folder)/'unit.sing';path.write_text(source);result=subprocess.run([singular,'-q',str(path)],env=env,text=True,capture_output=True,timeout=30)
  assert result.returncode==0 and'EXACT_SURFACE_UNIT_PASS'in result.stdout and not any(line.lstrip().startswith('?')for line in result.stdout.splitlines())and not result.stderr.strip(),(label,result.stdout[-2000:],result.stderr)
 return {'label':label,'method':'Exact QQ(i)[x,r,z] std unit ideal with z*candidate_open-1','polynomials':[str(p.as_expr())for p in polys],'source':source,'source_sha256':hashlib.sha256(source.encode()).hexdigest(),'singular_version':version.stdout.strip(),'output':result.stdout.strip()}
'''
end='''patches=[verify_patch(rows)for rows in literal['degree3_minor_patches']];assert len(patches)==1 and len(patches[0]['rank_covers'])==39;assert sum(len(r['minors'])for r in patches[0]['rank_covers'])==49 and len(unit_certificates)==5
report={'status':'PASS_ALL_CANDIDATE_CLOSED_SIMULTANEOUS_SURFACE_KOSZUL_AS4','scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'candidate_open':literal['candidate_open'],'point_square':literal['point_square'],'original_border_Pfaffians':15,'original_cyclic_coefficients':256,'apolar_dimensions':[1,4,6,4,1],'finite_nonzero_ideals':11,'rank_conditions':39,'selected_norm_minors':49,'exact_QQi_saturated_unit_ideals':unit_certificates,'patches':patches,'colon_method':'S/U is one-dimensional in each closed fiber and U subset S by literal generator indices; ES=EU+Ev gives every colon dimension from certified ideal dimensions. Exact inclusions checked for every generator of S and every degree, so all eleven colon equalities hold.','ramification_handled':'No inversion of D; norm-unit lower rank covers include h=0 fibers.','AS_inference':'All closed apolar fibers have a finite left Koszul filtration and hence are quadratic Koszul Frobenius. Their quadratic dual is precisely the original six-relation algebra, so AS4 and H=(1-t)^(-4).','full_isomorphisms':'Exists zeta^3=1 with (xprime,rprime)=(zeta^2*x,zeta^2*r); equivalently xprime/rprime=x/r and rprime^3=r^3; all Aut_gr=Gm.','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Explicit surface only; no complete original candidate-chart coverage or irreducible-moduli-component assertion.','Global classification, independent audit and novelty research remain open.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,separators=(',',':'))+'\\n');print('PASS_ALL_CLOSED_SIMULTANEOUS_SURFACE_KOSZUL_AS4',time.monotonic()-start,flush=True)
'''
Path('code/verify_'+slug+'.py').write_text(head+det+cas+body+end)
