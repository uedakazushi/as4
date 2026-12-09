"""All candidate closed simultaneous-surface fibers are Koszul AS4.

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
SLUG='scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_surface_uniform_AS'
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text());assert hashlib.sha256((ROOT/literal['family_input']).read_bytes()).hexdigest()==literal['family_input_sha256'];family=json.loads((ROOT/literal['family_input']).read_text());assert hashlib.sha256((ROOT/family['uniform_kernel_dependency']).read_bytes()).hexdigest()==family['uniform_kernel_dependency_sha256']
x,r=s.symbols('x r',real=True);local={'x':x,'r':r};nums=[s.sympify(c,locals=local)for c in family['numerators']];den=[s.sympify(c,locals=local)for c in family['denominators']];values=[s.cancel(a/b)for a,b in zip(nums,den)];assert len(values)==12 and values[11]==1
expected_den=[32*(x+r)**4*(x-r)**5,8*(x*x-r*r)**2,16*(x*x-r*r)**2,4*(x+r)**2*(x-r)**3,16*(x*x-r*r)**2,8*(x+r)**2*(x-r),16*(x+r)*(x-r)**2,32*(x*x-r*r),8*(x*x-r*r)**2,s.Integer(16),4*(x*x-r*r),s.Integer(1)];assert all(s.expand(a-b)==0 for a,b in zip(den,expected_den))
y=(x*x-r*r)/4;xx,yy,u,w=s.symbols('x y u w',real=True);params=[xx,yy,u,w];chart=next(c for c in json.loads((ROOT/family['uniform_kernel_dependency']).read_text())['charts']if c['chart']=='v_one');N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({xx:x,yy:y,u:1,w:0})for c in row]for row in chart['polynomial_kernel']]);D=den[0];scaled=[s.Poly(s.cancel(D*a/b),x,r,domain=s.QQ).as_expr()for a,b in zip(nums,den)];ctx=fmpq_mpoly_ctx.get(('x','r'),ordering='lex');C=[[ctx.constant(0)for j in range(12)]for i in range(12)]
for c,(i,j)in zip(N*s.Matrix(scaled),PAIRS):p=s.Poly(s.expand(c),x,r,domain=s.QQ);C[i][j]=ctx.from_dict({mon:fmpq(str(co))for mon,co in p.terms()});C[j][i]=-C[i][j]
@lru_cache(None)
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),ctx.constant(0))
Pscaled=pf(tuple(range(6)));assert Pscaled
for i,j in itertools.combinations(range(6,12),2):assert not pf(tuple(range(6))+(i,j))
xg,rg=ctx.gens();DP=32*(xg+rg)**4*(xg-rg)**5;f1=(xg+3*rg)*(xg*xg-rg*rg)-8;f2=(xg+rg)*(xg-rg)**2-8;expected_num=rg*rg*f1*f2**4;expected_den_poly=32*(xg+rg)**5*(xg-rg)**6;assert Pscaled*expected_den_poly==DP**3*expected_num
# Polynomial Pfaffian cofactor formula gives a global regular inverse on Punit.
cofactor=[[ctx.constant(0)for j in range(6)]for i in range(6)]
for i,j in itertools.combinations(range(6),2):cofactor[i][j]=(-1)**(i+j)*pf(tuple(k for k in range(6)if k not in[i,j]));cofactor[j][i]=-cofactor[i][j]
assert all(sum((C[i][k]*cofactor[k][j]for k in range(6)),ctx.constant(0))==(Pscaled if i==j else ctx.constant(0))for i in range(6)for j in range(6))
# C/D is rank6 on the declared open by the original border Pfaffians and Punit;
# R=frame*(C[:,S]*cofactor/Pscaled) is a regular normalized six-relation basis.
B=GaussianMultivariateFunctionField(x,r)
def pb(p):return GaussianMultivariateFraction(B,p,B.polynomial_zero,B.polynomial_one,False)
a,b,c,d=Y;frame0=s.Matrix.hstack(*[tensor_quad(q)for q in [a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+b*c+x*a*a+y*a*c]],*[s.I*q for q in WEDGES]);frame=Matrix([[B.from_sympy(co)for co in row]for row in frame0.tolist()],12,B);CB=Matrix([[pb(co)for co in row]for row in C],12,B);Wmat=frame*CB*frame.transpose();W=[co for row in Wmat.data for co in row];ii=B.from_sympy(s.I);assert all(not(W[RIGHT[j]]+ii*W[j])for j in range(256))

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
def det(M):
 n=len(M)
 if n<=4:
  answer=F.zero
  for perm in itertools.permutations(range(n)):
   co=F((-1)**sum(perm[i]>perm[j]for i in range(n)for j in range(i+1,n)))
   for i,j in enumerate(perm):co*=M[i][j]
   answer+=co
  return answer
 A=[list(row)for row in M];sign=F.one;previous=F.one
 for k in range(n-1):
  j=next((j for j in range(k,n)if A[j][k]),None)
  if j is None:return F.zero
  if j!=k:A[k],A[j]=A[j],A[k];sign=-sign
  pivot=A[k][k]
  for i in range(k+1,n):
   for j in range(k+1,n):A[i][j]=(pivot*A[i][j]-A[i][k]*A[k][j])/previous
   A[i][k]=F.zero
  previous=pivot
 return sign*A[-1][-1]
templates={tuple(rec['label']):rec for rec in literal['rank_covers']};assert len(templates)==39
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
def verify_patch(patch_rows):
 start1=time.monotonic();rows=patch_rows;M3=[[wd[4*j+k]for k in range(4)]for j in range(64)];D3mat=[M3[j]for j in rows];D3=det(D3mat);assert D3==fb(((x+r)*(x-r)**2-8)**4/(64*(x-r)**6*(x+r)**4));assert D3.norm()
 inv3=[[(-1)**(i+j)*det([[D3mat[a][b]for b in range(4)if b!=i]for a in range(4)if a!=j])/D3 for j in range(4)]for i in range(4)]
 C3=[[sum((M3[j][a]*inv3[a][k]for a in range(4)),F.zero)for k in range(4)]for j in range(64)]
 assert all(M3[j][k]==fb(s.I)*wd[64*k+j]for j in range(64)for k in range(4))
 representatives={1:[{i:F.one}for i in range(4)],2:[{1:F.one,4:F.one},{3:F.one,12:F.one},{7:F.one,13:F.one},{11:F.one,14:F.one},{15:F.one},{5:F.one}],3:[{j:F.one}for j in rows]}
 H=[[F.zero]*16 for j in range(12)]
 for j,row in enumerate(representatives[2]):
  for word,c in row.items():H[j][word]=c
 for j,(a,b)in enumerate(itertools.combinations(range(4),2)):
  H[6+j][4*a+b]=fb(-s.I/2);H[6+j][4*b+a]=fb(s.I/2)
 ch=next(c for c in json.loads((ROOT/family['uniform_kernel_dependency']).read_text())['charts']if c['chart']=='v_one');i,j=PAIRS[ch['compact_free_rows'][11]]
 representatives[4]={16*a+b:H[i][a]*H[j][b]for a in range(16)for b in range(16)if H[i][a]and H[j][b]}
 assert sum((c*wd[word]for word,c in representatives[4].items()),F.zero)==F.one
 coordinate_data={'representatives':{**representatives,4:[representatives[4]]},'coordinates':{1:[[F(int(i==j))for j in range(4)]for i in range(4)],2:RR,3:C3,4:[[c]for c in wd]}}
 KK=s.QQ_I.frac_field(x,r);base_open=r*(x*x-r*r)*((x+3*r)*(x*x-r*r)-8)*((x+r)*(x-r)**2-8);n3=B.to_fraction_field(KK,D3.norm());allowed=s.Poly(base_open*n3.numer.as_expr()*n3.denom.as_expr(),x,r,domain=s.QQ_I);
 for degree in range(1,5):
  width=4**(4-degree);original=Matrix([wd[j*width:(j+1)*width]for j in range(4**degree)],width,F)
  reps=coordinate_data['representatives'][degree];rank=len(reps);co=Matrix(coordinate_data['coordinates'][degree],rank,F)
  images=Matrix([[sum((a*original.data[word][j]for word,a in rep.items()),F.zero)for j in range(width)]for rep in reps],width,F)
  assert (co*images).equals(original)
  assert Matrix([[sum((a*co.data[word][j]for word,a in rep.items()),F.zero)for j in range(rank)]for rep in reps],rank,F).equals(Matrix([[F(int(i==j))for j in range(rank)]for i in range(rank)],rank,F))
 # Independence: degree 3 by D3, degree 1 by the checked cyclic transpose;
 # degree 2 by the original invertible A and L*R=1; degree 4 by representative*W=1.
 assert P and D3.norm()
 start2=time.monotonic();records=[];den_checked=set()
 def mat(rows,ncols):return Matrix([list(row)for row in rows],ncols,F)
 def piv(rows,ncols):
  rows=[[sample(c)for c in row]for row in rows];rank=0;ans=[]
  for col in range(ncols):
   j=next((j for j in range(rank,len(rows))if rows[j][col]%prime),None)
   if j is None:continue
   rows[j],rows[rank]=rows[rank],rows[j];iv=pow(rows[rank][col],-1,prime);rows[rank]=[a*iv%prime for a in rows[rank]]
   for j in range(len(rows)):
    if j!=rank:
     c=rows[j][col];rows[j]=[(a-c*b)%prime for a,b in zip(rows[j],rows[rank])]
   ans.append(col);rank+=1
   if rank==len(rows):break
  return ans
 def inverse(A):
  n=A.rows;left=[list(row)for row in A.data];right=[[F(int(i==j))for j in range(n)]for i in range(n)]
  for c in range(n):
   j=next(j for j in range(c,n)if left[j][c]);left[c],left[j]=left[j],left[c];right[c],right[j]=right[j],right[c]
   v=left[c][c];left[c]=[a/v for a in left[c]];right[c]=[a/v for a in right[c]]
   for j in range(n):
    if j==c:continue
    v=left[j][c]
    if v:left[j]=[a-v*b for a,b in zip(left[j],left[c])];right[j]=[a-v*b for a,b in zip(right[j],right[c])]
  return mat(right,n)
 def residual(poly):
  p=s.Poly(poly.as_expr(),x,r,domain=s.QQ_I)
  while p.total_degree()>0:
   g=p.gcd(allowed)
   if g.total_degree()==0:break
   p=p.exquo(g)
  return p.monic()
 native_allowed=B.from_sympy(base_open).real
 def native_unit(poly):
  while poly.total_degree()>0:
   gg=poly.gcd(native_allowed)
   if gg.total_degree()==0:return False
   poly=poly//gg
  return True
 def norm_residual(nn):
  assert native_unit(nn.den)
  nr,ni=nn.real,nn.imag
  while True:
   gg=nr.gcd(ni).gcd(native_allowed)
   if gg.total_degree()==0:break
   nr,ni=nr//gg,ni//gg
  value=type(nn)(B,nr,ni,B.polynomial_one,False)
  kk=B.to_fraction_field(KK,value)
  return s.Poly(kk.numer.as_expr(),x,r,domain=s.QQ_I).monic()
 def regular(c):
  for aa in [c.a,c.b]:
   key=str(aa.den)
   if key in den_checked:continue
   assert native_unit(aa.den),('POLE_RAW_REAL_DEN',key)
   den_checked.add(key)
 def rankcert(M,label,uniform=True,variants=None):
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
 for point in points:
  for co in point:regular(co)
 coords={0:mat([[F.one]],1),**{d:mat(data,[1,4,6,4,1][d])for d,data in coordinate_data['coordinates'].items()}}
 reps={0:[{0:F.one}],**coordinate_data['representatives']};dims=[1,4,6,4,1]
 def multiplication(d,p):
  return mat([[sum((co*p[k]*coords[d+1].data[4*word+k][j]for word,co in rep.items()for k in range(4)),F.zero)for j in range(dims[d+1])]for rep in reps[d]],dims[d+1])
 ideals={0:{d:mat([],dims[d])for d in range(5)}};ranks={0:[0]*5}
 for idx in table:
  S=mat(spaces[idx],4);rankcert(S,('space',idx));I={0:mat([],1)};rs=[0]
  for d in range(1,5):
   if idx==36 or (d>=2 and rs[-1]==dims[d-1]):
    # Fullness propagates because E is generated in degree one; the prior full homogeneous component generates the next one.
    I[d]=mat([[F(int(i==j))for j in range(dims[d])]for i in range(dims[d])],dims[d]);rs.append(dims[d])
   else:
    I[d]=mat([row for p in S.data for row in multiplication(d-1,p).data],dims[d]);rs.append(rankcert(I[d],('ideal',idx,d)))
   if rs[-1]==dims[d]:I[d]=mat([[F(int(i==j))for j in range(dims[d])]for i in range(dims[d])],dims[d])
  ideals[idx]=I;ranks[idx]=rs
 for idx,(smaller,letter,target)in table.items():
  S=mat(spaces[idx],4);U=mat(spaces[smaller],4)
  assert set(literal['spans'].get(str(smaller),[]))<=set(literal['spans'][str(idx)])
  assert ranks[idx][1]==ranks[smaller][1]+1
  # At each closed point choose any v in S\U; then ES=EU+Ev in every degree.
  # Therefore colon dimensions follow from already certified ideal dimensions.
  for d in range(4):
   I=ideals[smaller][d+1];J=ideals[target][d]
   assert dims[d]-ranks[idx][d+1]+ranks[smaller][d+1]==ranks[target][d],('COLON_DIM_FROM_IDEALS',idx,d)
   assert all(rankcert(I.vstack(J*multiplication(d,p0)),('colon_inclusion',idx,d),False)==ranks[smaller][d+1]for p0 in S.data),('EXACT_ALL_GENERATOR_COLON_INCLUSION',idx,d)
  assert ranks[target][4]==1
  print('UNIFORM_COLON_BY_IDEAL_DIMENSIONS_PASS',idx,flush=True)
 assert ranks[int(literal['full'])][1]==4

 return {'patch_rows':patch_rows,'degree3_minor_norm':str(n3),'rank_covers':records,'denominator_coefficients_checked':len(den_checked),'ideal_ranks':ranks,'seconds':time.monotonic()-start2}

patches=[verify_patch(rows)for rows in literal['degree3_minor_patches']];assert len(patches)==1 and len(patches[0]['rank_covers'])==39;assert sum(len(r['minors'])for r in patches[0]['rank_covers'])==49 and len(unit_certificates)==5
report={'status':'PASS_ALL_CANDIDATE_CLOSED_SIMULTANEOUS_SURFACE_KOSZUL_AS4','scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'candidate_open':literal['candidate_open'],'point_square':literal['point_square'],'original_border_Pfaffians':15,'original_cyclic_coefficients':256,'apolar_dimensions':[1,4,6,4,1],'finite_nonzero_ideals':11,'rank_conditions':39,'selected_norm_minors':49,'exact_QQi_saturated_unit_ideals':unit_certificates,'patches':patches,'colon_method':'S/U is one-dimensional in each closed fiber and U subset S by literal generator indices; ES=EU+Ev gives every colon dimension from certified ideal dimensions. Exact inclusions checked for every generator of S and every degree, so all eleven colon equalities hold.','ramification_handled':'No inversion of D; norm-unit lower rank covers include h=0 fibers.','AS_inference':'All closed apolar fibers have a finite left Koszul filtration and hence are quadratic Koszul Frobenius. Their quadratic dual is precisely the original six-relation algebra, so AS4 and H=(1-t)^(-4).','full_isomorphisms':'Exists zeta^3=1 with (xprime,rprime)=(zeta^2*x,zeta^2*r); equivalently xprime/rprime=x/r and rprime^3=r^3; all Aut_gr=Gm.','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Explicit surface only; no complete original candidate-chart coverage or irreducible-moduli-component assertion.','Global classification, independent audit and novelty research remain open.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,separators=(',',':'))+'\n');print('PASS_ALL_CLOSED_SIMULTANEOUS_SURFACE_KOSZUL_AS4',time.monotonic()-start,flush=True)
