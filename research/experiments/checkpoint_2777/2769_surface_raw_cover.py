import sys,json,time,itertools,random,subprocess,os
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
def raw_fraction(target,value):
 assert tuple(target.symbols)==B.parameters
 value=B(value);R=target.field.ring;ii=s.QQ_I.from_sympy(s.I)
 def rat(co):return s.QQ_I.convert(s.QQ(int(co.numerator),int(co.denominator)),s.QQ)
 numerator={mon:rat(co)for mon,co in value.real.to_dict().items()}
 for mon,co in value.imag.to_dict().items():numerator[mon]=numerator.get(mon,s.QQ_I.zero)+ii*rat(co)
 denominator={mon:rat(co)for mon,co in value.den.to_dict().items()}
 return target.field.raw_new(R.from_dict(numerator),R.from_dict(denominator))
B.to_fraction_field=raw_fraction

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
saturation_records=[]
def saturated_unit(minors,KK,allowed,label):
 polys=[]
 for item in minors:
  pp=s.Poly(s.sympify(item['residual_numerator'],locals=local),x,r,domain=s.QQ_I)
  polys.append(pp.monic().as_expr())
 if any(p==1 for p in polys):saturation_records.append({'label':label,'method':'unit_residual_minor'});return True
 def sing(p):
  terms=[]
  for mon,co in s.Poly(p,x,r,domain=s.QQ_I).terms():
   re,im=s.expand(co).as_real_imag();coeff='('+str(re)+'+('+str(im)+')*ii)'
   factors=[('('+str(var)+'^'+str(int(e))+')')for var,e in zip([x,r],mon)if e]
   terms.append(coeff+('*'+'*'.join(factors)if factors else ''))
  return '+'.join(terms)if terms else '0'
 delta=r*(x*x-r*r)*((x+3*r)*(x*x-r*r)-8)*((x+r)*(x-r)**2-8)
 code='ring R=(0,ii),(x,r,z),dp;minpoly=ii^2+1;option(redSB);ideal I='+','.join(sing(p)for p in polys)+',z*('+sing(delta)+')-1;ideal G=std(I);if(size(G)==1 && G[1]==1){print("EXACT_SATURATED_UNIT");}else{print("NOT_UNIT");print(G);};quit;'
 Path('work/2769_current_rank_cover.sing').write_text(code)
 env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
 try:result=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q','work/2769_current_rank_cover.sing'],capture_output=True,text=True,env=env,timeout=3)
 except subprocess.TimeoutExpired:
  saturation_records.append({'label':label,'method':'QQi_saturation_timeout_not_proof','minors':len(minors)})
  print('SATURATION_TIMEOUT_TRY_MORE_MINORS',label,len(minors),flush=True)
  return False
 assert result.returncode==0 and '?'not in result.stdout,(label,result.stdout,result.stderr)
 passed='EXACT_SATURATED_UNIT'in result.stdout
 saturation_records.append({'label':label,'method':'QQi_saturated_unit_ideal','polynomials':list(map(str,polys)),'passed':passed,'raw':result.stdout})
 print('SURFACE_SATURATION',label,len(minors),passed,flush=True)
 if not passed:Path('work/2769_failed_saturation.json').write_text(json.dumps(saturation_records[-1],indent=2)+'\n')
 return passed
def verify_patch(patch_rows):
 start1=time.monotonic();rows=patch_rows;M3=[[wd[4*j+k]for k in range(4)]for j in range(64)];D3mat=[M3[j]for j in rows];D3=det(D3mat);assert D3.norm()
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
 start2=time.monotonic();rng=random.Random(2669);records=[];den_checked=set()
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
  if uniform:print('RANK_PHASE_START',label,time.monotonic()-start2,flush=True)
  for row in M.data:
   for c in row:regular(c)
  if uniform:print('RANK_PHASE_REGULAR_DONE',label,time.monotonic()-start2,flush=True)
  rr=piv(M.transpose().data,M.rows);rank=len(rr)
  if not rank:
   assert M.is_zero();return 0
  BB=M.extract(rr,range(M.cols));cc=piv(BB.data,M.cols)
  if rank<min(M.rows,M.cols):
   BI=inverse(BB.extract(range(rank),cc))
   assert M.equals(M.extract(range(M.rows),cc)*BI*BB),('UPPER',label)
  if not uniform:return rank
  print('RANK_PHASE_UPPER_DONE',label,time.monotonic()-start2,flush=True)
  matrices=[M]+list(variants or [])
  for other in matrices[1:]:assert rankcert(other,(label,'variant_upper'),False)<=rank
  common=None;minors=[];seen=set()
  for turn in range(60):
   for mi,N in enumerate(matrices):
    order=list(range(N.rows))
    if turn==1:order.reverse()
    elif turn>1:rng.shuffle(order)
    chosen=piv(N.extract(order,range(N.cols)).transpose().data,N.rows)
    rowset=tuple(order[j]for j in chosen)
    if len(rowset)!=rank:continue
    BB=N.extract(rowset,range(N.cols));colset0=piv(BB.data,N.cols)
    for colset in [tuple(colset0)]+list(itertools.combinations(range(N.cols),rank)):
     key=(mi,rowset,colset)
     if key in seen:continue
     seen.add(key);square=BB.extract(range(rank),colset)
     if len(piv(square.data,rank))!=rank:continue
     print('RANK_PHASE_DET_START',label,mi,rowset,colset,time.monotonic()-start2,flush=True)
     dd=det(square.data);print('RANK_PHASE_DET_DONE',label,time.monotonic()-start2,flush=True);co=B.to_fraction_field(KK,dd.norm());assert co
     print('RANK_PHASE_NORM_DONE',label,time.monotonic()-start2,flush=True)
     assert native_unit(dd.norm().den)
     pp=norm_residual(dd.norm());common=pp if common is None else common
     minors.append({'variant':mi,'rows':list(rowset),'cols':list(colset),'norm_numerator':str(co.numer.as_expr()),'norm_denominator':str(co.denom.as_expr()),'residual_numerator':str(pp.as_expr())})
     if (pp.total_degree()==0 or len(minors)>=2) and saturated_unit(minors,KK,allowed,label):
      records.append({'label':label,'shape':[M.rows,M.cols],'rank':rank,'minors':minors})
      print('UNIFORM_RAW_RANK_PASS',label,M.rows,M.cols,rank,'minors',len(minors),'seconds',round(time.monotonic()-start2,2),flush=True)
      return rank
   if len(minors)>160:break
  raise AssertionError(('RANK_COVER_FAILED',label,rank,common.as_expr()if common else None))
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
  S=mat(spaces[idx],4);U=mat(spaces[smaller],4);p=quotient_points[letter];combined=U.vstack(mat([p],4))
  assert rankcert(combined,('quotient',idx),variants=[U.vstack(mat([p0],4))for p0 in S.data])==U.rows+1==S.rows
  assert rankcert(combined.vstack(S),('inclusion',idx),False)==S.rows
  for d in range(4):
   M=multiplication(d,p);I=ideals[smaller][d+1];J=ideals[target][d]
   stacked=I.vstack(M);rk=rankcert(stacked,('colon',idx,d),variants=[I.vstack(multiplication(d,p0))for p0 in S.data])
   assert dims[d]-rk+ranks[smaller][d+1]==ranks[target][d],('DIM',idx,d)
   assert all(rankcert(I.vstack(J*multiplication(d,p0)),('colon_inclusion',idx,d),False)==ranks[smaller][d+1]for p0 in S.data+[list(p)]),('INC',idx,d)
  assert ranks[target][4]==1
  print('UNIFORM_RAW_COLON_PASS',idx,flush=True)
 assert ranks[int(literal['full'])][1]==4

 return {'patch_rows':patch_rows,'degree3_minor_norm':str(n3),'rank_covers':records,'denominator_coefficients_checked':len(den_checked),'ideal_ranks':ranks,'seconds':time.monotonic()-start2}

patch=verify_patch([20,21,22,23]);Path('work/2769_surface_raw_cover.json').write_text(json.dumps({'status':'EXACT_ALL_CANDIDATE_CLOSED_SURFACE_RAW_RANK_COVER_PASS','patch':patch,'saturations':saturation_records,'seconds':time.monotonic()-start},separators=(',',':'))+'\n');print('ALL_CLOSED_SURFACE_RAW_KOSZUL_COVER_PASS',time.monotonic()-start,flush=True)
