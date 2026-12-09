"""Uniform rank covers of raw ideal and colon matrices; no fiber-dependent ideal basis."""
from pathlib import Path
ns={};exec(Path('work/2667_uniform_four_cycle_filtration_attempt.py').read_text().replace('*(r**6+64)','').split('try:\n fil=certify')[0],ns);globals().update(ns)
from apolar_native_quadratic_filtration import Matrix
import random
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
 p=s.Poly(poly.as_expr(),r,domain=s.QQ_I)
 while p.degree()>0:
  g=p.gcd(allowed)
  if g.degree()==0:break
  p=p.exquo(g)
 return p.monic()
def regular(c):
 for a in [c.a,c.b]:
  key=(str(a.real),str(a.imag),str(a.den))
  if key in den_checked:continue
  co=B.to_fraction_field(KK,a);assert residual(co.denom).degree()==0,('POLE',str(co.denom))
  den_checked.add(key)
def rankcert(M,label,uniform=True,variants=None):
 for row in M.data:
  for c in row:regular(c)
 rr=piv(M.transpose().data,M.rows);rank=len(rr)
 if not rank:
  assert M.is_zero();return 0
 BB=M.extract(rr,range(M.cols));cc=piv(BB.data,M.cols);BI=inverse(BB.extract(range(rank),cc))
 assert M.equals(M.extract(range(M.rows),cc)*BI*BB),('UPPER',label)
 if not uniform:return rank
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
    dd=det(square.data);co=B.to_fraction_field(KK,dd.norm());assert co
    assert residual(co.denom).degree()==0
    pp=residual(co.numer);common=pp if common is None else common.gcd(pp)
    minors.append({'variant':mi,'rows':list(rowset),'cols':list(colset),'norm_numerator':str(co.numer.as_expr()),'norm_denominator':str(co.denom.as_expr())})
    if common.degree()==0:
     records.append({'label':label,'shape':[M.rows,M.cols],'rank':rank,'minors':minors})
     print('UNIFORM_RAW_RANK_PASS',label,M.rows,M.cols,rank,'minors',len(minors),'seconds',round(time.monotonic()-start2,2),flush=True)
     return rank
  if len(minors)>160:break
 raise AssertionError(('RANK_COVER_FAILED',label,rank,common.as_expr()if common else None))
coords={0:mat([[F.one]],1),**{d:mat(data,[1,4,6,4,1][d])for d,data in coordinate_data['coordinates'].items()}}
reps={0:[{0:F.one}],**coordinate_data['representatives']};dims=[1,4,6,4,1]
def multiplication(d,p):
 return mat([[sum((co*p[k]*coords[d+1].data[4*word+k][j]for word,co in rep.items()for k in range(4)),F.zero)for j in range(dims[d+1])]for rep in reps[d]],dims[d+1])
ideals={0:{d:mat([],dims[d])for d in range(5)}};ranks={0:[0]*5}
for idx in table:
 S=mat(spaces[idx],4);rankcert(S,('space',idx));I={0:mat([],1)};rs=[0]
 for d in range(1,5):
  I[d]=mat([row for p in S.data for row in multiplication(d-1,p).data],dims[d]);rs.append(rankcert(I[d],('ideal',idx,d)))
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
assert ranks[int(gf['filtration']['full'])][1]==4
Path('work/2672_uniform_raw_colon_rank_no_cyclotomic.json').write_text(json.dumps({'status':'PASS_UNIFORM_RAW_COLON_RANK_COVERS','base_open':str(base_open),'degree3_minor_norm':str(n3),'rank_covers':records,'denominator_coefficients_checked':len(den_checked),'ideal_ranks':ranks,'seconds':time.monotonic()-start2},separators=(',',':'))+'\n')
print('ALL_UNIFORM_RAW_COLON_COVERS_PASS',len(records),len(den_checked),time.monotonic()-start2,flush=True)
