"""Remove incidental flattening minors before searching for uniform colon pivots."""
from pathlib import Path
ns={};exec(Path('work/2663_generic_four_cycle_filtration.py').read_text().split('fil=certify')[0],ns);globals().update(ns)
from apolar_native_quadratic_filtration import certify,NonUnitPivotError
start1=time.monotonic();saved=json.loads(Path('work/2663_generic_four_cycle_filtration.json').read_text());rows=saved['filtration']['basis_words']['3'];M3=[[wd[4*j+k]for k in range(4)]for j in range(64)];D3mat=[M3[j]for j in rows];D3=det(D3mat);assert D3.norm()
inv3=[[(-1)**(i+j)*det([[D3mat[a][b]for b in range(4)if b!=i]for a in range(4)if a!=j])/D3 for j in range(4)]for i in range(4)]
C3=[[sum((M3[j][a]*inv3[a][k]for a in range(4)),F.zero)for k in range(4)]for j in range(64)]
assert all(M3[j][k]==fb(s.I)*wd[64*k+j]for j in range(64)for k in range(4))
representatives={1:[{i:F.one}for i in range(4)],2:[{1:F.one,4:F.one},{3:F.one,12:F.one},{7:F.one,13:F.one},{11:F.one,14:F.one},{15:F.one},{5:F.one}],3:[{j:F.one}for j in rows]}
H=[[F.zero]*16 for j in range(12)]
for j,row in enumerate(representatives[2]):
 for word,c in row.items():H[j][word]=c
for j,(a,b)in enumerate(itertools.combinations(range(4),2)):
 H[6+j][4*a+b]=fb(-s.I/2);H[6+j][4*b+a]=fb(s.I/2)
ch=next(c for c in json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text())['charts']if c['chart']=='v_one');i,j=PAIRS[ch['compact_free_rows'][11]]
representatives[4]={16*a+b:H[i][a]*H[j][b]for a in range(16)for b in range(16)if H[i][a]and H[j][b]}
assert sum((c*wd[word]for word,c in representatives[4].items()),F.zero)==F.one
coordinate_data={'representatives':{**representatives,4:[representatives[4]]},'coordinates':{1:[[F(int(i==j))for j in range(4)]for i in range(4)],2:RR,3:C3,4:[[c]for c in wd]}}
KK=s.QQ_I.frac_field(r);base_open=r*(r**3-8)*(r**3+8)*(3*r**3+8)*(r**6+64);n3=B.to_fraction_field(KK,D3.norm());allowed=s.Poly(base_open*n3.numer.as_expr()*n3.denom.as_expr(),r,domain=s.QQ_I);cache={};rejections=[]
def uniform_unit(norm):
 co=B.to_fraction_field(KK,norm);assert co;key=str(co)
 if key in cache:
  if not cache[key]:raise NonUnitPivotError('PreviouslyRejectedNonunit')
  return
 for pp in [co.numer,co.denom]:
  p=s.Poly(pp.as_expr(),r,domain=s.QQ_I)
  while p.degree()>0:
   g=p.gcd(allowed)
   if g.degree()==0:break
   p=p.exquo(g)
  if p.degree()>0:
   cache[key]=False;rejections.append(str(p.monic().as_expr()));raise NonUnitPivotError(('NonunitResidualDegree',p.degree()))
 cache[key]=True
print('CANONICAL_COORDINATES_READY','degree3minor_extra',s.factor(n3.numer.as_expr()),'seconds',time.monotonic()-start1,flush=True)
try:
 fil=certify(wd,F,sample,prime,spaces,quotient_points,table,int(gf['filtration']['full']),unit_callback=uniform_unit,coordinate_data=coordinate_data,unit_pivot_search=True)
 norms=fil.pop('pivot_norms');status='PASS_ALL_CLOSED_ON_EXPLICIT_CANONICAL_MINOR_OPEN';print(status,len(norms),time.monotonic()-start1,flush=True)
except NonUnitPivotError as error:
 status='NO_UNIFORM_PIVOT_IN_BOUNDED_SEARCH';fil={};print(status,str(error)[:1200],time.monotonic()-start1,flush=True)
Path('work/2667_uniform_four_cycle_filtration_attempt.json').write_text(json.dumps({'status':status,'base_open':str(base_open),'degree3_norm_numerator':str(n3.numer.as_expr()),'degree3_norm_denominator':str(n3.denom.as_expr()),'rejected_residuals':list(dict.fromkeys(rejections)),'verified_pivot_count':sum(cache.values()),'filtration':fil,'seconds':time.monotonic()-start1},separators=(',',':'))+'\n')
