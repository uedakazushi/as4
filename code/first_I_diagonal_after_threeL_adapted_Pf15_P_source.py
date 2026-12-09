"""Fresh15actualSchur8Pf/mainP on the constant48 adapted five-source.

Only actual base-unit diagonal congruences and rational-number clearing.
Injective integer encodingr^a*s^b->T^(stride*a+b),stride>4maxs.
1mproducts/24000degree/40000bit/100kterms,120s perPf/600s/2GiB.
"""
import functools,gc,itertools,json,math,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx,fmpz_poly
from first_I_reflected_regular_points import ROOT,archive
CERT='certificates/first_I_diagonal_after_threeL_constant_determinant48_constructed_recognition_coordinates.json.gz'
def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));src=archive(CERT)['fresh_actual_constant_determinant48_adapted_coordinates'];ctx=fmpq_mpoly_ctx.get(('r','s'));r,s=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1)
 def dec(c):
  assert not c['imag']and c['den']==[[[0,0],'1']];return ctx.from_dict({tuple(m):fmpq(v)for m,v in c['real']})
 C=[[[dec(c)for c in co]for co in row]for row in src['actual_adapted_unit_normalized_polynomial_C']];units=[r,s,s-1,s+1,r*r*s-1,r*r*s+3];weights=[[0]*6 for i in range(12)]
 for k,f in enumerate(units):
  for i in range(12):
   vals=[q for j in range(12)if j!=i for q in C[i][j]if q]
   if not vals:continue
   count=0
   while all(not(q%f)for q in vals):vals=[q//f for q in vals];count+=1
   if count:
    U=f**count;weights[i][k]+=count
    for j in range(12):
     if j==i:continue
     C[i][j]=[q//U for q in C[i][j]];C[j][i]=[-q for q in C[i][j]]
 maxr=max(int(q.degrees()[0])for row in C for co in row for q in co);maxs=max(int(q.degrees()[1])for row in C for co in row for q in co);stride=1
 while stride<=4*maxs:stride*=2
 assert4=4*maxr*stride+4*maxs;assert assert4<=24000 and max(maxr,maxs)<=100;D=1
 for row in C:
  for co in row:
   for q in co:
    assert len(q.to_dict())<=100000
    for v in q.to_dict().values():D=math.lcm(D,int(v.denominator));assert D.bit_length()<=40000
 zeroI=fmpz_poly([]);products=0;maxbits=0;maxdeg=0
 def bound(q):
  nonlocal maxbits,maxdeg
  maxbits=max(maxbits,int(q.height_bits()));maxdeg=max(maxdeg,int(q.degree()));assert maxbits<=40000 and maxdeg<=24000 and q.degree()+1<=100000;return q
 def mul(a,b):
  nonlocal products
  products+=1;assert products<=1000000;return bound(a*b)
 def enc(q):
  dd={int(a)*stride+int(b):int((v*D).numerator)for(a,b),v in q.to_dict().items()};assert all((v*D).denominator==1 for v in q.to_dict().values());return bound(fmpz_poly([dd.get(k,0)for k in range(max(dd,default=-1)+1)]))
 m1=[tuple(int(j==i)for j in range(5))for i in range(5)];CC=[[{m:enc(q)for m,q in zip(m1,co)if q}for co in row]for row in C]
 def pprod(A,B):
  out={}
  for a,v in A.items():
   for b,w in B.items():m=tuple(x+y for x,y in zip(a,b));out[m]=bound(out.get(m,zeroI)+mul(v,w))
  return{m:v for m,v in out.items()if v}
 @functools.lru_cache(None)
 def pf(ids):
  if not ids:return{(0,0,0,0,0):fmpz_poly([1])}
  out={}
  for j in range(1,len(ids)):
   for m,v in pprod(CC[ids[0]][ids[j]],pf(ids[1:j]+ids[j+1:])).items():out[m]=bound(out.get(m,zeroI)+(v if j%2 else-v))
  return{m:v for m,v in out.items()if v}
 def decode(q):
  dd={}
  for k,c in enumerate(q.coeffs()):
   if c:
    a,b=divmod(k,stride);assert a<=4*maxr and b<=4*maxs;dd[(a,b)]=int(c)
  return ctx.from_dict(dd)
 def normalize(poly):
  pp={m:decode(q)for m,q in poly.items()};g=zero
  for q in pp.values():g=g.gcd(q)
  U=one;factors=[];allowed={str(f)for f in units}
  for f,k in g.factor()[1]:
   name=str(f/f.leading_coefficient())
   if name in allowed:U*=f**int(k);factors.append([name,int(k)])
  out=[]
  for m,q in sorted(pp.items()):v=q//U;assert v*U==q;out.append([list(m),[[int(a),int(b),str(c)]for(a,b),c in sorted(v.to_dict().items())]])
  return out,factors
 P,Pcontent=normalize(pf(tuple(range(6))));rows=[];contents=[];labels=[];print('ADAPTED_PF_SOURCE_INPUT','parameterdegrees',[maxr,maxs],'stride',stride,'rowweights',weights,'seconds',time.monotonic()-st,flush=True)
 for a,b in itertools.combinations(range(6,12),2):
  signal.alarm(120);label=tuple(range(6))+(a,b);row,content=normalize(pf(label));rows.append(row);contents.append(content);labels.append(list(label));assert time.monotonic()-st<600;print('ADAPTED_ACTUAL_SCHUR_PF',len(rows),'products',products,'bits',maxbits,'seconds',time.monotonic()-st,flush=True)
 profile=[max((a for m,co in row for a,b,c in co),default=-1)for row in rows];sp=[max((b for m,co in row for a,b,c in co),default=-1)for row in rows];out={'status':'EXACT_ACTUAL_ADAPTED_FIVE_SOURCE15_SCHUR8PF_AND_MAINP_VIA_INJECTIVE_INTEGER_CONVOLUTION','actual_phase_count':5,'actual_row_baseunit_factor_order':list(map(str,units)),'actual_diagonal_row_unit_weights':weights,'numeric_coefficient_clearing':str(D),'injective_parameter_encoding_stride':stride,'verified_parameter_support_bounds':[4*maxr,4*maxs],'actual_original_Pf_labels':labels,'actual_unit_normalized_Pf_rows':rows,'actual_unit_normalized_mainP':P,'actual_P_unit_content_removed':Pcontent,'actual_Pf_unit_contents_removed':contents,'actual_Pf_r_degree_profile':profile,'actual_Pf_s_degree_profile':sp,'native_integer_polynomial_products':products,'maximum_native_coefficient_bits':maxbits,'maximum_native_encoded_degree':maxdeg,'scope':'Onlyactualbaseunitcongruencesandnumericunitsremoved;PunitandPfzeroequivalentatALLregularrs. NoPf=>constructedrecognitionclaimyet.','seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/after_threeL_adapted_Pf15_P_unit_source.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_ADAPTED15_ACTUAL_PF_AND_P','rdegrees',profile,'sdegrees',sp,'products',products,'bits',maxbits,'seconds',time.monotonic()-st,flush=True);return out
if __name__=='__main__':run()
