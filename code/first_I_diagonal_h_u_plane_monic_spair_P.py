"""Two-component cubic S-pair module, exact P membership candidates."""
import itertools,json,resource,signal,time
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=Arithmetic();h,u=a.h,a.u;a.units +=[h-u,h+u,h*u-1,h*u+1,u**4+1,3*u*u-2,2*u*u-3];z,o=a.Z,a.O;x=json.load(open(ROOT/'work/h_u_plane_small_P_membership.json'));q=json.load(open(ROOT/'work/h_u_plane_Pf_conic_quotients.json'))
 def decode(row):return{tuple(m):a.decode(v)for m,v in row}
 def encode(A):return[[list(m),a.encode(v)]for m,v in sorted(A.items())]
 def add(A,B):
  out=dict(A)
  for m,v in B.items():out[m]=a.add(out.get(m,z),v)
  return{m:v for m,v in out.items()if v[0]}
 def scale(A,c):return{m:a.mul(v,c)for m,v in A.items()if v[0]and c[0]}
 def mul(A,B):
  out={}
  for m,v in A.items():
   for n,w in B.items():k=tuple(i+j for i,j in zip(m,n));out[k]=a.add(out.get(k,z),a.mul(v,w))
  return{k:v for k,v in out.items()if v[0]}
 basis=list(map(decode,x['actual_four_monic_quotient_quadrics']));leads=list(map(tuple,x['actual_four_monic_leads']));target=decode(x['actual_P_remainder']);WP=list(map(decode,x['actual_P_positive_four_monic_quadric_weights']));P=decode(q['actual_unit_normalized_mainP']);pairdata=[];cols=[(1,2,0),(0,3,0)]
 for i,j in itertools.combinations(range(4),2):
  lcm=tuple(max(v,w)for v,w in zip(leads[i],leads[j]))
  if sum(lcm)!=3:continue
  left=tuple(v-w for v,w in zip(lcm,leads[i]));right=tuple(v-w for v,w in zip(lcm,leads[j]));W=[{}for _ in basis];W[i][left]=o;W[j][right]=a.neg(o);R=add(mul({left:o},basis[i]),mul({right:a.neg(o)},basis[j]))
  while True:
   candidates=[(m,k)for m in R for k,l in enumerate(leads)if all(v>=w for v,w in zip(m,l))]
   if not candidates:break
   m,k=max(candidates,key=lambda t:(t[0][2],t[0][0],t[0][1],-t[1]));v=R[m];n=tuple(v-w for v,w in zip(m,leads[k]));W[k][n]=a.sub(W[k].get(n,z),v);R=add(R,mul({n:a.neg(v)},basis[k]))
  replay={}
  for w,p in zip(W,basis):replay=add(replay,mul(w,p))
  assert replay==R;assert set(R)<=set(cols);pairdata.append({'pair':[i,j],'remainder':R,'weights':W});print('CUBIC_MONIC_SPAIR',i,j,'coeffs',[(m,str(v[0].factor())[:500],str(v[1].factor())[:100])for m,v in R.items()],flush=True)
 candidates=[];successful=None
 for i,j in itertools.combinations(range(len(pairdata)),2):
  A,B=pairdata[i]['remainder'],pairdata[j]['remainder'];aa,bb=A.get(cols[0],z),A.get(cols[1],z);cc,dd=B.get(cols[0],z),B.get(cols[1],z);det=a.sub(a.mul(aa,dd),a.mul(bb,cc))
  if not det[0]:continue
  tt,ss=target.get(cols[0],z),target.get(cols[1],z);w1=a.mul(a.sub(a.mul(tt,dd),a.mul(ss,cc)),a.inv(det));w2=a.mul(a.sub(a.mul(aa,ss),a.mul(bb,tt)),a.inv(det));assert all(a.add(a.mul(w1,A.get(m,z)),a.mul(w2,B.get(m,z)))==target.get(m,z)for m in cols)
  weights=[add(add(wp,scale(wa,w1)),scale(wb,w2))for wp,wa,wb in zip(WP,pairdata[i]['weights'],pairdata[j]['weights'])];good=True;bad=[]
  for row in weights:
   for v in row.values():
    try:a.unit(v[1])
    except AssertionError:good=False;bad.append(str(v[1].factor())[:900])
  print('CUBIC_SPAIR_P_CANDIDATE',i,j,'workingunit_denominators',good,'bad',bad[:1],flush=True);candidates.append({'pairs':[i,j],'workingunit_denominators':good,'actual_P_positive_basis_weights':list(map(encode,weights)),'actual_two_scalar_weights':list(map(a.encode,[w1,w2]))})
  if good:
   replay={}
   for w,p in zip(weights,basis):replay=add(replay,mul(w,p))
   assert replay==P;successful=candidates[-1];break
 out={'status':'ACTUAL_P_POSITIVE_IN_FOUR_MONIC_QUOTIENT_QUADRICS'if successful else'SMALL_SPAIR_CANDIDATES_EXTRA_POLES_REMAIN','actual_two_phase3_remainder_monomials':list(map(list,cols)),'actual_cubic_spair_data':[{'pair':r['pair'],'actual_remainder':encode(r['remainder']),'actual_positive_four_basis_weights':list(map(encode,r['weights']))}for r in pairdata],'actual_P_candidates':candidates,'successful_candidate':successful,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/h_u_plane_monic_spair_P.json').write_text(json.dumps(out,indent=2)+'\n');print('MONIC_SPAIR_P_RESULT',out['status'],a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
