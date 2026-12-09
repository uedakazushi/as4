from pathlib import Path
import json,time,sys
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();data=json.load(open('work/5570_K_surface_second_localization.json'));inv=json.load(open('work/5571_K_surface_resultant_inventory.json'));ctx=fmpq_mpoly_ctx.get(('u','k'));z=fmpq_poly([]);o=fmpq_poly([1])
class NFPoly:
 def __init__(self,q):self.q=q;self.cache={}
 def iv(self,a):
  key=tuple(map(str,a.coeffs()))
  if key not in self.cache:
   g,s,t=a.xgcd(self.q);assert g==o;v=s%self.q;assert (a*v)%self.q==o;self.cache[key]=v
  return self.cache[key]
 def trim(self,a):
  while a and not a[-1]:a.pop()
  return a
 def mul(self,a,b):
  if not a or not b:return []
  r=[z]*(len(a)+len(b)-1)
  for i,c in enumerate(a):
   for j,d in enumerate(b):r[i+j]+=(c*d)%self.q
  return self.trim([c%self.q for c in r])
 def sub(self,a,b):return self.trim([(a[i]if i<len(a)else z)-(b[i]if i<len(b)else z)for i in range(max(len(a),len(b)))])
 def dm(self,a,b):
  assert b;a=a[:];r=[z]*max(0,(len(a)-len(b)+1));iv=self.iv(b[-1])
  while a and len(a)>=len(b):
   k=len(a)-len(b);c=(a[-1]*iv)%self.q;r[k]=c
   for j,d in enumerate(b):a[k+j]=(a[k+j]-c*d)%self.q
   self.trim(a)
  return self.trim(r),a
 def gcd(self,a,b):
  while b:a,b=b,self.dm(a,b)[1]
  if not a:return []
  iv=self.iv(a[-1]);return [(c*iv)%self.q for c in a]
 def poly(self,s):
  p=fmpq_mpoly(s,ctx);d=p.to_dict();r=[]
  for i in range(int(p.degrees()[0])+1):r.append(fmpq_poly([d.get((i,j),0)for j in range(int(p.degrees()[1])+1)])%self.q)
  return self.trim(r)
 def mod(self,a,h):return self.dm(a,h)[1]
 def enc(self,a):return [list(map(str,c.coeffs()))for c in a]
 def dec(self,a):return [fmpq_poly(list(map(fmpq,c)))for c in a]
 def radical(self,h):
  d=[h[i]*i for i in range(1,len(h))];g=self.gcd(h,d);v,r=self.dm(h,g);assert not r;return v
 def sat(self,h,a):
  while len(h)>1:
   g=self.gcd(h,a)
   if len(g)<=1:break
   h,r=self.dm(h,g);assert not r
  return h
out=[];survivors={};budget=int(sys.argv[1])if len(sys.argv)>1 else len(inv['records']);outpath=Path('work/5574_K_surface_exact_fibers.json')
for ri,rec in enumerate(inv['records'][:budget]):
 c=data['coverage'][rec['f_index']]
 for fac in rec['factors']:
  if fac['excluded_k_parameter']or fac['no_finite_u_root_by_degree_drop']:continue
  qid=fac['q_id'];q=fmpq_poly(list(map(fmpq,inv['q_pool'][qid]['q'])));F=NFPoly(q);f=F.poly(c['f']);g=F.poly(c['g_factors'][rec['g_index']]);h=F.gcd(f,g);assert len(h)>1
  h=F.radical(h);orig=len(h)-1
  for a in data['allowed_factors_with_closed_vertical_parents']:h=F.sat(h,F.poly(a))
  aftersat=len(h)-1;dims=[]
  for model in data['models']:
   if len(h)<=1:break
   pr=[o]
   for a in model['bad_factors']:pr=F.mod(F.mul(pr,F.poly(a)),h)
   h=F.gcd(h,pr);dims.append(len(h)-1)
  row={'record_index':ri,'q_id':qid,'q_degree':q.degree(),'initial_u_degree':orig,'after_allowed_saturation':aftersat,'after_model_intersections':dims,'remaining_u_degree':len(h)-1,'h':F.enc(h)if len(h)>1 else None};out.append(row)
  if len(h)>1:survivors[qid]={'q':list(map(str,q.coeffs())),'h':F.enc(h)}
  outpath.write_text(json.dumps({'status':'EXACT_FINITE_FIBER_SATURATION_PREFIX_NOT_AS_PROOF','processed_pairs':ri+1,'expected_pairs':len(inv['records']),'fibers':out,'survivors':survivors,'seconds':time.monotonic()-st},indent=2)+'\n')
  print('EXACT_SURFACE_FIBER',ri+1,qid,'qdeg',q.degree(),'u',orig,'sat',aftersat,'models',dims,'survivors',len(survivors),'sec',time.monotonic()-st,flush=True)
