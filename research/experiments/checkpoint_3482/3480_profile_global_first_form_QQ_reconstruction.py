from pathlib import Path
import json,gzip,time,math,random
from flint import fmpq,nmod_poly
st=time.monotonic();p=576460752303424801;q=576460752303425221;mod=p*q;iv=pow(p,-1,q);bound=math.isqrt(mod//2)
def reconstruct(c):
 r0,r1=mod,c;t0,t1=0,1
 while r1>bound:
  quo=r0//r1;r0,r1=r1,r0-quo*r1;t0,t1=t1,t0-quo*t1
 if not t1 or abs(t1)>bound or math.gcd(t1,mod)!=1:return None
 if t1<0:r1,t1=-r1,-t1
 if math.gcd(r1,t1)!=1:return None
 return r1,t1
# Independent known fractions and SymPy reference on arbitrary residues.
from sympy.polys.modulargcd import _integer_rational_reconstruction
import sympy as s
rng=random.Random(3480)
for _ in range(100):
 c=rng.randrange(mod);a=reconstruct(c);b=_integer_rational_reconstruction(c,mod,s.ZZ)
 assert(a is None)==(b is None)
 if a is not None:assert s.Rational(*a)==s.QQ.to_sympy(b)
A=json.loads(gzip.decompress(Path('work/3477_weighted_model_'+str(p)+'.json.gz').read_bytes()));B=json.loads(gzip.decompress(Path('work/3477_weighted_model_'+str(q)+'.json.gz').read_bytes()));aa=A['charpoly_coefficients']+[c for row in A['trace_coefficients']for c in row];bb=B['charpoly_coefficients']+[c for row in B['trace_coefficients']for c in row];missing=0;maxnum=0;maxden=0;profiles=[];polys=[]
for i,(ar,br)in enumerate(zip(aa,bb)):
 ad={tuple(t[:3]):t[3]for t in ar};bd={tuple(t[:3]):t[3]for t in br};row=[];bad=0;LCD=1;maxbits=0
 for m in sorted(set(ad)|set(bd)):
  x=ad.get(m,0);y=bd.get(m,0);r=reconstruct(x+p*((y-x)*iv%q))
  if r is None:missing+=1;bad+=1;continue
  a,b=r;maxnum=max(maxnum,abs(a).bit_length());maxden=max(maxden,b.bit_length());maxbits=max(maxbits,abs(a).bit_length(),b.bit_length());row.append([*m,str(a)if b==1 else str(a)+'/'+str(b)])
  if LCD.bit_length()<=4096:LCD=math.lcm(LCD,b)
 polys.append(row);profiles.append({'coefficient_index':i,'source_terms':len(ad|bd),'missing':bad,'max_bits':maxbits,'denominator_lcm_bits_capped':LCD.bit_length()})
 if i%20==0:print('GLOBAL_CRT_PROFILE',i,'missing',missing,'maxbits',max(maxnum,maxden),'LCDbits',LCD.bit_length(),time.monotonic()-st,flush=True)
report={'status':'GLOBAL_QQ_COEFFICIENT_RECONSTRUCTION_PROFILE_NOT_ORIGINAL_PROOF','primes':[p,q],'modulus_bits':mod.bit_length(),'source_term_count':sum(len(ar)for ar in aa),'missing':missing,'max_numerator_bits':maxnum,'max_denominator_bits':maxden,'profiles':profiles,'seconds':time.monotonic()-st};Path('work/3480_global_QQ_reconstruction_profile.json').write_text(json.dumps(report,indent=2)+'\n')
if not missing:
 validation=[]
 for a,b in [(2,3),(17,29)]:
  source=Path('work/3470_general_direction_1009_128_'+str(a)+'_'+str(b)+'.json.gz');source=source if source.exists()else Path('work/3473_Newton_general_direction_1009_128_'+str(a)+'_'+str(b)+'.json.gz');T=json.loads(gzip.decompress(source.read_bytes()));rfs=T['charpoly_rational_coefficients']+[c for row in T['trace_coordinate_rational_coefficients']for c in row];out=[];bad_den=0
  for row in polys:
   co=[0]*49
   for x,y,t,c in row:
    r=fmpq(c)
    if int(r.denominator)%1009==0:bad_den+=1;continue
    co[x+y+t]=(co[x+y+t]+int(r.numerator)*pow(int(r.denominator),-1,1009)*pow(a,y,1009)*pow(b,t,1009))%1009
   out.append(nmod_poly(co,1009))
  mismatch=sum(out[i]*nmod_poly(rfs[i]['den'],1009)!=nmod_poly(rfs[i]['num'],1009)*out[12]for i in range(157));validation.append({'direction':[a,b],'coefficient_denominators_bad_mod1009':bad_den,'rational_function_mismatches':mismatch});print('INDEPENDENT_SMALL_PRIME_DIRECTION',validation[-1],time.monotonic()-st,flush=True)
 report['validation']=validation
 Path('work/3480_global_QQ_candidate_model.json.gz').write_bytes(gzip.compress(json.dumps({'profile':report,'charpoly_coefficients':polys[:13],'trace_coefficients':[polys[13+12*j:13+12*(j+1)]for j in range(12)]}).encode()))
Path('work/3480_global_QQ_reconstruction_profile.json').write_text(json.dumps(report,indent=2)+'\n');print('GLOBAL_QQ_PROFILE_DONE','missing',missing,'maxbits',max(maxnum,maxden),time.monotonic()-st,flush=True)
