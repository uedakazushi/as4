"""Fixed rational-function and all-closed number-field positive identities.
No discovery CAS, numerical sample, or parameter chosen root is used.
"""
import json,time,signal,resource,hashlib
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
from first_I_bounded_sparse_functionfield_weights import decode_weight
from first_I_diagonal_A_zero_proper_K_zero_all_closed_source import finish
from first_I_reflected_regular_points import ROOT
INPUT='research_inputs/first_I_diagonal_A_zero_proper_K_zero_positive_unit_weights_all_closed.json.gz'

def generic(fresh,fixed):
 signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('c','S','k'));c,S,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;x=fresh;weights=fixed['cases']['generic']['weights'];assert len(weights)==len(x['source_texts']);power=fixed['cases']['generic']['power'];out=a.Z;decoded=[];extra=0;D=a.o
 for i,(text,w)in enumerate(zip(x['source_texts'],weights)):
  ww,n=decode_weight(a,w);extra+=n;decoded.append(ww);D=a.pmul(D,ww[1]//D.gcd(ww[1]));print('GENERIC_PROPER_WEIGHT',i,ww[0].degrees(),ww[1].degrees(),flush=True);out=a.add(out,a.mul(a.poly(fmpq_mpoly(text,a.C)),ww))
 target=a.o
 for j in range(power):target=a.pmul(target,fmpq_mpoly(x['unit_D_c_text'],a.C))
 assert out==a.poly(target);print('FOREIGN_DEN_FACTORS',D.factor(),flush=True);result={'actual_weights':list(map(a.encode,decoded)),'common_denominator_text':str(D),'target_power':power,'products':a.products,'coefficient_products':extra,'maxdegrees':a.maxdegrees,'maxbits':a.maxbits};print('PASS_GENERIC_PROPER_K0_POSITIVE_UNIT',a.products,extra,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 # Account for every coefficient-field denominator factor, without dropping closed roots.
 polepolys=[fmpq_mpoly(r['minpoly'],a.C)for r in fixed['poles'].values()]
 base=[k,k-1,k+1,k*k+1,k*k+k+1]
 a.units=base+polepolys;den_audit=a.unit(D)
 for w in decoded:a.unit(w[1])
 for i,p in enumerate(polepolys):
  factors=p.factor()[1];assert len(factors)==1 and factors[0][1]==1
  assert p.degrees()[-1]==list(fixed['poles'].values())[i]['degree']
  for other in polepolys[i+1:]:assert p.gcd(other).is_constant()
 result.update(all_char_zero_positive_unit_coefficients_exact=True,all_denominator_factors_covered=True,denominator_audit=den_audit)
 return finish(result,a,st)

def closed(tag,fresh,fixed):
 signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic();x=dict(fresh) if tag=='G4' else dict(fixed['poles'][tag]);names=('c','S','F','k')if tag=='G4'else('c','S','k');a=Arithmetic();a.C=fmpq_mpoly_ctx.get(names);a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*len(names);q=a.bound(fmpq_mpoly(x['minpoly'],a.C));d=x['degree'];fac=q.factor()[1];assert len(fac)==1 and fac[0][1]==1 and fac[0][0].degrees()[-1]==d
 orig=[r['raw_polynomial_text']for r in x['records']]if tag=='G4'else fresh['source_texts']
 if tag!='G4':
  x['source_texts']=[str(fmpq_mpoly(t,a.C)%q) for t in orig];x['unit_D_c_text']=str(fmpq_mpoly(fresh['unit_D_c_text'],a.C)%q)
  G4=a.C.gen(len(names)-1)**4+2*a.C.gen(len(names)-1)**3+2*a.C.gen(len(names)-1)**2+2*a.C.gen(len(names)-1)-1
  assert q.gcd(G4).is_constant(), 'G4 inverse justified on every foreign conjugate'
 source=[];sh=[]
 for ptext,want in zip(orig,x['source_texts']):
  p=a.bound(fmpq_mpoly(ptext,a.C));quot,rem=divmod(p,q);assert a.bound(a.pmul(quot,q)+rem)==p;assert str(rem)==want;source.append(a.bound(rem));sh.append(hashlib.sha256(str(quot).encode()).hexdigest())
 weights=fixed['cases'][tag]['weights'];assert len(weights)==len(source);decoded=[];total=a.z;qh=[]
 for i,(p,text)in enumerate(zip(source,weights)):
  w=a.bound(fmpq_mpoly(text,a.C));assert w.degrees()[-1]<d;decoded.append(w)
  if not w or not p:qh.append(None);continue
  prod=a.pmul(p,w);quot,rem=divmod(prod,q);assert a.bound(a.pmul(quot,q)+rem)==prod;total=a.bound(total+rem);qh.append(hashlib.sha256(str(quot).encode()).hexdigest());print('CLOSED_NATIVE_PRODUCT',tag,i,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)
 power=fixed['cases'][tag]['power'];D=a.bound(fmpq_mpoly(x['unit_D_c_text'],a.C));target=a.o
 for j in range(power):
  prod=a.pmul(target,D);quot,rem=divmod(prod,q);assert a.bound(a.pmul(quot,q)+rem)==prod;target=a.bound(rem)
 assert total==target,'ALL_CLOSED_FULL_CHAR_ZERO_POSITIVE_UNIT_IDENTITY';out={'tag':tag,'degree':d,'source_count':len(source),'target_power':power,'weight_hashes':[hashlib.sha256(t.encode()).hexdigest()for t in weights],'source_q_division_hashes':sh,'product_q_division_hashes':qh,'all_source_and_product_q_multiplybacks_exact':True,'all_closed_positive_unit_coefficients_exact':True,'products':a.products,'maxdegrees':a.maxdegrees,'maxbits':a.maxbits};print('PASS_ALL_CLOSED_PROPER_K0_UNIT',tag,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 return finish(out,a,st)
