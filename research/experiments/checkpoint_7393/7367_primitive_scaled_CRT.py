from pathlib import Path
from fractions import Fraction
from math import gcd,isqrt,prod
import json,time,sys,hashlib
start=time.monotonic();outprefix=sys.argv[1];indices=json.load(open(sys.argv[2]));offset=0;count=len(indices);paths=sys.argv[3:];assert len(paths)>=2;D=[json.load(open(p))for p in paths];primes=[d['prime']for d in D];assert len(set(primes))==len(primes);base=D[0];nv=base['variables'];dim=base['modular_nullity'];signature=[x[-1][0]for x in base['complete_modular_kernel']];assert len(signature)==dim and all(x[-1][1]==1 for x in base['complete_modular_kernel'])
for d in D:
 assert(d['variables'],d['modular_nullity'],d['degree'],d['strategy'],d['monomials'],d['source_anchors'])==(nv,dim,base['degree'],base['strategy'],base['monomials'],base['source_anchors']);assert[x[-1][0]for x in d['complete_modular_kernel']]==signature and all(x[-1][1]==1 for x in d['complete_modular_kernel'])
M=prod(primes);bound=isqrt(M//2)
def rr(a):
 if not a:return Fraction(0)
 r0,r1=M,a;t0,t1=0,1
 while abs(r1)>bound:q=r0//r1;r0,r1=r1,r0-q*r1;t0,t1=t1,t0-q*t1
 if not t1 or abs(t1)>bound or gcd(r1,t1)!=1 or gcd(t1,M)!=1:return None
 c=Fraction(r1,t1);return c if(c.numerator-a*c.denominator)%M==0 else None
scaling=json.load(open('work/7361_primitive_integer_column_scalars.json'));scales=list(map(Fraction,scaling['column_scales']));assert len(scales)==nv
for p in primes:
 assert all(q.numerator%p and q.denominator%p for q in scales)
accepted=[];failures=[]
for j in indices:
 residues=[0]*nv;modulus=1
 for d,p in zip(D,primes):
  rawcol=dict(d['complete_modular_kernel'][j]);df=scales[signature[j]];column={}
  for i,v in rawcol.items():
   ratio=df/scales[i];column[i]=v*(ratio.numerator%p)*pow(ratio.denominator,-1,p)%p
  inverse=pow(modulus,-1,p)
  for i in range(nv):residues[i]+=modulus*((column.get(i,0)-residues[i])%p*inverse%p)
  modulus*=p
 assert modulus==M;co=[];failed=None
 for i,x in enumerate(residues):
  q=rr(x)
  if q is None:failed=i;break
  co.append(str(q))
 if failed is None:
  assert co[signature[j]]=='1';accepted.append(dict(kernel_column=j,QQ_coefficients=[str(Fraction(q)*scales[i])for i,q in enumerate(co)],scaled_QQ_coefficients=co,exact_anchor_ZZ_verification_pending=True,all_actual_augmented_verification_pending=True));print('CRT_QQ_CANDIDATE',j,flush=True)
 else:failures.append(dict(kernel_column=j,first_unreconstructed_coordinate=failed,coordinate_residue=str(residues[failed])))
r=dict(status='CRT_QQ_KERNEL_CANDIDATES_ONLY_EXACT_CHARACTERISTIC_ZERO_ANCHOR_AND_FULL_AUGMENTED_CHECKS_PENDING',primitive_integer_column_scaling_binding='work/7361_primitive_integer_column_scalars.json',degree=base['degree'],strategy=base['strategy'],variables=nv,modular_nullity=dim,primes=primes,CRT_modulus=str(M),modulus_bits=M.bit_length(),rational_reconstruction_bound=str(bound),canonical_free_coordinate_signature_matched=True,column_indices=indices,columns_attempted=len(indices),reconstructed=accepted,failures=failures,monomials=base['monomials'],known_unit_row_weights=base['known_unit_row_weights'],source_anchors=base['source_anchors'],input_hashes={p:hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()for p in paths},seconds=time.monotonic()-start,scope='Heuristic reconstruction of the same canonical modular kernel columns across admissible primes. Reconstruction alone is not a characteristic-zero row identity. All exact anchor and actual full source/target identities still required.');Path(outprefix+'.json').write_text(json.dumps(r,indent=2)+'\n');print('CRT_RECONSTRUCTED',len(accepted),'of',r['columns_attempted'],'bits',M.bit_length(),'seconds',r['seconds'],flush=True)
