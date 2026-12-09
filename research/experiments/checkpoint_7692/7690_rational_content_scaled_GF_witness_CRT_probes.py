from pathlib import Path
import json,runpy,math,hashlib,sys
from fractions import Fraction
read=runpy.run_path('work/7673_check_fixed_GF_source_witnesses.py')['decode_witness']
def rational_reconstruction(a,m):
 bound=math.isqrt(m//2);r0,r1=m,a%m;t0,t1=0,1
 while abs(r1)>bound:r0,r1,t0,t1=r1,r0-(r0//r1)*r1,t1,t0-(r0//r1)*t1
 if not t1 or abs(t1)>bound or math.gcd(r1,t1)!=1:return None
 q=Fraction(r1,t1)
 if math.gcd(q.denominator,m)!=1 or(q.numerator-a*q.denominator)%m:return None
 return q
paths=['/tmp/as4-research/7675_actual_fixed_kappa5_GF_witness_p1000000007_witness.bin.gz']
paths +=[str(p)for p in Path('/tmp/as4-research').glob('7676_fixed_kappa5_GF_p*_witness.bin.gz')if Path('work/7676_witness_identity_p'+p.name.split('_p')[-1].split('_')[0]+'.json').exists()]
paths=sorted(set(paths),key=lambda p:read(p)['prime']);contents=json.load(open("work/7689_actual_exact_QQ_column_contents.json"))["columns"];base=None;res=[];modulus=1;primes=[];fingerprints=[];coords=None
for path in paths:
 W=read(path);p=W['prime'];shape=[[(len(N),e)for N,e in t['weights']]for t in W['target_weights']]
 if base is None:
  base=shape;coordinates=[(t,j,k)for t,T in enumerate(W['target_weights'])for j,(N,e)in enumerate(T['weights'])for k in range(len(N))];coords=[coordinates[i*(len(coordinates)-1)//63]for i in range(64)];res=[0]*len(coords)
 assert shape==base,('unstable shape',p)
 inv=pow(modulus%p,-1,p)
 for i,(t,j,k)in enumerate(coords):a=W['target_weights'][t]['weights'][j][0][k];src=contents[j];tgt=contents[W['sources']+t];assert src['key']==W['keys'][j] and tgt['key']==W['keys'][W['sources']+t];qsrc=int(src['rational_content_numerator'])%p*pow(int(src['rational_content_denominator'])%p,-1,p)%p;qtgt=int(tgt['rational_content_numerator'])%p*pow(int(tgt['rational_content_denominator'])%p,-1,p)%p;a=a*qsrc%p*pow(qtgt,-1,p)%p;res[i]+=modulus*((a-res[i])%p*inv%p)
 modulus*=p;primes.append(p);qs=[rational_reconstruction(a,modulus)for a in res];fingerprints.append({'prime_count':len(primes),'modulus_bits':modulus.bit_length(),'reconstructed_probe_count':sum(q is not None for q in qs),'max_probe_height_bits':max((max(abs(q.numerator).bit_length(),q.denominator.bit_length())for q in qs if q is not None),default=0),'candidate_probes':[str(q)if q is not None else None for q in qs]})
report=dict(status='RATIONAL_CONTENT_SCALED_MODULAR_WITNESS_CRT_PROBES_CHAR0_UNVERIFIED',primes=primes,stable_weight_shapes=True,coefficient_count=len(coordinates),probe_coordinates=coords,CRT_modulus_bits=modulus.bit_length(),stages=fingerprints,scope='Rational reconstruction probes only. Must stabilize at fresh primes and verify every full fixed-kappa original integer identity before any characteristic-zero source membership.')
Path('work/7690_rational_content_scaled_GF_witness_CRT_probe_report.json').write_text(json.dumps(report,indent=2)+'\n');print('CRT_PROBE',primes,report['CRT_modulus_bits'],fingerprints[-1]['reconstructed_probe_count'],fingerprints[-1]['max_probe_height_bits'],flush=True)
