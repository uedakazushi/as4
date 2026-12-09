from pathlib import Path
from fractions import Fraction
import math,json,gzip,struct,hashlib,runpy,sys,time
read=runpy.run_path('work/7673_check_fixed_GF_source_witnesses.py')['decode_witness']
start=time.monotonic();paths=['/tmp/as4-research/7691_fixed_kappa5_unprojected144_p1000000007_extraction_witness.bin.gz'];paths +=[str(p)for p in Path('/tmp/as4-research').glob('7696_unprojected144_p*_extraction_witness.bin.gz')if Path('work/7696_witness_identity_p'+p.name.split('_p')[-1].split('_')[0]+'.json').exists()];paths=sorted(set(paths));base=read(paths[0]);coordinates=[(t,j,k)for t,T in enumerate(base['target_weights'])for j,(F,e)in enumerate(T['weights'])for k in range(len(F))];shape=[[(len(F),e)for F,e in T['weights']]for T in base['target_weights']];res=[0]*len(coordinates);modulus=1;primes=[]
for path in paths:
 W=read(path);p=W['prime'];assert p not in primes and W['keys']==base['keys'];assert [[(len(F),e)for F,e in T['weights']]for T in W['target_weights']]==shape;inv=pow(modulus%p,-1,p)
 for i,(t,j,k)in enumerate(coordinates):a=W['target_weights'][t]['weights'][j][0][k];res[i]+=modulus*((a-res[i])%p*inv%p)
 modulus*=p;primes.append(p)
bound=math.isqrt(modulus//2)
def rr(a):
 r0,r1=modulus,a%modulus;t0,t1=0,1
 while abs(r1)>bound:r0,r1,t0,t1=r1,r0-(r0//r1)*r1,t1,t0-(r0//r1)*t1
 if not t1 or abs(t1)>bound or math.gcd(r1,t1)!=1:return None
 q=Fraction(r1,t1)
 if math.gcd(q.denominator,modulus)!=1 or(q.numerator-a*q.denominator)%modulus:return None
 return q
# Quick failure prevents a large unsuccessful full pass; it never promotes candidates to identities.
probeidx=sorted(set(i*(len(res)-1)//255 for i in range(256)));probes=[rr(res[i])for i in probeidx];report=dict(status='QQ_SOURCE_WITNESS_RECONSTRUCTION_INCOMPLETE',prime_count=len(primes),primes=primes,modulus_bits=modulus.bit_length(),coefficient_count=len(res),probe_count=len(probes),failed_probe_count=sum(q is None for q in probes),scope='Candidate rational coefficients only; every characteristic-zero polynomial identity must independently pass before target membership.')
if any(q is None for q in probes)and'--force'not in sys.argv:Path('work/7698_QQ_witness_reconstruction_report.json').write_text(json.dumps(report,indent=2)+'\n');print('QQ_RECON_INCOMPLETE_PROBES',report['modulus_bits'],report['failed_probe_count'],flush=True);sys.exit(0)
qs=[rr(a)for a in res];failed=[i for i,q in enumerate(qs)if q is None];report['failed_full_coefficient_count']=len(failed)
if failed:Path('work/7698_QQ_witness_reconstruction_report.json').write_text(json.dumps(report,indent=2)+'\n');print('QQ_RECON_INCOMPLETE_FULL',len(failed),flush=True);sys.exit(0)
QQ=json.load(open('work/7694_exact_QQ_unprojected144_export_report.json'));raw=bytearray(struct.pack('<IIqIII',0x41533455,7,5,base['rows'],base['sources'],base['targets']))
def string(s):
 b=str(s).encode();raw.extend(struct.pack('<I',len(b)));raw.extend(b)
string(QQ['output_raw_sha256'])
for key in base['keys']:raw.extend(struct.pack('<I',key))
SF=[[0,1],[-2,1],[-4,1],[36,-5],[-24,10],[24,26]]
for a,b in SF:raw.extend(struct.pack('<qq',a,b))
lookup=dict(zip(coordinates,qs));height=0
for t,T in enumerate(base['target_weights']):
 raw.extend(struct.pack('<I',T['key']))
 for j,(F,e)in enumerate(T['weights']):
  co=[lookup[t,j,k]for k in range(len(F))];den=math.lcm(*(q.denominator for q in co));num=[q.numerator*(den//q.denominator)for q in co];raw.extend(struct.pack('<6q',*e));string(den);raw.extend(struct.pack('<I',len(num)))
  for n in num:string(n)
  height=max([height,den.bit_length()]+[abs(n).bit_length()for n in num])
path='/tmp/as4-research/7698_candidate_QQ_unprojected144_source_witness.bin.gz';Path(path).write_bytes(gzip.compress(raw,mtime=0));report.update(status='QQ_SOURCE_WITNESS_CANDIDATE_RECONSTRUCTED_INTEGER_IDENTITIES_PENDING',candidate_path=path,candidate_raw_sha256=hashlib.sha256(raw).hexdigest(),candidate_raw_bytes=len(raw),maximum_integer_polynomial_height_bits=height,seconds=time.monotonic()-start);Path('work/7698_QQ_witness_reconstruction_report.json').write_text(json.dumps(report,indent=2)+'\n');print('QQ_CANDIDATE',report['modulus_bits'],height,flush=True)
