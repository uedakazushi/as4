from pathlib import Path
from fractions import Fraction
import gzip,struct,hashlib,json,runpy,sys

def read_QQ_witness(path):
 raw=gzip.open(path,'rb').read();at=0
 def rd(n):
  nonlocal at
  b=raw[at:at+n];assert len(b)==n;at+=n;return b
 def u32():return struct.unpack('<I',rd(4))[0]
 def u64():return struct.unpack('<Q',rd(8))[0]
 def string():return rd(u32()).decode()
 assert(u32(),u32())==(0x41533455,7);k=struct.unpack('<q',rd(8))[0];m,ns,nt=u32(),u32(),u32();sha=string();keys=[u32()for _ in range(ns+nt)];sf=[list(struct.unpack('<qq',rd(16)))for _ in range(6)];targets=[]
 for t in range(nt):
  key=u32();weights=[]
  for j in range(ns):
   e=list(struct.unpack('<6q',rd(48)));den=int(string());assert den>0;N=[int(string())for _ in range(u32())];assert not N or N[-1];weights.append({'N':N,'den':den,'e':e})
  targets.append({'key':key,'weights':weights})
 assert at==len(raw)
 return dict(kappa=k,rows=m,sources=ns,targets=nt,parent_QQ_sha256=sha,keys=keys,SF=sf,weights=targets,raw_sha256=hashlib.sha256(raw).hexdigest())

def convert(witness,GFmetadata,physical_words,parentRAWsha,output):
 W=read_QQ_witness(witness);M=runpy.run_path('work/7664_fixed_GF_matrix_codec.py')['decode_fixed_GF_matrix'](GFmetadata);assert W['keys']==[c['key']for c in M['columns']]and(W['kappa'],W['sources'],W['targets'])==(M['kappa'],M['sources'],M['targets']);SF=[[0,1],[-2,1],[-4,1],[36,-5],[-24,10],[24,26]];assert W['SF']==SF and all([a%M['prime'],b%M['prime']]==f for(a,b),f in zip(SF,M['known_linear_factors']));assert len(physical_words)==len(set(physical_words));raw=bytearray(struct.pack('<IIqIII',0x41533455,11,5,len(physical_words),W['sources'],W['targets']))
 def string(x):b=str(x).encode();raw.extend(struct.pack('<I',len(b)));raw.extend(b)
 string(parentRAWsha)
 for word in physical_words:raw.extend(struct.pack('<Q',word))
 for key in W['keys']:raw.extend(struct.pack('<I',key))
 for f in SF:raw.extend(struct.pack('<qq',*f))
 records=[]
 for t,T in enumerate(W['weights']):
  assert T['key']==W['keys'][W['sources']+t];raw.extend(struct.pack('<I',T['key']));Ut=M['columns'][W['sources']+t]['known_unit_scale_exponents'];record=[]
  for j,h in enumerate(T['weights']):
   delta=[a-b for a,b in zip(M['columns'][j]['known_unit_scale_exponents'],Ut)];scalar=Fraction(1)
   for f,power in zip(SF,delta):scalar*=Fraction(f[1])**power
   e=[a+b for a,b in zip(h['e'],delta)];co=[Fraction(n,h['den'])*scalar for n in h['N']];den=1
   for q in co:den=__import__('math').lcm(den,q.denominator)
   N=[q.numerator*(den//q.denominator)for q in co]
   if not N:e=[0]*6
   raw.extend(struct.pack('<6q',*e));string(den);raw.extend(struct.pack('<I',len(N)))
   for n in N:string(n)
   record.append({'N':N,'den':den,'e':e})
  records.append(record)
 Path(output).write_bytes(gzip.compress(raw,mtime=0));return dict(status='QQ_KNOWN_UNIT_COLUMN_SCALES_TRANSPORTED_PENDING_FULL_PHYSICAL_IDENTITIES',specialization_kappa=5,rows=len(physical_words),sources=W['sources'],targets=W['targets'],physical_parent_raw_sha256=parentRAWsha,scaled_input_witness_raw_sha256=W['raw_sha256'],GF_scale_metadata_raw_sha256=M['raw_sha256'],physical_witness_raw_sha256=hashlib.sha256(raw).hexdigest(),physical_witness_raw_bytes=len(raw),formula='g_tj = h_tj * U_j/U_t. Original SF_i=l_i*F_i with monic F_i, so exponent e_g=e_h+u_j-u_t and polynomial scalar multiplies by product l_i^(u_j-u_t). Only nonzero QQ constants and six known SF factors are inverted.',scope='Exact coefficient conversion only. Full physical R15 source/target identities and original AS inference require separate checks.'),records
if __name__=='__main__':
 W=json.load(open('work/7713_actual_exact_QQ_short_witness_identity_certificate.json'));E=json.load(open('work/7695_fixed_C0_unprojected144_domain_equivalence_certificate.json'));words=sorted(E['retained_word_rows']+E['deleted_rows']);assert len(words)==261
 output='/tmp/as4-research/7714_actual_physical261_R5_source_witness.bin.gz';report,records=convert('/tmp/as4-research/7713_actual_QQ_short_witness_dixon_witness.bin.gz','/tmp/as4-research/7691_fixed_kappa5_unprojected144_p1000000007_matrix.bin.gz',words,E['physical_parent_raw_sha256'],output);assert report['scaled_input_witness_raw_sha256']==W['witness_raw_sha256'];Path('work/7714_actual_physical261_R5_witness_transport.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['physical_witness_raw_bytes'],flush=True)
