"""Candidate only: eliminate a unit-anchored syzygy after an auxiliary-source pivot.
Actual whole-column zero still requires native full-source preview and P/V/W.
"""
from pathlib import Path
import importlib.util,struct,json,gzip,hashlib,sympy as S
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
sp=importlib.util.spec_from_file_location('reader','work/7953_compile_discovery_traces_to_full_R_circuit.py');m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
P=json.load(open('work/8090_discovery_unit10_compressed_producer_certificate.json'));expected=P['output_raw_sha256'];C=json.load(open('work/8064_after_unit9_pair_product_degree2_candidates.json'))['candidates'][0];assert C['word']==8589934609 and C['unit_anchor_source']==165

def poly(N):return S.Poly.from_dict({(a,b):S.Rational(q)for a,b,q in N},(k,t),domain='QQ')
def value(v):
 q,e,N=v;return q*N.as_expr()*S.prod(f**a for f,a in zip(SF,e))
def combine(values):
 emin=[min(v[1][i]for v in values)for i in range(21)];p=0
 for q,e,N in values:p+=q*N.as_expr()*S.prod(f**(a-b)for f,a,b in zip(SF,e,emin))
 p=S.Poly(S.expand(p),k,t,domain='QQ')
 if p.is_zero:return None
 q,N=p.primitive();return q,emin,N

def multiply(a,b):
 return a[0]*b[0],[x+y for x,y in zip(a[1],b[1])],a[2]*b[2]
bykey={x['source']:x for x in C['coefficients']};A=bykey[165];a=poly(A['polynomial_weight']);assert len(a.terms())==1 and a.terms()[0][0]==(1,0)
zero={};checks=0
for key,B in bykey.items():
 if key==165:continue
 ratio=S.Poly(S.cancel(-poly(B['polynomial_weight']).as_expr()/a.as_expr()),k,t,domain='QQ');q,N=ratio.primitive();v=(q*S.Rational(A['q'])/S.Rational(B['q']),[x-y for x,y in zip(A['e'],B['e'])],N);zero[key]=v
 expected_ratio=-poly(B['polynomial_weight']).as_expr()/a.as_expr()*S.Rational(A['q'])/S.Rational(B['q'])*S.prod(f**(x-y)for f,x,y in zip(SF,A['e'],B['e']));assert S.cancel(value(v)-expected_ratio)==0;checks+=1
assert set(zero)=={1470,1496}
r=m.Reader(gzip.open('work/8094_unit10_division_source_ops.bin.gz','rb').read());assert(r.u32(),r.u32(),r.u32())==(0x41533445,28,21)and r.text()==expected
ops={};substitutions=0
for _ in range(r.u32()):
 key=r.u32();weights={}
 for _ in range(r.u32()):
  b=r.u32();assert r.u64()==0;q=S.Rational(r.text());e=list(struct.unpack('<21q',r.get(168)));N=0
  for _ in range(r.u32()):ex=r.u32();N+=S.Integer(r.text())*k**(ex&255)*t**(ex>>8)
  weights[b]=(q,e,S.Poly(N,k,t,domain='QQ'))
 if 165 in weights:
  old=weights.pop(165);substitutions+=1
  for b,v in zero.items():
   terms=[multiply(old,v)]+([weights[b]]if b in weights else[]);new=combine(terms)
   if new is not None:
    assert S.cancel(value(new)-sum(value(v)for v in terms))==0;weights[b]=new;checks+=1
   else:weights.pop(b,None)
 ops[key]=weights
assert r.u32()==2**32-1 and r.text()=='protected_source_donors_only'and r.p==len(r.b)
assert 165 not in ops;ops[165]=zero;dest=set(ops);donors={b for ws in ops.values()for b in ws};assert not dest&donors
raw=struct.pack('<III',0x41533445,28,21)+txt(expected)+struct.pack('<I',len(ops))
for key,weights in sorted(ops.items()):
 raw+=struct.pack('<II',key,len(weights))
 for b,(q,e,N)in sorted(weights.items()):raw+=struct.pack('<I',b)+item(0,N.as_expr(),q,e)
raw+=struct.pack('<I',2**32-1)+txt('protected_source_donors_only');path='work/8096_unit10_combined_syzygy_and_division_source_ops.bin.gz';sha=save(path,raw)
result=dict(status='CANDIDATE_POST_AUXILIARY_GAUSS_UNIT_ANCHOR_SYZYGY_ZEROING_AND_PROTECTED_DIVISION',input_raw_sha256=expected,file=path,ops_raw_sha256=sha,source_destination_operations=len(ops),source_AXPY_summands=sum(len(w)for w in ops.values()),syzygy_zeroing_destination=165,protected_sources=sorted(donors),old_division_donor_165_substitutions=substitutions,independent_Sympy_scalar_and_substitution_checks=checks,unknown_polynomial_inverse_used=False,only_inverse_of_unit_anchor_weight_QQ_times_k=True,actual_full_source_zero_still_requires_preview=True,actual_module_operation_applied=False)
Path('work/8096_unit10_combined_source_candidates.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result),flush=True)
