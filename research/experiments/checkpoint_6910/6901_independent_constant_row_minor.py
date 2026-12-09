from pathlib import Path
from fractions import Fraction
from flint import nmod_mat,fmpz
import struct,json,gzip,hashlib,time
started=time.monotonic();certpath=Path('work/6900_constant_row_obstruction_minor.json');d=json.loads(certpath.read_text());p=d['prime'];assert fmpz(p).is_prime();nr=d['dimension'];words=d['word_rows'];assert nr==317 and len(words)==len(set(words))==nr
selected=d['selected_source_evaluations'];assert len(selected)==nr;wanted={}
for i,x in enumerate(selected):wanted.setdefault(x['source_key'],[]).append((i,x['kappa_mod_p'],x['tau_mod_p']))
path=Path(d['input']);raw=gzip.decompress(path.read_bytes());magic,units,ns,nt=struct.unpack_from('<IIII',raw);assert(magic,units,ns,nt)==(0x41533456,13,660,3);at=16;computed=[[0]*nr for _ in range(nr)];wordid={w:i for i,w in enumerate(words)};observed=set();power_cache={};scale_cache={};negative=None;admissible_denominators=0
for j in range(ns+nt):
 key,count=struct.unpack_from('<II',raw,at);at+=8;requests=wanted.get(key,[]);assert not requests or j<ns
 if requests:observed.add(key)
 for _ in range(count):
  word,nq=struct.unpack_from('<QI',raw,at);at+=12;q=Fraction(raw[at:at+nq].decode());at+=nq;ep=struct.unpack_from('<13q',raw,at);at+=104;nn=struct.unpack_from('<I',raw,at)[0];at+=4
  # Every source entry must lie in the p-integral coefficient ring used for reduction.
  if j<ns:assert q.denominator%p;admissible_denominators+=1
  vals=[0]*len(requests);first_term=None
  for h in range(nn):
   ex,nc=struct.unpack_from('<II',raw,at);at+=8;assert ex>>16==0
   if requests:
    c=int(raw[at:at+nc]);first_term=(ex,c)if first_term is None else first_term
    for z,(i,k,t)in enumerate(requests):
     ck=(k,t,ex)
     if ck not in power_cache:power_cache[ck]=pow(k,ex&255,p)*pow(t,ex>>8,p)%p
     vals[z]=(vals[z]+c*power_cache[ck])%p
   at+=nc
  if not requests:continue
  assert word in wordid
  for z,(i,k,t)in enumerate(requests):
   ck=(k,t,ep)
   if ck not in scale_cache:
    sf=[k,t,t-2,t-4,k*k-k*t+2*k+1,k-1,k+1,(k+5)*t-6*k+6,(5*k+1)*t+6*k-6,k-2,2*k-1,k-8,8*k-1];assert all(x%p for x in sf);u=1
    for x,e in zip(sf,ep):u=u*pow(x,e,p)%p
    scale_cache[ck]=u
   scalar=q.numerator*pow(q.denominator,-1,p)%p*scale_cache[ck]%p;computed[i][wordid[word]]=vals[z]*scalar%p
   if negative is None and first_term:
    ex,c=first_term;delta=scalar*power_cache[(k,t,ex)]%p;assert delta;negative=dict(source_key=key,word_row=word,parameter_exponent_packed=ex,original_integer_coefficient=str(c),changed_integer_coefficient=str(c+1),evaluation_delta_mod_p=delta,minor_row=i,minor_column=wordid[word])
assert at==len(raw)and observed==set(wanted);assert computed==d['matrix_mod_prime'],'ACTUAL_SOURCE_ONLY_MINOR_ENTRIES_MISMATCH'
det=int(nmod_mat(computed,p).det());assert det==d['determinant_mod_prime']and det!=0
assert negative;ri=negative['minor_row'];ci=negative['minor_column'];assert(computed[ri][ci]+negative['evaluation_delta_mod_p'])%p!=d['matrix_mod_prime'][ri][ci]
r=dict(status='PASS_INDEPENDENT_ACTUAL_SOURCE_FULL_RANK_MODULAR_MINOR_PROVES_NO_NONZERO_CONSTANT_QQ_LEFT_RELATION_FOR_THIS_MATRIX',input=str(path),input_compressed_sha256=hashlib.file_digest(path.open('rb'),'sha256').hexdigest(),input_uncompressed_sha256=hashlib.sha256(raw).hexdigest(),native_minor=str(certpath),native_minor_sha256=hashlib.sha256(certpath.read_bytes()).hexdigest(),prime=p,prime_independently_checked=True,dimension=nr,all_actual_source_minor_entries_independently_evaluated=nr*nr,all_source_entry_QQ_denominators_p_admissible=admissible_denominators,all_selected_points_SF13_nonzero=True,independent_determinant_mod_prime=det,actual_selected_source_integer_coefficient_plus_one_rejected_by_fixed_entry_certificate=negative,proof='All source entries and chosen evaluation maps are defined over Z_(p). A hypothetical nonzero QQ constant left relation clears to a primitive integer vector, nonzero mod p. Its evaluations annihilate this source-only minor, contradicting its nonzero determinant. Therefore no nonzero constant QQ left relation exists. This does not exclude polynomial/R13 left relations.',scope='Exact negative method result for this exploratory matrix. No R13 row independence, target membership, global necessity, AS regularity or classification claim.',seconds=time.monotonic()-started)
Path('work/6901_independent_constant_row_minor.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],'dimension',nr,'det',det,'seconds',r['seconds'],flush=True)
