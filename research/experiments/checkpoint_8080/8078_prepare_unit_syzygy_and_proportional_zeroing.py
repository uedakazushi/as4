from pathlib import Path
from fractions import Fraction
import importlib.util,struct,json,gzip,hashlib,sympy as S
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
sp=importlib.util.spec_from_file_location('reader','work/7953_compile_discovery_traces_to_full_R_circuit.py');m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
c=json.load(open('work/7937_discovery_S21_branch_chain.json'));expected=c['active_raw_sha256'];assert expected=='ddb2c3c396baa12c6a9c6714e03e338d636135579c10cd1c42b3183409b88afc'
mass=json.load(open('work/8077_current_E04_source_mass_and_unit_parts.json'));groups=json.load(open('work/8076_unit_E04_full_source_proportional_candidates.json'));assert mass['input_raw_sha256']==groups['raw_sha256']==expected
bykey={a['source']:a for a in mass['source_mass']};A=54;old_selected=json.load(open('work/8070_selected_actual_zero_auxiliary_candidate.json'))['candidate'];r=m.Reader(gzip.open(old_selected['source_ops_file'],'rb').read())
assert(r.u32(),r.u32(),r.u32())==(0x41533445,28,21);old_input=r.text();assert r.u32()==1 and r.u32()==A
old_weights={}
for _ in range(r.u32()):
 key=r.u32();assert r.u64()==0;q=S.Rational(r.text());e=list(struct.unpack('<21q',r.get(168)));N=0
 for _ in range(r.u32()):ex=r.u32();N+=S.Integer(r.text())*k**(ex&255)*t**(ex>>8)
 old_weights[key]=(-q,e,S.Poly(N,k,t,domain='QQ')) # Current auxiliary vector uses -lambda_old.
assert r.u32()==2**32-1 and r.text()=='protected_source_donors_only'and r.p==len(r.b)
base=json.load(open('work/8051_after_unit_batch_fresh_small_numerators.json'));assert old_input==base['input_raw_sha256'];records={(a['source'],a['word']):a for a in base['records']}
proportional=[]
for group in groups['groups_with_duplicates']:
 assert A not in group;B=group[0];b=bykey[B]
 for a in group[1:]:
  v=bykey[a];q=Fraction(v['unit_part_q'])/Fraction(b['unit_part_q']);e=[x-y for x,y in zip(v['unit_part_e'],b['unit_part_e'])]
  proportional.append((a,{B:(S.Rational(str(q)),e,S.Poly(1,k,t,domain='QQ'))}))
assert len(proportional)==53
def literal(value):
 q,e,N=value;return item(0,N.as_expr(),q,e)
def combine(values):
 emin=[min(v[1][i]for v in values)for i in range(21)];poly=0
 for q,e,N in values:poly+=q*N.as_expr()*S.prod(f**(a-b)for f,a,b in zip(SF,e,emin))
 P=S.Poly(S.expand(poly),k,t,domain='QQ')
 if P.is_zero:return None
 q,N=P.primitive();return q,emin,N
def value(v):
 q,e,N=v;return q*N.as_expr()*S.prod(f**a for f,a in zip(SF,e))
def ops_bytes(ops):
 raw=struct.pack('<III',0x41533445,28,21)+txt(expected)+struct.pack('<I',len(ops))
 for a,weights in ops:
  raw+=struct.pack('<II',a,len(weights))
  for b,v in weights.items():raw+=struct.pack('<I',b)+literal(v)
 return raw+struct.pack('<I',2**32-1)+txt('protected_source_donors_only')
out=[]
for i,C in enumerate(json.load(open('work/8064_after_unit9_pair_product_degree2_candidates.json'))['candidates'][:4]):
 desired={};total=S.Poly(0,k,t,domain='QQ')
 for b in C['coefficients']:
  row=records[b['source'],C['word']];assert(row['q'],row['e'],row['N'])==(b['q'],b['e'],b['actual_N'])
  weight=S.Poly.from_dict({(a,j):S.Rational(q)for a,j,q in b['polynomial_weight']},(k,t),domain='QQ')
  total+=weight*S.Poly.from_dict({(a,j):S.Integer(q)for a,j,q in b['actual_N']},(k,t),domain='QQ')
  content,N=weight.primitive();desired[b['source']]=(content/S.Rational(b['q']),[-e-u for e,u in zip(b['e'],C['target_known_S21_powers'])],N)
 U=S.Poly.from_dict({(a,j):S.Rational(q)for a,j,q in C['target_unit_N']},(k,t),domain='QQ');assert total==U
 delta={}
 for b in sorted(set(old_weights)|set(desired)):
  terms=[]
  if b in old_weights:terms.append(old_weights[b])
  if b in desired:
   q,e,N=desired[b];terms.append((-q,e,N))
  v=combine(terms)
  if v is not None:
   assert S.cancel(value(v)-(value(old_weights[b])if b in old_weights else 0)+(value(desired[b])if b in desired else 0))==0
   delta[b]=v
 assert len(delta)==3 and not(set(delta)&{a for a,w in proportional})and A not in delta
 scalarraw=struct.pack('<IIII',0x41533456,21,0,len(delta))
 for b,v in delta.items():scalarraw+=struct.pack('<II',b,1)+literal(v)
 scalar='work/8078_unit_syzygy'+str(i)+'_scalars.bin.gz';sh=save(scalar,scalarraw)
 operations=[(A,delta)]+proportional;dest={a for a,w in operations};donors={b for a,w in operations for b in w};assert not dest&donors
 opraw=ops_bytes(operations);ops='work/8078_unit_syzygy'+str(i)+'_combined_source_ops.bin.gz';oh=save(ops,opraw)
 out.append(dict(file=scalar,raw_sha256=sh,input_raw_sha256=expected,source_a=A,pivot_word=C['word'],donors=list(delta),source_ops_file=ops,source_ops_raw_sha256=oh,source_destination_operations=len(operations),source_AXPY_summands=sum(len(w)for a,w in operations),source_A_terms_before=bykey[A]['NN'],zeroing_destinations=[a for a,w in proportional],predicted_zeroing_NN_saving=sum(bykey[a]['NN']for a,w in proportional),expected_unit_polynomial='1',proportional_relations_still_require_actual_all_cell_verification=True))
Path('work/8078_unit_syzygy_and_zeroing_candidates.json').write_text(json.dumps(out,indent=2)+'\n')
Path('work/8078_unit_syzygy_exact_scalar_certificate.json').write_text(json.dumps(dict(status='PASS_FOUR_EXACT_THREE_SOURCE_UNIT_REPLACEMENTS_TRANSPORTED_THROUGH_VERIFIED_AUXILIARY_E',input_raw_sha256=expected,original_candidate_input=old_input,candidates=4,source_a=A,unit_replacement_donors=[165,1470,1496],coefficient_differences_independently_checked_by_Sympy=True,all_donor_columns_protected_in_current_parent=True,combined_unit_proportional_hash_candidates=53,combined_source_operations=54,combined_source_AXPY_summands=56,unknown_polynomial_inverse_used=False,matrix_operation_applied=False),indent=2)+'\n')
print('UNIT_SYZYGY_AND_PROPORTIONAL_ZEROING_CANDIDATES_READY',len(out))
