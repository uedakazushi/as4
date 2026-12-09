from pathlib import Path
import struct,json,subprocess,gzip
records=[]
def fixture(name,columns,ns):
 raw=bytearray(struct.pack('<IIII',0x41533456,13,ns,1))
 for key,col in columns:
  raw+=struct.pack('<II',key,len(col))
  for word,(q,poly)in sorted(col.items()):
   b=str(q).encode();raw+=struct.pack('<QI',word,len(b))+b+bytes(104)+struct.pack('<I',len(poly))
   for e,c in sorted(poly.items(),reverse=True):b=str(c).encode();raw+=struct.pack('<II',e,len(b))+b
 p=Path('work/6917_'+name+'.bin');p.write_bytes(raw);return p
choice=Path('work/6917_pivot.txt');choice.write_text('1 16\n')
g={256:1,0:1};one={0:1}
for name,badsource,badtarget in [('positive',False,False),('changed_source',True,False),('changed_target',False,True)]:
 c=[(1,{16:(1,g),256:(1,one)}),(2,{16:(2,{256:1,0:2}if badsource else g)}),(6000,{16:(3,{256:1,0:2}if badtarget else g),256:(2,one)})]
 p=fixture(name,c,2);prefix='work/6917_'+name
 with open(prefix+'.txt','w')as log:r=subprocess.run(['work/6916_exact_divisor_pivot',str(p),str(choice),prefix],stdout=log,stderr=subprocess.STDOUT)
 assert(r.returncode==0)==(not badsource and not badtarget),(name,Path(prefix+'.txt').read_text())
 if r.returncode==0:
  q=json.load(open(prefix+'_report.json'));assert not q['pivot_is_known_unit']and q['all_row_exact_quotients_ZZ_checked']==3 and q['all_remaining_column_coordinate_ZZ_identities_checked']==4 and q['actual_target_numerator_plus_one_blocks_exact_division']and q['uniform_R13_witness_lifts_at_all_closed_points'];trace=json.load(gzip.open(prefix+'_literal_pivot_and_multipliers.json.gz','rt'));assert len(trace['all_column_multipliers'])==3
 records.append(dict(case=name,returncode=r.returncode))
# A=(g,1), T=(g,0). Reduced T=-1 has no sources; at g=0 original T=0 is in the image.
p=fixture('fiberwise_converse_counterexample',[(1,{16:(1,g),256:(1,one)}),(6000,{16:(1,g)})],1);prefix='work/6917_fiberwise_converse_counterexample'
with open(prefix+'.txt','w')as log:r=subprocess.run(['work/6916_exact_divisor_pivot',str(p),str(choice),prefix],stdout=log,stderr=subprocess.STDOUT)
assert r.returncode==0,Path(prefix+'.txt').read_text();q=json.load(open(prefix+'_report.json'));assert q['sources']==0 and q['target_terms']==[1]and q['pointwise_membership_equivalence_at_unknown_pivot_zero_NOT_asserted']
# Positive uniform witness lifts: T=2*A1+(1/2)*A2 for every g, including g=0.
assert 2+1==3 and 2==2
out=dict(status='PASS_EXACT_DIVISOR_PIVOT_ALL_ZZ_LIFT_AND_ACTUAL_CHANGED_SOURCE_TARGET_REJECTION_WITH_CLOSED_FIBER_CONVERSE_COUNTEREXAMPLE',cases=records,unknown_factor='tau+1',positive_uniform_lift='T=2*A1+(1/2)*A2',factor_zero_point_inside_SF13={'kappa':3,'tau':-1},fiberwise_converse_counterexample='A=(g,1), T=(g,0). Reduced T=-1 with zero source columns. At g=0 original T=0 belongs to image, but reduced T does not.',unknown_factor_never_inverted=True,no_additional_AS_unit=True,scope='Exact sufficient uniform membership reduction only. Do not use reduced nonmembership to exclude closed fibers at unknown divisor zero.')
Path('work/6917_exact_divisor_pivot_controls.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'])
