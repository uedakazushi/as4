from pathlib import Path
import importlib.util,gzip,struct,json,collections,hashlib
spec=importlib.util.spec_from_file_location('trace','work/7953_compile_discovery_traces_to_full_R_circuit.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
prefix='/tmp/as4-research/8008_discovery_four_source_unit05'
raw=gzip.open(prefix+'_trace.bin.gz','rb').read();r=m.Reader(raw)
assert r.u32()==0x41533454 and r.u32()==27
ns,nt=r.u32(),r.u32();sha=r.text();keys=[r.u32()for _ in range(ns+nt)]
assert r.u32()==3;ka,pr,nd=r.u32(),r.u64(),r.u32()
for _ in range(nd):r.u32();r.item()
pk,P=r.col();assert pk==ka
records=[]
for _ in range(r.u32()):
 key=r.u32();n=r.u32();assert n in [0,1]
 if not n:continue
 assert r.u64()==pr;q=r.text();e=list(struct.unpack('<21q',r.get(168)));N=[]
 for _ in range(r.u32()):ex=r.u32();N.append([ex&255,ex>>8,r.text()])
 if key in keys[:ns]:records.append(dict(source=key,q=q,e=e,N=N))
groups=collections.defaultdict(list)
for a in records:groups[tuple(tuple(x)for x in a['N'])].append(a)
pairs=[]
for rs in groups.values():
 if len(rs)<2:continue
 rs.sort(key=lambda a:a['source']);b=rs[0]
 for a in rs[1:]:pairs.append(dict(destination=a['source'],donor=b['source'],destination_multiplier=a,donor_multiplier=b,formula='lambda=(q_destination/q_donor)*product S21^(e_destination-e_donor); C_destination-=lambda*C_donor cancels the last pivot contribution exactly'))
out=dict(status='CANDIDATE_EXACT_EQUAL_NUMERATOR_GROUPS_FOR_LAST_PIVOT_CANCELLATION_NO_SOURCE_OPERATION_APPLIED',input_parent_raw_sha256=sha,output_raw_sha256=json.load(open(prefix+'_report.json'))['output_raw_sha256'],literal_trace_raw_sha256=hashlib.sha256(raw).hexdigest(),source_multiplier_count=len(records),distinct_numerators=len(groups),equal_N_group_size_histogram=dict(collections.Counter(len(rs)for rs in groups.values())),one_donor_candidates=len(pairs),pairs=pairs,records=records)
Path('work/8011_unit05_last_multiplier_dependency_probe.json').write_text(json.dumps(out,indent=2)+'\n')
print(out['status'],len(records),len(groups),len(pairs),out['equal_N_group_size_histogram'])
