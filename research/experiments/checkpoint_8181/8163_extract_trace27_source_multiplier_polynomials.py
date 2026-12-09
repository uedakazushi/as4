"""Single actual G27 frame -> full pinned source multipliers for E candidates."""
from pathlib import Path
import importlib.util,gzip,struct,json,collections,hashlib,sys
spec=importlib.util.spec_from_file_location('trace','work/7953_compile_discovery_traces_to_full_R_circuit.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
prefix=sys.argv[1];raw=gzip.open(prefix+'_trace.bin.gz','rb').read();R=json.load(open(prefix+'_report.json'));r=m.Reader(raw)
assert hashlib.sha256(raw).hexdigest()==R['trace_raw_sha256']
assert r.u32()==0x41533454 and r.u32()==27
ns,nt=r.u32(),r.u32();sha=r.text();assert sha==R['input_raw_sha256'];keys=[r.u32()for _ in range(ns+nt)];assert len(set(keys))==len(keys)
assert r.u32()==3;pc,pr=r.u32(),r.u64();nd=r.u32();donors={}
for _ in range(nd):
 key=r.u32();word,value=r.item();assert word==0 and key not in donors and key in keys[:ns]and key!=pc;donors[key]=value
pk,P=r.col();assert pk==pc and pr in P and pc in keys[:ns] and nd==R['source_axpy_operations']
records=[];seen=set();count=r.u32();assert count==ns+nt-1
for _ in range(count):
 key=r.u32();n=r.u32();assert key in keys and key!=pc and key not in seen and n in [0,1];seen.add(key)
 if not n:continue
 assert r.u64()==pr;q=r.text();e=list(struct.unpack('<21q',r.get(168)));N=[]
 for _ in range(r.u32()):ex=r.u32();N.append([ex&255,ex>>8,r.text()])
 if key in keys[:ns]:records.append(dict(source=key,q=q,e=e,N=N))
assert r.u32()==2**32-1 and r.u32()==1 and r.text()==R['output_raw_sha256']and r.u32()==ns-1 and r.u32()==nt
stop=r.text();assert r.p==len(raw)
groups=collections.defaultdict(list)
for a in records:groups[tuple(tuple(x)for x in a['N'])].append(a)
out=dict(status='CANDIDATE_SOURCE_MULTIPLIERS_FROM_FULL_HASH_PINNED_ACTUAL_SINGLE_G27_TRACE_NO_SOURCE_OPERATION',input_parent_raw_sha256=sha,output_raw_sha256=R['output_raw_sha256'],literal_trace_raw_sha256=hashlib.sha256(raw).hexdigest(),pivot_source=pc,pivot_word=pr,source_multiplier_count=len(records),distinct_numerators=len(groups),equal_N_group_size_histogram=dict(collections.Counter(len(rs)for rs in groups.values())),records=records)
Path(sys.argv[2]).write_text(json.dumps(out,indent=2)+'\n');print('ACTUAL_G27_SOURCE_MULTIPLIERS',len(records),len(groups))
