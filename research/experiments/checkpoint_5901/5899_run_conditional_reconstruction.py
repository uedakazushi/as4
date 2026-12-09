from pathlib import Path
import subprocess,json,time,datetime,hashlib
root=Path.cwd();dest=root/'work/5899_conditional_reconstruction';dest.mkdir(exist_ok=True);binary=root/'work/5896_conditional_reconstruct';matrix=root/'work/5896_conditional472_matrix.bin';start=time.monotonic();active={};done={};pending=[0,1,2]
while pending or active:
 while pending and len(active)<2:
  g=pending.pop(0);wd=dest/('group'+str(g));wd.mkdir(exist_ok=True);assert not(wd/'ff_save').exists();ids=wd/'indices.txt';ids.write_text('\n'.join(map(str,range(g*472,(g+1)*472)))+'\n');stream=(wd/'reconstruction.txt').open('w');p=subprocess.Popen([str(binary),str(matrix),str(wd/'coefficients.txt'),'--fresh',str(ids)],cwd=wd,stdout=stream,stderr=subprocess.STDOUT);active[g]=(p,stream);print('CONDITIONAL_RECONSTRUCTION_GROUP_STARTED',g,p.pid,flush=True)
 for g,(p,f)in list(active.items()):
  if p.poll()is None:continue
  f.close();done[g]=p.returncode;del active[g];print('CONDITIONAL_PROPOSAL_GROUP_FINISHED',g,p.returncode,time.monotonic()-start,flush=True)
 report={'status':'CONDITIONAL_1416_PROPOSALS_IN_PROGRESS_NOT_MEMBERSHIP_PROOF'if active or pending else'CONDITIONAL_PROPOSAL_JOBS_FINISHED','active':{str(g):p.pid for g,(p,f)in active.items()},'pending':pending,'done':done,'seconds':time.monotonic()-start,'updated_utc':datetime.datetime.now(datetime.timezone.utc).isoformat()};(dest/'state.json').write_text(json.dumps(report,indent=2)+'\n');time.sleep(.5)
assert len(done)==3 and not any(done.values()),done
out=[]
for g in range(3):
 lines=[s for s in(dest/('group'+str(g))/'coefficients.txt').read_text().splitlines()if s.strip()];assert len(lines)==472 and all(s.endswith(';')for s in lines);out.extend(lines)
p=dest/'rational_proposal.txt';p.write_text('\n'.join(out)+'\n');report.update(status='ALL1416_CONDITIONAL_RATIONAL_PROPOSALS_RETURNED_NOT_MEMBERSHIP_PROOF',proposal_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),proposal_bytes=p.stat().st_size,seconds=time.monotonic()-start);(dest/'proposal_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
