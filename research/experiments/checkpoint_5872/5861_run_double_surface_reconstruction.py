from pathlib import Path
import subprocess,json,time,datetime,hashlib
root=Path.cwd();dest=root/'work/5861_double_surface_reconstruction';dest.mkdir(exist_ok=True);binary=root/'work/5860_double_surface_reconstruct';matrix=root/'work/5858_double_surface_basis300.bin';start=time.monotonic();active={};done={}
for group in range(2):
 wd=dest/('group'+str(group));wd.mkdir(exist_ok=True);assert not(wd/'ff_save').exists();ids=wd/'indices.txt';ids.write_text('\n'.join(map(str,range(group,600,2)))+'\n');stream=(wd/'reconstruction.txt').open('w');process=subprocess.Popen([str(binary),str(matrix),str(wd/'coefficients.txt'),'--fresh',str(ids)],cwd=wd,stdout=stream,stderr=subprocess.STDOUT);active[group]=(process,stream);print('STARTED_DOUBLE_TWO_VARIABLE_PROPOSAL_GROUP',group,process.pid,flush=True)
while active:
 for g,(p,f)in list(active.items()):
  if p.poll()is None:continue
  f.close();done[g]=p.returncode;del active[g];print('PROPOSAL_GROUP_FINISHED',g,p.returncode,time.monotonic()-start,flush=True)
 report={'status':'RECONSTRUCTION_ACTIVE_NOT_A_POLYNOMIAL_IDENTITY_PROOF'if active else'RECONSTRUCTION_JOBS_FINISHED','active':{str(g):p.pid for g,(p,f)in active.items()},'done':done,'seconds':time.monotonic()-start,'updated_utc':datetime.datetime.now(datetime.timezone.utc).isoformat()};(dest/'state.json').write_text(json.dumps(report,indent=2)+'\n');time.sleep(.5)
assert done=={0:0,1:0}or done=={1:0,0:0},done
out=[None]*600
for g in range(2):
 lines=[s for s in(dest/('group'+str(g))/'coefficients.txt').read_text().splitlines()if s.strip()];assert len(lines)==300
 for i,line in zip(range(g,600,2),lines):assert line.endswith(';');out[i]=line
p=dest/'rational_proposal.txt';p.write_text('\n'.join(out)+'\n');report.update(status='ALL600_DOUBLE_TWO_VARIABLE_RATIONAL_PROPOSALS_RETURNED_NOT_A_PROOF',proposal_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),proposal_bytes=p.stat().st_size,seconds=time.monotonic()-start);(dest/'proposal_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
