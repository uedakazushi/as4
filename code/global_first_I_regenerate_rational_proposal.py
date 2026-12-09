"""Optional long FireFly reconstruction. Its output is only a proposal.

Use the exact verifier afterwards. This tool never touches the original
4250 saved states, nor interprets successful reconstruction as an identity.
"""
from pathlib import Path
import argparse,subprocess,sys,os,time,json,hashlib
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from global_first_I_matrix_digest import matrix_digest
FIREFLY_COMMIT='4ce258e5ace6361513c4bdaac93a247cc0e3fdbb'

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--matrix',type=Path,default=ROOT/'work/global_first_I_generic_exact_replay/fresh_selected.bin');p.add_argument('--firefly',type=Path,default=ROOT/'work/FireFly');p.add_argument('--directory',type=Path,default=ROOT/'work/global_first_I_regenerated_proposals');p.add_argument('--jobs',type=int,default=2);p.add_argument('--resume',action='store_true');p.add_argument('--compile-only',action='store_true');args=p.parse_args();assert 1<=args.jobs<=2;matrix=args.matrix.resolve();assert matrix.is_file();metadata=matrix_digest(matrix);assert (metadata['sources'],metadata['targets'],metadata['all_rows'])==(304,2,494);firefly=args.firefly.resolve();assert subprocess.check_output(['git','-C',str(firefly),'rev-parse','HEAD'],text=True).strip()==FIREFLY_COMMIT;directory=args.directory.resolve();directory.mkdir(parents=True,exist_ok=True);binary=directory/'reconstruct';include=os.environ.get('AS4_FLINT_INCLUDE',str(ROOT/'work/native_deps/usr/include'));library=os.environ.get('AS4_FLINT_LIBRARY','/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/libflint.so.19.0.0');command=['g++','-std=c++17','-O2','-I'+str(firefly/'source/include'),'-I'+str(firefly/'build/include'),'-I'+include,str(ROOT/'code/global_first_I_reconstruct_witness.cpp'),str(firefly/'build/libfirefly.a'),library,'-lgmpxx','-lgmp','-lz','-lpthread','-Wl,-rpath,'+str(Path(library).parent),'-o',str(binary)]
 with (directory/'compile.txt').open('w') as f:subprocess.run(command,stdout=f,stderr=subprocess.STDOUT,check=True)
 if args.compile_only:
  subprocess.run([str(binary),str(matrix),str(directory/'unused.txt'),'--check'],check=True);return
 pending=list(range(4));active={};finished={};start=time.monotonic()
 while pending or active:
  while pending and len(active)<args.jobs:
   group=pending.pop(0);wd=directory/('group'+str(group));wd.mkdir(exist_ok=True);indices=wd/'indices.txt';indices.write_text('\n'.join(map(str,range(group,608,4)))+'\n');saved=wd/'ff_save'
   if args.resume:assert saved.is_dir(),'Resume requires explicitly existing saved states'
   else:assert not saved.exists(),'Existing saved states: use --resume or a fresh directory'
   stream=(wd/'reconstruction.txt').open('a' if args.resume else 'w');process=subprocess.Popen([str(binary),str(matrix),str(wd/'coefficients.txt'),'--resume' if args.resume else '--fresh',str(indices)],cwd=wd,stdout=stream,stderr=subprocess.STDOUT);active[group]=(process,stream);print('STARTED_PROPOSAL_GROUP',group,process.pid,flush=True)
  for group,(process,stream) in list(active.items()):
   status=process.poll()
   if status is None:continue
   stream.close();finished[group]=status;del active[group];assert status==0,('RECONSTRUCTION_FAILED',group,status);print('FINISHED_PROPOSAL_GROUP_NOT_PROOF',group,flush=True)
  if active:time.sleep(.5)
 functions=[None]*608
 for group in range(4):
  lines=[q.strip() for q in (directory/('group'+str(group))/'coefficients.txt').read_text().splitlines() if q.strip()];assert len(lines)==152
  for index,line in zip(range(group,608,4),lines):assert line.endswith(';') and functions[index] is None;functions[index]=line
 output=directory/'rational_proposal.txt';assert not output.exists(),'Refuse to overwrite merged proposal';output.write_text('\n'.join(functions)+'\n')
 with output.open('rb') as f:sha=hashlib.file_digest(f,'sha256').hexdigest()
 report={'status':'ALL608_RATIONAL_PROPOSALS_RETURNED_NOT_IDENTITY_PROOF','sha256':sha,'matrix_canonical_digest':metadata,'FireFly_commit':FIREFLY_COMMIT,'seconds':time.monotonic()-start};(directory/'proposal_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)

if __name__=='__main__':main()
