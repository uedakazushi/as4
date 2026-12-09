from pathlib import Path
import gzip,shutil,json,hashlib,datetime
source=Path('work/4181_global_reconstruction_state/ff_save');dest=Path('work/4235_subset_resume_control/ff_save');assert not dest.exists();dest.mkdir(parents=True)
indices=[0,302,304,607];manifest=[]
for f in source.iterdir():
 if f.is_file()and f.name!='validation.gz':shutil.copyfile(f,dest/f.name)
for name in ['states','probes']:
 (dest/name).mkdir()
 for new,old in enumerate(indices):
  fs=list((source/name).glob(str(old)+'_*.gz'));assert len(fs)==1
  f=fs[0];before=(f.stat().st_size,f.stat().st_mtime_ns);data=f.read_bytes();after=(f.stat().st_size,f.stat().st_mtime_ns);assert before==after
  suffix=f.name.split('_',1)[1];target=dest/name/(str(new)+'_'+suffix);target.write_bytes(data);manifest.append({'original':str(f),'copy':str(target),'bytes':len(data),'sha256':hashlib.sha256(data).hexdigest()})
lines=gzip.decompress((source/'validation.gz').read_bytes()).decode().splitlines();assert len(lines)==609
(dest/'validation.gz').write_bytes(gzip.compress(('\n'.join([lines[0]]+[lines[i+1]for i in indices])+'\n').encode(),mtime=0));(dest/'tmp').mkdir();Path('work/4235_subset_resume_indices.txt').write_text('\n'.join(map(str,indices))+'\n');Path('work/4235_subset_resume_manifest.json').write_text(json.dumps({'status':'READ_ONLY_SELECTED_FUNCTION_SNAPSHOT_FOR_RESUME_CONTROL','indices':indices,'snapshot_time':datetime.datetime.now(datetime.timezone.utc).isoformat(),'files':manifest},indent=2)+'\n');print('SUBSET_RESUME_SNAPSHOT_READY')
