"""Freeze only our research job while copying validated per-function saved data."""
from pathlib import Path
import gzip,zlib,json,hashlib,os,signal,time,shutil,datetime,argparse

def complete_gzip_prefix(data):
 pos=0;lines=0;members=0
 while pos<len(data):
  z=zlib.decompressobj(31)
  decoded=z.decompress(data[pos:])
  if not z.eof:break
  used=len(data)-pos-len(z.unused_data)
  if used<=0:raise ValueError('invalid gzip member length')
  pos+=used;lines+=decoded.count(b'\n');members+=1
 if not pos:raise ValueError('no complete gzip member')
 return data[:pos],{'complete_members':members,'saved_probe_lines':lines,'dropped_incomplete_trailing_bytes':len(data)-pos}

def controls():
 a=gzip.compress(b'first\n',mtime=0);b=gzip.compress(b'second\n',mtime=0)
 p,r=complete_gzip_prefix(a+b);assert p==a+b and r['saved_probe_lines']==2
 p,r=complete_gzip_prefix(a+b[:len(b)//2]);assert p==a and gzip.decompress(p)==b'first\n'and r['dropped_incomplete_trailing_bytes']
 bad=bytearray(a);bad[-8]^=1
 try:complete_gzip_prefix(bytes(bad))
 except zlib.error:pass
 else:raise AssertionError('corrupt complete CRC accepted')
 return {'status':'PASS_COMPLETE_GZIP_PREFIX_AND_NEGATIVE_CRC_CONTROL'}

def snapshot(pid,destination,keep_paused=False):
 source=Path('work/4181_global_reconstruction_state/ff_save');dest=Path(destination);assert not dest.exists();meta=json.load(open('work/4179_global_reconstruction_basis.json'));basis=meta['source_basis_keys'];assert len(basis)==304;indices=[list(range(j,608,4))for j in range(4)];assert sorted(i for group in indices for i in group)==list(range(608));os.kill(pid,0)
 # Check command ownership before sending the reversible stop signal.
 command=Path('/proc/'+str(pid)+'/cmdline').read_bytes();assert b'4181_global_reconstruction_cached_monomials'in command
 st=time.monotonic();os.kill(pid,signal.SIGSTOP);paused=True
 try:
  # All threads must be stopped before copying mutable append files.
  for repeat in range(100):
   statuses=[p.read_text().split('State:',1)[1].splitlines()[0].strip()for p in Path('/proc/'+str(pid)+'/task').glob('*/status')]
   if statuses and all(s.startswith('T')for s in statuses):break
   time.sleep(.02)
  else:raise ValueError('not all threads stopped')
  validation=gzip.decompress((source/'validation.gz').read_bytes()).decode().splitlines();assert len(validation)==609
  dest.mkdir(parents=True);records=[]
  for group,oldindices in enumerate(indices):
   working=dest/('group'+str(group));ff=working/'ff_save';(ff/'states').mkdir(parents=True);(ff/'probes').mkdir();(ff/'tmp').mkdir()
   for file in source.iterdir():
    if file.is_file()and file.name!='validation.gz':shutil.copyfile(file,ff/file.name)
   (ff/'validation.gz').write_bytes(gzip.compress(('\n'.join([validation[0]]+[validation[i+1]for i in oldindices])+'\n').encode(),mtime=0));(working/'indices.txt').write_text('\n'.join(map(str,oldindices))+'\n')
   for new,old in enumerate(oldindices):
    target=1666+old//304;expected='target'+str(target)+'source'+str(basis[old%304]);entry={'original_index':old,'new_index':new,'group':group,'tag':expected}
    for name in ['states','probes']:
     files=list((source/name).glob(str(old)+'_*.gz'));assert len(files)==1,(name,old,len(files));file=files[0];raw=file.read_bytes();suffix=file.name.split('_',1)[1]
     if name=='states':
      text=gzip.decompress(raw).decode();assert expected in text,(old,'tag mismatch');data=raw
     else:data,info=complete_gzip_prefix(raw);entry.update(info)
     output=ff/name/(str(new)+'_'+suffix);output.write_bytes(data);entry[name+'_sha256']=hashlib.sha256(data).hexdigest();entry[name+'_bytes']=len(data)
    records.append(entry)
   print('VALIDATED_GLOBAL_PARTITION_GROUP',group,len(oldindices),time.monotonic()-st,flush=True)
  manifest={'status':'VALIDATED_FOUR_GROUP_SNAPSHOT_ORIGINAL_JOB_PAUSED'if keep_paused else'VALIDATED_FOUR_GROUP_SNAPSHOT_ORIGINAL_JOB_RESUMED','original_pid':pid,'time_UTC':datetime.datetime.now(datetime.timezone.utc).isoformat(),'source':str(source),'destination':str(dest),'groups':4,'functions_per_group':152,'records':records,'seconds':time.monotonic()-st,'controls':controls()};(dest/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n');print(manifest['status'],manifest['seconds'],flush=True)
  if not keep_paused:os.kill(pid,signal.SIGCONT);paused=False
  return manifest
 except BaseException:
  if paused:os.kill(pid,signal.SIGCONT)
  raise
if __name__=='__main__':
 parser=argparse.ArgumentParser();parser.add_argument('--control',action='store_true');parser.add_argument('--pid',type=int,default=149682);parser.add_argument('--destination',default='work/4250_global_low_memory_groups');parser.add_argument('--keep-paused',action='store_true');a=parser.parse_args()
 if a.control:print(json.dumps(controls()))
 else:snapshot(a.pid,a.destination,a.keep_paused)
