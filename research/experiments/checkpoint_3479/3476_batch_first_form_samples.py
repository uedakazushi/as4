from pathlib import Path
import multiprocessing as mp,sys,json,gzip,time,contextlib,io,gc,traceback,hashlib
def init(prime,order,outdir):
 global PRIME,ORDER,OUT,SCRIPT
 PRIME=prime;ORDER=order;OUT=Path(outdir);SCRIPT=compile(Path('work/3475_canonical_Newton_sampler.py').read_text(),'canonical_Newton_sampler','exec')
def work(task):
 index,point=task;alpha,beta=point;st=time.monotonic();capture=io.StringIO();ns={'__name__':'__main__'}
 try:
  sys.argv=['canonical_Newton_sampler',str(PRIME),str(ORDER),str(alpha),str(beta)]
  with contextlib.redirect_stdout(capture):exec(SCRIPT,ns)
  src=Path('work/3475_canonical_Newton_'+str(PRIME)+'_'+str(ORDER)+'_'+str(alpha)+'_'+str(beta)+'.json.gz');target=OUT/('sample_'+str(index).zfill(4)+'.json.gz');src.replace(target);report=json.loads(gzip.decompress(target.read_bytes()));assert report['pade_invalid_count']==0 and report['common_denominator_degree']==42 and report['max_common_numerator_degree']<=48;result={'index':index,'status':'PASS_GF_SERIES_AND_RATIONAL_FITS_ONLY','alpha':alpha,'beta':beta,'den_degree':report['common_denominator_degree'],'num_degree':report['max_common_numerator_degree'],'sha256':hashlib.sha256(target.read_bytes()).hexdigest(),'seconds':time.monotonic()-st}
 except Exception:result={'index':index,'status':'FAILED_SAMPLE_NO_CONCLUSION','alpha':alpha,'beta':beta,'error':traceback.format_exc()[-1600:],'log_tail':capture.getvalue()[-1000:],'seconds':time.monotonic()-st}
 del ns;gc.collect();return result
if __name__=='__main__':
 st=time.monotonic();prime=int(sys.argv[1]);workers=int(sys.argv[2])if len(sys.argv)>2 else 2;out=Path('work/3476_samples_'+str(prime));out.mkdir(exist_ok=True);manifest=json.loads(Path('work/3476_first_form_sampling_manifest.json').read_text());results=[];tasks=[]
 for i,pair in enumerate(manifest['points']):
  path=out/('sample_'+str(i).zfill(4)+'.json.gz')
  if path.exists():
   d=json.loads(gzip.decompress(path.read_bytes()));assert d['alpha']==pair[0]and d['beta']==pair[1]and d['prime']==prime;results.append({'index':i,'status':'PASS_GF_SERIES_AND_RATIONAL_FITS_ONLY','cached':True})
  else:tasks.append((i,pair))
 with mp.Pool(workers,initializer=init,initargs=(prime,128,str(out)))as pool:
  for r in pool.imap_unordered(work,tasks):
   results.append(r)
   if len(results)%10==0 or r['status'].startswith('FAILED'):print('GF_SAMPLES',prime,len(results),'of',len(manifest['points']),'fail',sum(x['status'].startswith('FAILED')for x in results),'seconds',time.monotonic()-st,flush=True);(out/'progress.json').write_text(json.dumps({'status':'GF_SAMPLING_ONLY_NOT_QQ_OR_AS_PROOF','prime':prime,'results':results,'seconds':time.monotonic()-st},indent=2)+'\n')
 report={'status':'ALL_GF_SAMPLES_COLLECTED_NOT_QQ_OR_AS_PROOF','prime':prime,'results':results,'failures':sum(x['status'].startswith('FAILED')for x in results),'sample_count':len(results),'seconds':time.monotonic()-st};(out/'summary.json').write_text(json.dumps(report,indent=2)+'\n');print('SAMPLING_DONE',prime,len(results),report['failures'],time.monotonic()-st,flush=True)
