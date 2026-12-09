from pathlib import Path
import time,json,subprocess,gzip,hashlib,datetime,struct
from flint import fmpz_poly,fmpz_mpoly_ctx,fmpz_mpoly
root=Path.cwd();start=time.monotonic();pc=fmpz_mpoly_ctx.get(('k',));frames=[('6109','6108'),('6116','6116')];done={};active=None
def encode(p):return str(pc.from_dict({(i,):int(c)for i,c in enumerate(p.coeffs())if c}))
def decode(text):
 p=fmpz_mpoly(text,pc);d=p.to_dict();return fmpz_poly([int(d.get((i,),0))for i in range(max((e[0]for e in d),default=-1)+1)])
def normalize(frame):
 report=json.load(open('work/6118_frame'+frame+'_positive.json'));assert report['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'
 denoms=[];paths=[]
 for a in range(5):
  p=Path('work/6118_frame'+frame+'_positive.target'+str(a)+'.literal.json.gz');o=json.load(gzip.open(p,'rt'));D=decode(o['common_denominator']);N=list(map(decode,o['cleared_residual_source_numerators']));assert len(N)==456
  g=D
  for n in N:g=g.gcd(n)
  d=D//g;ns=[n//g for n in N];assert d*g==D and all(n*g==old for n,old in zip(ns,N))
  out={'target_key':o['target_key'],'common_denominator':encode(d),'cleared_residual_source_numerators':list(map(encode,ns)),'all495_positive_report':'work/6118_frame'+frame+'_positive.json','status':'NORMALIZED_BY_EXACT_COMMON_DIVISION_OF_NATIVE_ALL495_ROW_IDENTITIES'}
  dest=Path('work/6118_frame'+frame+'_target'+str(a)+'_normalized_witness.json.gz')
  with gzip.GzipFile(str(dest),'wb',mtime=0)as f:f.write((json.dumps(out,indent=2)+'\n').encode())
  denoms.append(d);paths.append(str(dest))
 done[frame]={'denominators':list(map(encode,denoms)),'normalized_witnesses':paths,'native_seconds':report['seconds'],'all495_rows':True}
 print('NORMALIZED_ALL_FIVE_FRAME',frame,'Ddegrees',[d.degree()for d in denoms],'seconds',time.monotonic()-start,flush=True)
while len(done)<2:
 if active is not None:
  frame,p,log=active
  if p.poll()is not None:
   log.close();assert p.returncode==0,('NATIVE_GLOBAL_FIVE_FAILED',frame,p.returncode);normalize(frame);active=None
 if active is None:
  for frame,inputid in frames:
   if frame in done:continue
   prop=Path('work/6121_frame'+frame+'_proposal.txt')
   if not prop.exists():continue
   text=prop.read_text()
   if not text.rstrip().endswith(';')or len([x for x in text.splitlines()if x.strip()])!=2280:continue
   matrix=root/('work/'+inputid+'_global_five_basis456.bin');prefix=root/('work/6118_frame'+frame+'_positive');log=open(str(prefix)+'.txt','w')
   p=subprocess.Popen([str(root/'work/6099_curve_exact_integer_rows'),str(matrix),str(root/prop),str(prefix),'2'],stdout=log,stderr=subprocess.STDOUT)
   active=(frame,p,log);print('NATIVE_ALL495_FIVE_STARTED',frame,p.pid,'seconds',time.monotonic()-start,flush=True);break
 report={'status':'WAITING_OR_VERIFYING_FIVE_TARGET_FRAME_CERTIFICATES','done':done,'active_native':active[0]if active else None,'seconds':time.monotonic()-start,'updated_utc':datetime.datetime.now(datetime.timezone.utc).isoformat()}
 Path('work/6118_native_global_five_state.json').write_text(json.dumps(report,indent=2)+'\n')
 assert time.monotonic()-start<3600,'FIVE_REPLAY_MANAGER_TIME_LIMIT'
 time.sleep(.5)
S=fmpz_poly([0,-2,-5,-2,0,2,5,2]);covers=[];all_s_units=True
for a in range(5):
 ds=[decode(done[f]['denominators'][a])for f,_ in frames];g=ds[0].gcd(ds[1]);rest=g
 while True:
  h=rest.gcd(S)
  if h.degree()<=0:break
  rest//=h
 all_s_units&=rest.degree()<=0
 covers.append({'target':a,'gcd':encode(g),'outside_S_factor':encode(rest)})
report.update(status='PASS_ALL495_FIVE_TARGET_IDENTITIES_TWO_FRAMES_SUNIT_COVER'if all_s_units else'PASS_ALL495_FIVE_TARGET_IDENTITIES_TWO_FRAMES_WITH_REMAINING_COVER_FACTORS',done=done,covers=covers,all_gcds_S_units=all_s_units,seconds=time.monotonic()-start)
Path('work/6118_native_global_five_cover.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],covers,'seconds',report['seconds'],flush=True)
