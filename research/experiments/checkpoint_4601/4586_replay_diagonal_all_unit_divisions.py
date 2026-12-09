from pathlib import Path
import subprocess,json,time
st=time.monotonic();out=[];base=Path('work/4582_diagonal_commutative_vectors')
for degree in [2,3,4]:
 transcript=[]
 for f in sorted(base.glob('d'+str(degree)+'_run*_pivots.txt')):
  lines=f.read_text().splitlines();transcript.extend(lines[1:])
 path=Path('work/4586_d'+str(degree)+'_all_pivots.txt');path.write_text('0 '+str(len(transcript))+'\n'+'\n'.join(transcript)+'\n');prefix='work/4586_d'+str(degree)+'_replay'
 with open(prefix+'.txt','w')as f:r=subprocess.run(['work/4540_native_localization_logger',str(base/('d'+str(degree)+'_input.bin')),prefix,'300',str(path)],stdout=f,stderr=subprocess.STDOUT)
 assert r.returncode==0;r=json.load(open(prefix+'_report.json'));assert r['exact_QQ_pivots']==len(transcript);assert r['status']=='REPLAY_PREFIX_COMPLETE_NOT_NECESSITY';out.append({'degree':degree,'rank':len(transcript),'report':r});print('COMPLETE_ORIGINAL_DIAGONAL_UNIT_LOG',degree,len(transcript),time.monotonic()-st,flush=True)
Path('work/4586_complete_unit_log_report.json').write_text(json.dumps(out,indent=2)+'\n')
