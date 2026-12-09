from pathlib import Path
import time,json,subprocess
from flint import fmpz_poly
start=time.monotonic();proposal=Path('work/6134_common_five_proposal.txt')
while True:
 if proposal.exists()and len(proposal.read_text().splitlines())==2280:break
 assert time.monotonic()-start<1800,'THIRD_FRAME_PROPOSAL_WAIT_LIMIT'
 time.sleep(.5)
with Path('work/6118_frame6134_positive.txt').open('w')as log:
 p=subprocess.run(['work/6099_curve_exact_integer_rows','work/6134_common_five_basis456.bin',str(proposal),'work/6118_frame6134_positive','4'],stdout=log,stderr=subprocess.STDOUT)
assert p.returncode==0,'THIRD_FRAME_ALL495_IDENTITY_FAILED'
text=Path('work/6118_native_global_five_replay_manager.py').read_text();ns={'__name__':'third_frame_normalizer'};exec(compile(text.split('while len(done)<2:')[0],'6118_native_normalization_prefix','exec'),ns);ns['normalize']('6134')
previous=json.load(open('work/6118_native_global_five_cover.json'));done=previous['done'];done.update(ns['done']);decode=ns['decode'];encode=ns['encode'];S=fmpz_poly([0,-2,-5,-2,0,2,5,2]);covers=[];allunits=True
for a in range(5):
 ds=[decode(done[f]['denominators'][a])for f in ['6109','6116','6134']];g=ds[0].gcd(ds[1]).gcd(ds[2]);remaining=g
 while True:
  h=remaining.gcd(S)
  if h.degree()<=0:break
  remaining//=h
 allunits&=remaining.degree()<=0;covers.append({'target':a,'gcd':encode(g),'outside_S_factor':encode(remaining)})
report={'status':'PASS_NATIVE_ALL495_FIVE_TARGET_THREE_FRAME_SUNIT_COVER'if allunits else'PASS_NATIVE_ALL495_THREE_FRAMES_REMAINING_FACTORS','done':done,'covers':covers,'all_gcds_S_units':allunits,'seconds':time.monotonic()-start,'scope':'AllclosedSunit fivePlinearnecessities onlyifallgcdsSunit; originalsourcebinding/closedconstructionL/coordinatekernel/pullback/planeproof mustbecombined forASabsence. Permanentfreshverifierpending.'}
Path('work/6135_three_frame_five_membership_cover.json').write_text(json.dumps(report,indent=2)+'\n')
print(report['status'],'gcds',[r['gcd']for r in covers],'seconds',report['seconds'],flush=True)
