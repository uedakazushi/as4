from pathlib import Path
import json,struct
# Exact QQ positive and negative control uses the same generic Laurent units.
f=Path('work/4165_laurent_control.bin').open('rb');rd=lambda:struct.unpack('<I',f.read(4))[0];magic,p,ns,nt=[rd()for _ in range(4)];out=Path('work/4172_QQ_laurent_control.bin').open('wb');out.write(struct.pack('<IIII',0x4153344A,0,ns,nt))
for j in range(ns+nt):
 key,n=struct.unpack('<II',f.read(8));out.write(struct.pack('<II',key,n))
 for k in range(n):
  r,nn=struct.unpack('<QI',f.read(12));out.write(struct.pack('<QI',r,nn))
  for a in range(nn):
   ex,co=struct.unpack('<II',f.read(8));out.write(struct.pack('<Iq',ex,co))
out.close();assert not f.read()
r=json.load(open('work/4171_two_L_upper_and_fatpoint_probe.json'));r['status']='PROPOSED_ONE_TARGET_EXHAUSTION_SHORTCUT_REJECTED';r['rejection_reasons']=['TwoL M4 quotient dimension is50, proposed knownpieces total25, so length saturation does not close.','Chosen boundary has rank489<495, so the degree4 empty-boundary minor required by that argument is absent.','Purev2 proposedrank2point actually hasrank6 inthisGFsample; firstorder Pzero fatpoint assumption is invalid.'];r['no_new_mathematical_claim_adopted']=True;Path('work/4172_one_target_shortcut_rejected.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'])
