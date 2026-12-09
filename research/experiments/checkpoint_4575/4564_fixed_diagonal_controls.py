from pathlib import Path
import subprocess,time,json
out=[]
for n in [0,1,-1]:
 p=subprocess.run(['.venv/bin/python','work/4476_fixed_diagonal_linear_membership.py',str(n)],capture_output=True,text=True);print('FIXED',n,p.returncode,p.stdout,p.stderr,flush=True);assert p.returncode==0;d=json.load(open('work/4476_fixed_diagonal_'+str(n)+'_membership.json'));assert d['status']=='PASS_FIXED_DIAGONAL_LITERAL_QQ_THREE_LINEAR_NECESSITIES';out.append(d)
Path('work/4564_fixed_diagonal_controls.json').write_text(json.dumps(out,indent=2)+'\n')
