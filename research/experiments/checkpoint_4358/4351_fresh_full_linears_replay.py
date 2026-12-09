from pathlib import Path
import json,sys,subprocess
sys.path.insert(0,'code')
from curve_exact_univariate_M4 import export_curve_M4
from flint import fmpq_mpoly_ctx,fmpq
root=Path.cwd();inp=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_q_minus25_complete.json'));AA=json.load(open('work/4344_constructed_annihilator_linears.json'))['records'][-1];ctx=fmpq_mpoly_ctx.get(('qq',)+tuple('u'+str(j)for j in range(9)));q,*u=ctx.gens();LL=[]
for vector in AA['vectors']:
 linear=ctx.constant(0)
 for pos,j in enumerate(AA['even_U_indices']):
  for e in range(2):linear+=fmpq(vector[2*pos+e])*q**e*u[j]
 LL.append([[list(m),str(c)]for m,c in linear.to_dict().items()])
meta=export_curve_M4(root,inp,root/'work/4351_full_fresh.bin',False,LL);assert meta['binary_sha256']==json.load(open('work/4348_full_QQ_linear_M4.json'))['binary_sha256'];rows=[]
for name in ['work/4349_full_QQ_linears_pivots.txt','work/4350_full_QQ_linears_continued_pivots.txt']:
 ls=Path(name).read_text().splitlines();_,n=map(int,ls[0].split());assert len(ls)==n+1;rows.extend([tuple(map(int,l.split()))for l in ls[1:]])
assert len(rows)==455 and len({a for a,b in rows})==455 and len({b for a,b in rows})==455;Path('work/4351_full455_pivots.txt').write_text('0 455\n'+''.join(str(a)+' '+str(b)+'\n'for a,b in rows));Path('work/4351_full_fresh_metadata.json').write_text(json.dumps(meta,indent=2)+'\n');Path('work/4351_linear_target_coefficients.json').write_text(json.dumps(LL,indent=2,default=int)+'\n')
p=subprocess.run(['work/4340_univariate_QQ_sparse','work/4351_full_fresh.bin','work/4351_full_fresh_replay','150','work/4351_full455_pivots.txt'],stdout=Path('work/4351_full_fresh_replay.txt').open('w'),stderr=subprocess.STDOUT);assert p.returncode==0;d=json.load(open('work/4351_full_fresh_replay_report.json'));assert d['exact_QQ_pivots']==455 and d['target_rows']==[0,0]and'ALL_TARGETS_ZERO'in d['status'];print('PASS_FRESH_ALL455_QQ_REPLAY_TWO_ORIGINAL_NECESSARY_LINEARS',d['seconds'],flush=True)
