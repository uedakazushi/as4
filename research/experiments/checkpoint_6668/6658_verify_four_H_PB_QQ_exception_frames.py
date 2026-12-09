from pathlib import Path
import json,subprocess,sys,time
started=time.monotonic();records=[]
for label in ['minus_two','minus_half','seven','minus_43_over_five']:
 prefix='work/6658_H_PB_'+label;matrix=prefix+'_actual_frame.bin'
 stages=[([sys.executable,'work/6650_constant_H_PL_finite_frame.py','work/6657_H_PB_'+label+'_source.bin',matrix],'frame'),([sys.executable,'work/6659_constant_actual_frame_rational_proposal.py',matrix,prefix+'_QQ_proposal'],'QQ_minor_proposal'),(['work/6099_curve_exact_integer_rows',matrix,prefix+'_QQ_proposal.txt',prefix+'_integer_rows','4'],'all_row_integer')]
 for command,stage in stages:
  with open(prefix+'_'+stage+'.txt','w')as f:p=subprocess.run(command,stdout=f,stderr=subprocess.STDOUT)
  assert p.returncode==0,(label,stage,p.returncode)
 r=json.load(open(prefix+'_integer_rows.json'));assert r['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS';records.append({'label':label,'integer_report':r,'matrix':matrix,'proposal':prefix+'_QQ_proposal.txt'})
 print('PASS_H_PB_ACTUAL_RATIONAL_EXCEPTION_ALL_ROWS',label,r['source_functions_per_target'],r['all_rows_checked'],time.monotonic()-started,flush=True)
Path('work/6658_H_PB_four_QQ_exception_integer_frames.json').write_text(json.dumps({'status':'PASS_FOUR_SPECIALIZED_ACTUAL_H_PB_RESIDUAL_INTEGER_FRAMES','records':records,'seconds':time.monotonic()-started,'scope':'Residuals only; original L assumed; source/prefix binding and closed-domain assembly separate.'},indent=2)+'\n')
