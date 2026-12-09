from pathlib import Path
import subprocess,json,time
start=time.monotonic();stages=[]
def run(args,name):
 with Path('work/6158_'+name+'.txt').open('w')as log:p=subprocess.run(args,stdout=log,stderr=subprocess.STDOUT)
 assert p.returncode==0,('YZERO_STAGE_FAILED',name,p.returncode);stages.append({'stage':name,'elapsed':time.monotonic()-start});print('YZERO_PASS',name,time.monotonic()-start,flush=True)
py='.venv/bin/python';run([py,'work/6146_axis_rational_congruence_source.py','-1/2','yzero','work/6157_axis_yzero_rational_source'],'freshsource')
run(['work/6149_constant_matrix_reconstruct','work/6157_axis_yzero_combined_matrix.bin','work/6158_yzero_proposal.txt','work/6158_yzero_proposal.json','128'],'constant_proposal')
run(['work/6099_curve_exact_integer_rows','work/6157_axis_yzero_combined_matrix.bin','work/6158_yzero_proposal.txt','work/6158_yzero_positive','4'],'all1360_positive')
run([py,'work/6156_axis_actual_unselected_row_negative.py','work/6157_axis_yzero_combined_matrix.bin','work/6158_yzero_proposal.txt','work/6158_yzero_positive','work/6158_yzero_negative'],'actual_negative')
run([py,'work/6154_axis_seven_linear_five_model.py','work/6157_axis_yzero_rational_source.json','work/6157_axis_yzero_combined_matrix.json','work/6158_yzero_positive','work/6158_yzero_five_model'],'five_model')
run([py,'work/6155_axis_small_linear_reduction.py','work/6158_yzero_five_model.json','work/6158_yzero_small_reduction'],'small_reduction')
final=json.load(open('work/6158_yzero_small_reduction.json'));assert final['status']=='PASS_NATIVE_AXIS_ALL_ORIGINAL_CANDIDATES_FORCED_IN_PARENT_NON_AS_PLANE'
report={'status':'PASS_NATIVE_YZERO_CLOSED_FIBRE_ORIGINAL_PUNIT_RANK6_CANDIDATES_NON_AS_DERIVATION_ONLY_PERMANENT_PENDING','k':'-1/2','tau':'-1/2','stages':stages,'seconds':time.monotonic()-start};Path('work/6158_yzero_replay.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
