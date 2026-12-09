from pathlib import Path
import subprocess,sys,json,time
st=time.monotonic();k=sys.argv[1];prefix=sys.argv[2];stages=[]
def run(command,label):
 with open(prefix+'_'+label+'.txt','w')as log:r=subprocess.run(list(map(str,command)),stdout=log,stderr=subprocess.STDOUT)
 assert r.returncode==0,('FIXED_FIBRE_STAGE_FAILED',label,prefix+'_'+label+'.txt')
 stages.append({'stage':label,'elapsed':time.monotonic()-st});print('FIXED_FIBRE_STAGE',k,label,time.monotonic()-st,flush=True)
def script(name,args,label):run([sys.executable,'work/'+name,*args],label)
script('6183_fixed_k_tau_congruence_source.py',[k,'2',prefix+'_source'],'source')
script('6148_axis_constant_combined_module.py',[prefix+'_source.json',prefix+'_matrix'],'matrix')
run(['work/6149_constant_matrix_reconstruct',prefix+'_matrix.bin',prefix+'_proposals.txt',prefix+'_reconstruction.json','64'],'reconstruction')
run(['work/6099_curve_exact_integer_rows',prefix+'_matrix.bin',prefix+'_proposals.txt',prefix+'_positive','4'],'positive')
script('6156_axis_actual_unselected_row_negative.py',[prefix+'_matrix.bin',prefix+'_proposals.txt',prefix+'_positive',prefix+'_negative'],'negative_control')
script('6210_tau2_initial_nine_model.py',[prefix+'_source.json',prefix+'_matrix.json',prefix+'_positive',prefix+'_nine'],'nine')
script('6211_tau2_fixed_small_linear_reduction.py',[prefix+'_nine.json',prefix+'_small'],'small')
assert json.load(open(prefix+'_small.json'))['final_coordinate_count']==5,'FINAL_KERNEL_NOT_FIVE'
script('6258_tau2_fixed_plane_line_global_root_cover.py',[prefix+'_small.json',k,prefix+'_cover'],'cover')
out={'status':'PASS_RATIONAL_FIXED_TAU2_ORIGINAL_CHART_NONAS_BY_PLANE_AND_TWO_GLOBAL_FAMILIES','k':k,'tau':'2','stages':stages,'seconds':time.monotonic()-st};Path(prefix+'_pipeline.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],k,out['seconds'],flush=True)
