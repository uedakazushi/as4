"""Fresh original source reconstruction inside a hydrated verification scratch.
No root work cache, interpolation, old wrapper or certificate write is used.
"""
from pathlib import Path
import hashlib,json,subprocess,sys,time
started=time.monotonic();work=Path('work');stages=[]
def run(command,label):
 with(work/('6674_'+label+'.txt')).open('w')as log:
  p=subprocess.run(list(map(str,command)),stdout=log,stderr=subprocess.STDOUT)
 assert p.returncode==0,(label,p.returncode)
 stages.append({'label':label,'seconds':time.monotonic()-started});print('FRESH_ORIGINAL_H_SOURCE',label,stages[-1]['seconds'],flush=True)
run([sys.executable,work/'6673_original_first_I_global_kernel_binding.py'],'uniform_global_N_full_kernel_54_constant_pivots')
run([sys.executable,work/'5894_double_surface_global_33Pf_export.py'],'original_N_C_nine_Q_P_708')
run([sys.executable,work/'5906_conditional_six_laurent_model.py'],'fixed_flat_six_frame_not_necessity')
builder=(work/'6300_two_parameter_double_root_original_source.py').read_text().replace('work/6300_two_parameter_double_root_original_source.json','work/6428_fresh_two_parameter_original_source.json');(work/'6674_rebuild_all495.py').write_text(builder)
run([sys.executable,work/'6674_rebuild_all495.py'],'all228_original_C_phases_Q15_Pf495')
text=(work/'6319_construct_three_L_residual_targets.py').read_text().split("raw=Path('work/6316_two_parameter_unit_prefix_stage3_residual.bin')")[0]
text+='\nPath("work/6428_fresh_descended_original_L.json").write_text(json.dumps({"reports":[{"descended_L_coefficients":list(map(str,row)),"original_L_descent":proof}for row,proof in zip(lines,lineproof)]},indent=2)+"\\n")\n';(work/'6674_rebuild_original_L.py').write_text(text)
run([sys.executable,work/'6674_rebuild_original_L.py'],'original_three_L_root_phase_units')
for source in ['6594_original_nine_flat_B_targets.py','6602_all_original_Pf_on_general_nine_B_source.py']:
 run([sys.executable,work/source],source[:-3])
run([sys.executable,work/'6607_original_nine_B_on_H_source.py','work/6594_original_nine_flat_B_source.bin','work/6614_original_nine_H_708_B'],'bare708_H_actual_source')
run([sys.executable,work/'6607_original_nine_B_on_H_source.py'],'all1203_H_actual_source')
original=(work/'6635_original_twelve_H_three_PL_source.py').read_text();old="base=Path('work/6622_fresh_original_nine_B_H/work')";assert old in original;original=original.replace(old,"base=Path('work')");(work/'6674_rebuild_twelve_H.py').write_text(original)
run([sys.executable,work/'6674_rebuild_twelve_H.py'],'original_twelve_H_PL_source_no_L_assumption')
# Every coefficient content divided in the old33 Pf sources is an actual
# k/tau monomial, not an unrecorded coefficient-curve assumption.
from flint import fmpq_mpoly_ctx,fmpq_mpoly
ctx=fmpq_mpoly_ctx.get(('k','tau'));contents=[]
for name,key in [('5889_double_surface_conditional_model.json','parameter_contents'),('5894_double_surface_conditional_source_report.json','extra_parameter_contents')]:
 for text in json.load(open(work/name))[key]:
  p=fmpq_mpoly(text,ctx);assert len(p)==1 and p,(name,text);contents.append({'source':name,'content':text})
binding=json.load(open(work/'6602_all_original_Pf_general_nine_binding.json'));assert binding['original_L_pivot_determinant']=='32*k^3'
paths=['6594_original_nine_flat_B_source.bin','6602_original_nine_all495_Pf_flat_B_source.bin','6614_original_nine_H_708_B_source.bin','6607_original_nine_H_allPf_B_source.bin','6635_original_twelve_H_PL_source.bin']
hashes={}
for name in paths:
 with(work/name).open('rb')as f:hashes[name]=hashlib.file_digest(f,'sha256').hexdigest()
r={'status':'PASS_FRESH_ORIGINAL_GLOBAL_KERNEL_N_C228_Q15_PF495_L_PHASES_NINE_B_AND_BOTH_H_SOURCES','source_hashes':hashes,'all_old_nine_Q_P_and_Pf_removed_contents_are_k_tau_units':contents,'original_L_pivot_determinant':'32*k^3','global_original_kernel':json.load(open(work/'6673_original_first_I_global_kernel_binding.json')),'stages':stages,'seconds':time.monotonic()-started}
(work/'6674_fresh_original_H_source_binding.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'],flush=True)
