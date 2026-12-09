from pathlib import Path
import json,gzip,hashlib,shutil
kit=Path('research/experiments/checkpoint_7160_kthree_sourcekit');kit.mkdir(exist_ok=True)
files=['6300_two_parameter_double_root_original_source.py','6307_export_two_parameter_all_source_raw.py','6319_construct_three_L_residual_targets.py','6673_original_first_I_global_kernel_binding.py','6308_two_parameter_unit_prefix.cpp','6308_two_parameter_unit_prefix_pivots.txt','6309_two_parameter_unit_prefix_stage2_pivots.txt','6316_two_parameter_unit_prefix_stage3_pivots.txt','5889_double_surface_conditional_model.json','5906_conditional_six_free_model.json','6594_original_nine_flat_B_targets.json','7126_legacy33_to_original495_exact_binding.json','7153_actual_Q_and_PB_original_form_binding.json']
items=[]
for name in files:
 p=Path('work')/name;b=p.read_bytes();dest=kit/name
 if len(b)>100000 and p.suffix=='.json':
  dest=Path(str(dest)+'.gz')
  with gzip.GzipFile(str(dest),'wb',mtime=0)as f:f.write(b)
  gz=True
 else:shutil.copy2(p,dest);gz=False
 items.append({'scratch_name':name,'archive':str(dest),'gzip':gz,'uncompressed_sha256':hashlib.sha256(b).hexdigest()})
normalizers=json.load(open('work/6602_all_original_Pf_general_nine_binding.json'))['all495_original_Pf_normalizers_only_QQ_k_tau_units'];(kit/'all495_QQ_k_tau_normalizers.json').write_text(json.dumps(normalizers,indent=2)+'\n');(kit/'archive_manifest.json').write_text(json.dumps(items,indent=2)+'\n')
print('SOURCEKIT',len(items))
