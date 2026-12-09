"""Rebuild original N/C/Q/P and the nine-space PB/H source in isolation.
No root work cache is used as a source. Seed hashes are compared only after
independent reconstruction, and no old certificate wrapper is invoked.
"""
from pathlib import Path
import gzip,hashlib,json,subprocess,sys,time
started=time.monotonic();root=Path.cwd();base=root/'work/6622_fresh_original_nine_B_H';assert not base.exists();base.mkdir();work=base/'work';work.mkdir()
for name in ['code','research_inputs','certificates','research']:(base/name).symlink_to(root/name,target_is_directory=True)
parents=['research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_conditional_marker_exclusion.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_ktwo_closed_three_linear_necessity.json'];hydrated={}
for parent in parents:
    inp=json.load(open(root/parent))
    for item in inp['archive_sources']:
        raw=(root/item['archive']).read_bytes();data=gzip.decompress(raw)if item['gzip']else raw;assert hashlib.sha256(data).hexdigest()==item['uncompressed_sha256'];path=work/item['scratch_name']
        if path.exists():assert path.read_bytes()==data
        else:path.write_bytes(data)
        hydrated[item['scratch_name']]=item['uncompressed_sha256']
stages=[]
def run(command,label):
    with(work/(label+'.txt')).open('w')as log:p=subprocess.run(list(map(str,command)),cwd=base,stdout=log,stderr=subprocess.STDOUT)
    assert p.returncode==0,(label,p.returncode,str(base));stages.append({'label':label,'seconds':time.monotonic()-started});print('FRESH_ORIGINAL_B_H_STAGE',label,stages[-1]['seconds'],flush=True)
run([sys.executable,work/'5894_double_surface_global_33Pf_export.py'],'fresh_global_N_C_original_nine_Q_P_708_sources')
run([sys.executable,work/'5906_conditional_six_laurent_model.py'],'fresh_fixed_flat_six_frame_not_its_necessity')
# Reconstruct full two-parameter original congruence and all 495 Pfaffians.
builder=(work/'6300_two_parameter_double_root_original_source.py').read_text().replace('work/6300_two_parameter_double_root_original_source.json','work/6428_fresh_two_parameter_original_source.json');(work/'6622_rebuild_original_source.py').write_text(builder)
run([sys.executable,work/'6622_rebuild_original_source.py'],'fresh_all228_original_C_Q15_Pf495')
ns={};text=(work/'6319_construct_three_L_residual_targets.py').read_text().split("raw=Path('work/6316_two_parameter_unit_prefix_stage3_residual.bin')")[0]
# Execute this prefix in a subprocess to keep all relative input paths local.
text+='\nPath("work/6428_fresh_descended_original_L.json").write_text(json.dumps({"reports":[{"descended_L_coefficients":list(map(str,row)),"original_L_descent":proof}for row,proof in zip(lines,lineproof)]},indent=2)+"\\n")\n';(work/'6622_rebuild_original_L.py').write_text(text)
run([sys.executable,work/'6622_rebuild_original_L.py'],'fresh_all_original_L_root_phases')
for name in ['6594_original_nine_flat_B_targets.py','6602_all_original_Pf_on_general_nine_B_source.py','6607_original_nine_B_on_H_source.py']:(work/name).write_bytes((root/'work'/name).read_bytes())
run([sys.executable,work/'6594_original_nine_flat_B_targets.py'],'fresh_global_B_rows_and_actual_original_PB_targets')
run([sys.executable,work/'6602_all_original_Pf_on_general_nine_B_source.py'],'fresh_all_closed_nine_embedding_unit_binding_and_all495_original_Pf')
run([sys.executable,work/'6607_original_nine_B_on_H_source.py','work/6594_original_nine_flat_B_source.bin','work/6614_original_nine_H_708_B'],'fresh_actual_H_708_PB_source')
matches={}
for name in ['6594_original_nine_flat_B_source.bin','6602_original_nine_all495_Pf_flat_B_source.bin','6614_original_nine_H_708_B_source.bin']:
    def sha(path):
        with path.open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
    fresh=sha(work/name);assert fresh==sha(root/'work'/name),('FRESH_ORIGINAL_B_H_INPUT_MISMATCH',name);matches[name]=fresh
q=json.load(open(work/'6602_all_original_Pf_general_nine_binding.json'));assert q['original_L_pivot_determinant']=='32*k^3'
old=json.load(open(root/'work/6428_fresh_two_parameter_original_source.json'));new=json.load(open(work/'6428_fresh_two_parameter_original_source.json'));old.pop('seconds');new.pop('seconds');assert old==new
r={'status':'PASS_ISOLATED_FRESH_ORIGINAL_ALL228_C_Q15_PF495_L_PHASES_NINE_B_AND_H_SOURCE_BINDING_NOT_B_NECESSITY','hydrated_source_hashes':hydrated,'all_original_B_H_binary_matches':matches,'original_L_pivot_determinant':'32*k^3','all_original_Q_and_P_nine_unit_bindings':q,'stages':stages,'seconds':time.monotonic()-started,'scope':'Source binding only. Characteristic-zero PB membership, known-unit prefix replay and closed denominator cover remain separate.'};Path('work/6622_fresh_original_nine_B_H_binding.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'],flush=True)
