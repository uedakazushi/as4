from pathlib import Path
import json,subprocess
P=json.load(open('work/7438_full_actual_nonunit_domain_projection_inverse_binding.json'));words=list(map(int,Path('work/7445_current261_word_rows.txt').read_text().split()[1:]));assert len(words)==261
manifest='work/7595_source260_full_physical261_manifest.txt';Path(manifest).write_text('1\n260 261\n'+' '.join(map(str,words))+'\n');target='/tmp/as4-research/7595_actual_source260_full_physical261.bin.gz';assert not Path(target).exists()
with open('work/7595_extract_source260_full_physical261.txt','w')as f:subprocess.run(['work/7445_strict_extract_selected_actual_source_cells',P['child'],manifest,target,P['child_raw_sha256'],'work/7595_source260_full_physical261_binding.json'],stdout=f,stderr=subprocess.STDOUT,check=True)
