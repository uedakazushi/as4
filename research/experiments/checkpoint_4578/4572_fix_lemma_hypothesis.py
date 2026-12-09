from pathlib import Path
import subprocess,json
assert Path('work/4560_all_PDFs.txt').read_text().count('BUILT:')==3
p=Path('research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_DISCRIMINANT_ALL_CLOSED_AS_EXCLUSION.tex');s=p.read_text();old='A=R[W_0,\\ldots,W_{n-1}]/I$ とする。生成式の次数には有限上界があるとする。';new='A=R[W_0,\\ldots,W_{n-1}]/I$ とする。$I$ は二次以上の斉次式で生成され、生成式の次数には有限上界があるとする。';assert s.count(old)==1;p.write_text(s.replace(old,new))
subprocess.run(['.venv/bin/python','work/4557_prepare_allclosed_exclusion_input.py'],check=True)
print('LEMMA_INITIAL_FREE_PIECE_HYPOTHESIS_EXPLICIT_ALL_ACTUAL_SOURCES_DEGREES_TWO_AND_FOUR')
