from pathlib import Path
import shutil
root=Path.cwd();slug='scalar_quarter_two_point_balanced_nondeg_form_I_unconditional_generic_exhaustion'
for src,dst in [('work/4688_global_integer_row_verifier.cpp','code/global_first_I_exact_integer_rows.cpp'),('work/4696_fresh_global_prefix_selected.cpp','code/global_first_I_fresh_monomial_prefix.cpp'),('work/4232_low_memory_reconstruction.cpp','code/global_first_I_reconstruct_witness.cpp')]:shutil.copy2(src,dst)
for src,suffix in [('work/4687_fresh_global_source_descent.literal.json.gz','descent_literal.json.gz'),('work/4696_global_selection.txt','selection.txt'),('work/4186_all828_pivots.txt','pivots.txt')]:shutil.copy2(src,'research_inputs/'+slug+'_'+suffix)
p=Path('work/4697_fresh_original_global_export.py').read_text().replace("Path('work/4687_fresh_global_source_descent.literal.json.gz')","Path('research_inputs/"+slug+"_descent_literal.json.gz')");p=p.replace("Path('work/4697_fresh_original_export_report.json')","path.with_suffix('.source_report.json')");Path('code/global_first_I_fresh_source_export.py').write_text(p)
p=Path('work/4692_integer_rational_content_controls.py').read_text().replace('from pathlib import Path','from pathlib import Path\nimport sys\nbinary=sys.argv[1] if len(sys.argv)>1 else \'work/global_first_I_exact_integer_rows\'\nbase=Path(sys.argv[2]) if len(sys.argv)>2 else Path(\'work/global_first_I_controls\')\nbase.mkdir(parents=True,exist_ok=True)')
p=p.replace("'work/4688_global_integer_row_verifier'","binary")
# Every control product remains inside the requested scratch directory.
p=p.replace("'work/4692_", "str(base/'control_")
# Preserve the proven toy implementation verbatim except paths through a small resolver.
p=Path('work/4692_integer_rational_content_controls.py').read_text().replace('from pathlib import Path','from pathlib import Path\nimport sys\nbinary=sys.argv[1]\nbase=Path(sys.argv[2]);base.mkdir(parents=True,exist_ok=True)\ndef path(name):return str(base/name)')
p=p.replace("'work/4688_global_integer_row_verifier'","binary")
for word in ['positive.bin','negative.bin','proposals.txt','integer_rational_content_controls.json']:
 p=p.replace("'work/4692_"+word+"'","path('"+word+"')")
p=p.replace("'work/4692_'+kind+'.bin'","path(kind+'.bin')").replace("'work/4692_proposals.txt'","path('proposals.txt')").replace("'work/4692_'+kind","path(kind)").replace("Path('work/4692_positive.target'+str(target)+'.literal.json.gz')","Path(path('positive.target'+str(target)+'.literal.json.gz'))")
Path('code/global_first_I_integer_controls.py').write_text(p)
print('PERMANENT_GLOBAL_TOOLS_PREPARED')
