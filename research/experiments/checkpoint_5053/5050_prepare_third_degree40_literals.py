from pathlib import Path
import json,gzip
inv=json.load(open('work/5045_third_exception_support_inventory.json'));rank=json.load(open('work/5043_third_exact_selected_minor_norms.json'));cover=json.load(open('work/5047_third_finite_residue_rank_covers.json'))
assert cover['status']=='PASS_ALL_EIGHT_EXTRA_FACTORS_FULL32_POSITIVE_UNIT_RANK_COVERS'
d={'degree40_factors':inv['groups']['geometry'],'selected_norms':{label:row for label,row in rank['witnesses'].items()if not label.startswith(('pair_','fixed_left_kernel'))},'extra_covers':cover['factors']}
p=Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_degree40_open_literals.json.gz')
with gzip.GzipFile(str(p),'wb',mtime=0)as f:f.write((json.dumps(d,indent=2)+'\n').encode())
print(p,p.stat().st_size)
