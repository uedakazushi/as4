from pathlib import Path
s=Path('work/3550_add_proved_quadrics_to_source.py').read_text()
s=s.replace("'work/3550_quadratically_augmented_degree5.bin'","'work/3556_six_quadrics_augmented_degree5.bin'")
s=s.replace("D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_four_necessary_quadrics.json'));indices=D['independent_record_indices']","D=json.load(open('work/3555_reflected_quadric_report.json'));quadric_strings=D['original']+D['reflected'];indices=D['independent_indices']")
s=s.replace("D['records'][record]['quadric']","quadric_strings[record]")
s=s.replace("'work/3550_augmented_source_report.json'","'work/3556_augmented_source_report.json'").replace('FOUR_PROVED','SIX_PROVED').replace('known_quadric','six_known_quadric')
exec(compile(s,'sixquadricexport','exec'))
