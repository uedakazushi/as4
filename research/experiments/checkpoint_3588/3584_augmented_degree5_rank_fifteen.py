from pathlib import Path
s=Path('work/3547_first_form_degree5_rank_after_necessary_quadrics.py').read_text();a=s.index('R=[]');b=s.index('\nmonoms=[]',a)
s=s[:a]+"R=[]\npool=json.load(open('work/3583_reflected_fourteen_pool.json'))\nfor q in pool['selected_quadrics']:R.append(nmod_mpoly(q,full).compose(*sub))"+s[b:]
s=s.replace("'work/3547_augmented_degree5_rank_report.json'","'work/3584_augmented_degree5_rank_report.json'").replace('FOUR_EXACT','FIFTEEN_EXACT');exec(compile(s,'rank15','exec'))
