from pathlib import Path
s=Path('work/7381_GJ_seven_reconstructed_unit_row_relations.py').read_text().replace('work/7379_independent_exact_anchor_check.json','work/7404_independent_degree3_anchor_check.json').replace('work/7380_actual_seven_degree2_relations_report.json','work/7408_actual_projected269_cubic_relations_report.json').replace('7381_','7405_')
s=s.replace('_,_,row,col=min(choices)', "_,_,row,col=min(choices)\n if i==0:\n  first=[choice for choice in choices if words[choice[3]]==4144 and choice[2]==0];assert first;_,_,row,col=min(first)")
Path('work/7405_GJ_new_cubic_unit_row_relations.py').write_text(s)
