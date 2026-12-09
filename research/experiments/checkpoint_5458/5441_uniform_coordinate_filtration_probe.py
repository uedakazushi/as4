from pathlib import Path
p=Path('work/5435_universal_rational_surface_filtration_run.py').read_text()
needle='from first_I_resonant_fzero_uniform_Koszul import null'
p=p.replace(needle,"exec('B2=['+Path('work/5440_uniform_apolar_coordinates_probe.py').read_text().split('B2=[',1)[1])\nQdata={'representatives':{deg:[{word:Q(co)for word,co in row.items()}for row in rows]for deg,rows in coordinate_data['representatives'].items()},'coordinates':{deg:[[Q(co)for co in row]for row in rows]for deg,rows in coordinate_data['coordinates'].items()}}\n"+needle)
p=p.replace("table,int(ref['full']))","table,int(ref['full']),coordinate_data=Qdata)")
p=p.replace('5435_universal_rational_surface_filtration.json.gz','5441_uniform_coordinate_filtration.json.gz')
Path('work/5441_uniform_coordinate_filtration_run.py').write_text(p)
