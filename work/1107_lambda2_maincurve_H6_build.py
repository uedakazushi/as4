from pathlib import Path
text=Path('work/1104_lambda2_maincurves.py').read_text().replace('enumerate(curves):','enumerate(curves[:1]):').replace('hilbert(rels,K,5)','hilbert(rels,K,6)').replace('1104_lambda2_maincurves_report','1107_lambda2_maincurve_H6_report');Path('work/1107_lambda2_maincurve_H6.py').write_text(text)
