from pathlib import Path
s=Path('work/4278_two_curve_values_PDF_QA.py').read_text().replace('QBGIXC','QBGIXE').replace('range(1,4)','range(1,6)').replace("['QBGIXE1','QBGIXE2','QBGIXE3']","['QBGIXE1','QBGIXE2','QBGIXE3','QBGIXE4','QBGIXE5']").replace('4278_two_curve_values','4302_q1');Path('work/4302_q1_PDF_QA.py').write_text(s)
