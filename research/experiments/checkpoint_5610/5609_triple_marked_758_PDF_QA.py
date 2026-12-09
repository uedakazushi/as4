from pathlib import Path
s=Path('work/5569_K_deformation_Gaussian_756_PDF_QA.py').read_text().replace("'QBKIC'+str(i)for i in range(1,9)","'QBTM'+str(i)for i in range(1,5)").replace("['Gaussian交差係数','Gaussian体を固定']","['三重となる','標識表示を元のPfaffian']").replace('5569_K_deformation_Gaussian_756','5609_triple_marked_758')
exec(s)
