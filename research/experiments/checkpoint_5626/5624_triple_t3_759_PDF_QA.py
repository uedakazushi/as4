from pathlib import Path
s=Path('work/5569_K_deformation_Gaussian_756_PDF_QA.py').read_text().replace("'QBKIC'+str(i)for i in range(1,9)","'QBTX'+str(i)for i in range(1,7)").replace("['Gaussian交差係数','Gaussian体を固定']","['千三百六十五行','固定した非零交差係数']").replace('5569_K_deformation_Gaussian_756','5624_triple_t3_759')
exec(s)
