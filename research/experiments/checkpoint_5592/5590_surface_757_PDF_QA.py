from pathlib import Path
s=Path('work/5569_K_deformation_Gaussian_756_PDF_QA.py').read_text().replace("'QBKIC'+str(i)for i in range(1,9)","'QBKALL'+str(i)for i in range(1,10)").replace("['Gaussian交差係数','Gaussian体を固定']","['千六十六点','二十三代表','二パラメータ曲面全体']").replace('5569_K_deformation_Gaussian_756','5590_K_deformation_surface_757')
exec(s)
