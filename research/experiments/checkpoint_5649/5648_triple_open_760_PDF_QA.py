from pathlib import Path
s=Path('work/5569_K_deformation_Gaussian_756_PDF_QA.py').read_text().replace("'QBKIC'+str(i)for i in range(1,9)","'QBTO'+str(i)for i in range(1,5)").replace("['Gaussian交差係数','Gaussian体を固定']","['次数七十五の平方自由','千三百六十五行・六標的']").replace('5569_K_deformation_Gaussian_756','5648_triple_open_760')
exec(s)
