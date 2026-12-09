from pathlib import Path
for source,num in [('work/5200_Sunit_AD_linearized_all_even_module.py',5205),('work/5203_Sunit_Donly_linearized_even_module.py',5206)]:
 s=Path(source).read_text();old='PP=S.Poly';s=s.replace(old,"Gamma=8*x**3-x*x*y*y-70*x*y+8*y**3+343\nfor k in range(7):\n even.append([Gamma if j==k else S.Integer(0)for j in range(7)]);indices.append(['Gamma',k])\n"+old).replace('5200_',str(num)+'_').replace('5203_',str(num)+'_');Path('work/'+str(num)+'_Sunit_Gamma_linearized_even_module.py').write_text(s)
