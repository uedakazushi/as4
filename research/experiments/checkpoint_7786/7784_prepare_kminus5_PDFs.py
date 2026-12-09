from pathlib import Path
old='research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_DOUBLE_CUBIC_KFIVE_ALL_CLOSED_AS_EXCLUSION';new=old.replace('KFIVE','KMINUS5');s=Path(old+'.tex').read_text().replace('\\kappa=5,1/5','\\kappa=-5,-1/5').replace('\\{5,1/5\\}','\\{-5,-1/5\\}').replace('double-kfive','double-kminus5').replace('QBDK5','QBDKM5').replace('$\\kappa-5$ と $5\\kappa-1$','$\\kappa+5$ と $5\\kappa+1$').replace('$\\kappa=5$','$\\kappa=-5$').replace('$\\kappa=1/5$','$\\kappa=-1/5$').replace('2307、2306、2301','2530、2530、2519').replace('定数4000','定数$-4000$').replace('$5w_i$','$-5w_i$').replace('903、904、902','742、747、743').replace('11393952','11111710').replace('$(60,60,120)$','$(-60,-60,-120)$').replace('$5v_i$','$-5v_i$')
s=s.replace('三条件 $L=0$、追加三条件 $B=0$、固定六表示への包含は仮定しない。','三条件 $L=0$、追加三条件 $B=0$、固定六表示への包含は仮定しない。\n$\\kappa+5,5\\kappa+1$ を割らず扱う。')
s+='''
\\noindent
この係数では $H=(\\kappa+5)\\tau-6\\kappa+6=36$ である。
発見用の六因子形式では、この定数因子の枠に既知単元 $\\tau$ を重複して置く。
定数36を零と扱うことも、$\\kappa+5$ を割ることもない。
最終の整数恒等式は $\\tau,\\tau-2$ または $\\tau,\\tau-4$ だけを分母に持つため、
この発見用の表示には依存しない。定数因子の処理は負係数の独立小例でも検査した。
'''
Path(new+'.tex').write_text(s)
s=Path('work/7770_fixed_kappa_minus2_original_AS_exclusion.tex').read_text().replace('末尾の二定理','末尾の三定理').replace('$\\kappa=5,1/5,-2,-1/2$','$\\kappa=5,1/5,-2,-1/2,-5,-1/5$');s=s.replace('\\end{document}','\\clearpage\n\\input{'+new+'}\n\\end{document}');Path('work/7784_fixed_kappa_minus5_original_AS_exclusion.tex').write_text(s)
p=Path('as4_plan_ja_20261024_v1.tex');s=p.read_text().replace('\\end{document}','\\clearpage\n\\input{'+new+'}\n\\end{document}');p.write_text(s)
print('KMINUS5_PROOF_AND_PDF_SOURCES_PREPARED')
