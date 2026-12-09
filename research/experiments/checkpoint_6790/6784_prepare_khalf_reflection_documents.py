from pathlib import Path
slug='SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_DOUBLE_CUBIC_KTWO_REFLECTION_TRANSPORT';parent='SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_DOUBLE_CUBIC_H_ALL_CLOSED_AS_EXCLUSION'
for name in ['as4_notes_ja_20261024_v1.tex','as4_paper_ja_20261024_v1.tex']:
 p=Path(name);s=p.read_text();needle='\\input{research/proofs/'+parent+'}';assert s.count(needle)==1 and slug not in s;p.write_text(s.replace(needle,needle+'\n\\input{research/proofs/'+slug+'}'))
p=Path('as4_plan_ja_20261024_v1.tex');s=p.read_text();assert s.count('\\end{document}')==1;p.write_text(s.replace('\\end{document}',r'''
\medskip\noindent
\textbf{■固定二重根係数の反射による $\kappa=1/2$ の全閉AS排除。}
既証の $\kappa=2$ の全閉排除を、実生成元置換 $(a,b,c,d)\mapsto(d,c,b,a)$ で移した。
元枠の全百九十二成分、各百四十四行列成分、主Pfaffianの一致と非選択成分の負例を
新たに検査し、同じ元の選択 $P$ 可逆・階数六 chart が保たれることを確認した。
$\kappa\mapsto\kappa^{-1}$ は $T$ を変えず、全ての根と両中山符号、$T=0$ も含む。
元の三一次式や六表示への包含を仮定しない。
この結果により、係数面でAS候補を仮定する局所化には
$\kappa-2$ と $2\kappa-1$ を加えられる。
これまでの九因子の消去にはこの情報を使っていなかったため、次に取り込む。
既存の全域消去は列組合せを加えて三百二十三行まで進んだが、三標的はなお非零であり、
全域必要性や係数面全体の排除を主張するものではない。
別の $P=0$ chart、全分類、独立監査、新規性も引き続き未完である。
'''+'\n\\end{document}'))
print('KHALF_REFLECTION_PROOF_INCLUDED_IN_NOTES_PAPER_PLAN')
