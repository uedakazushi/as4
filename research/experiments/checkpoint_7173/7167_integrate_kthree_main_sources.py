from pathlib import Path
old='\\input{research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_DOUBLE_CUBIC_KTWO_REFLECTION_TRANSPORT}'
new='\\input{research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_DOUBLE_CUBIC_KTHREE_ALL_CLOSED_AS_EXCLUSION}'
for name in ['as4_notes_ja_20261024_v1.tex','as4_paper_ja_20261024_v1.tex']:
 p=Path(name);s=p.read_text();assert s.count(old)==1 and new not in s;p.write_text(s.replace(old,old+'\n'+new))
p=Path('as4_plan_ja_20261024_v1.tex');s=p.read_text();oldtext='これまでの九因子の消去にはこの情報を使っていなかったため、次に取り込む。\n既存の全域消去は列組合せを加えて三百二十三行まで進んだが、三標的はなお非零であり、';newtext='両因子を既証の他の係数排除と合わせた十三因子の全域計算へ取り込んだ。\n現在の残余は六百四十二源・二百九十九行で、三標的はなお非零であり、';assert oldtext in s;s=s.replace(oldtext,newtext)
addition=r'''
\medskip\noindent
\textbf{■固定係数 $\kappa=3,1/3$ の元候補を全閉 $T$ でAS排除。}
元の三条件を仮定せず、元の大域巡回核・選択 $P$ 可逆・階数六チャートで扱った。
元の巡回核の五十四有理数ピボット、行列の全二百二十八係数、十五二次式・全四百九十五Pfaffian、
三構成式の根の位相と八百十七単元消去を新規再生成した。
消去前の八百四十八源・五百十六行で二組の三標的を、九表示の千二百三源・四百九十五行で
三組の追加三標的を、全て整数恒等式として再乗算した。
実分母の最大公約数は既知単元だけになり、元の三条件と固定六表示への包含が全閉係数で必要となる。
既証の六表示排除と六つの例外係数の全閉結果を合わせ、$T=0$ も含めて排除した。
実際の生成元反射により $\kappa=1/3$ にも移り、全根と両中山符号を含む。
六つの実標的係数改変と非選択行列成分の改変を、同じ証明係数で拒否する検査も通った。
千十一の固定入力の恒久検証は約百九十四秒で完了し、旧親証明書は再実行せず保持した。

この結果により、同じ元チャートの仮想的なAS候補では
$\kappa-3$ と $3\kappa-1$ をさらに単元としてよい。
次はこの情報を加えた十五因子上で全域消去と元の必要条件の証明を進める。
係数面の残部、他の非零 $T$ の $P=0$ チャート、全AS四次元分類、独立監査、新規性は未完である。
''';assert s.count('\\end{document}')==1;p.write_text(s.replace('\\end{document}',addition+'\n\\end{document}\n'))
print('MAIN_SOURCES_INTEGRATED_KTHREE_KTHIRD_NO_PINNED_PROOF_OR_CODE_CHANGE')
