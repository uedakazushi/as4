from pathlib import Path
old='\\input{research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_DOUBLE_CUBIC_CONDITIONAL_MARKER_EXCLUSION}';new='\\input{research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_DOUBLE_CUBIC_SINGLE_ADDITIONAL_LINEAR_EXCLUSION}'
for fn in['as4_notes_ja_20261024_v1.tex','as4_paper_ja_20261024_v1.tex']:
 p=Path(fn);s=p.read_text();assert s.count(old)==1 and new not in s;p.write_text(s.replace(old,old+'\n'+new))
p=Path('as4_plan_ja_20261024_v1.tex');s=p.read_text();anchor='\\section{曲線の構成AS部分の除外条件を八係数へ縮小}';assert s.count(anchor)==1;text=r'''さらに、この追加仮定は一本の$A_0=0$だけで十分なことを証明した。
残る二式を標識座標に取り、十五二次式の五つの結合から六行八列の一次行列を作った。
その一般核では二標識座標がともに零であり、最大小行列式の全例外は三つの有理値に限られる。
無限遠も扱い、三例外で元の二次式から主Pfaffianと標識式の積を表す厳密な所属式を、全十五・十五・三十五行で再乗算した。
これにより、追加の一本を仮定した元候補は既証の四点集合に戻り、全て対象外となる。
保存係数と元の核を用いた永久検証器も整備した。
この一本が元候補全体に必要であること、全閉係数、候補スキームの被約性は依然として未証明である。
元の必要条件の恒等式計算を継続する。

''';p.write_text(s.replace(anchor,text+anchor));print('SINGLE_A0_TEX_INTEGRATED')
