from pathlib import Path
old='\\input{research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_DOUBLE_CUBIC_SIMPLE_MARKED_PLANE_ALL_CLOSED_EXCLUSION}';new='\\input{research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_DOUBLE_CUBIC_CONDITIONAL_MARKER_EXCLUSION}'
for name in['as4_notes_ja_20261024_v1.tex','as4_paper_ja_20261024_v1.tex']:
 p=Path(name);s=p.read_text();assert s.count(old)==1 and new not in s;p.write_text(s.replace(old,old+'\n'+new))
p=Path('as4_plan_ja_20261024_v1.tex');s=p.read_text();anchor='\\section{曲線の構成AS部分の除外条件を八係数へ縮小}';assert s.count(anchor)==1;text=r'''追加三一次式を仮定した二重根一般係数の元候補は、集合として正確に四点へ戻ることを証明した。
六自由座標の二次式の商で階数一の標識組合せを見つけ、五つの二次所属と主Pfaffianの零点から五空間へ絞った。
標識平面から外れる四つの二次式を一次行列pencilに直すと、通常の核は主Pfaffianが零の直線となり、例外は一つの二次式の二根だけになる。
有理被覆上で両例外直線を再構成し、元の二つの境界Pfaffianの二変数最大公約数が主Pfaffianの四乗を割ることを厳密に確認した。
無限遠点も扱い、全候補を既に全閉排除した単純根標識平面へ戻した。
元の核からの一続きの再生を保存済み資料だけで実行できるようにした。
ただし、ここで仮定した追加三一次式の元候補に対する必要性と、候補スキームの被約性はこの結果には含めない。
前半の必要性の恒等式計算と、二重根曲面の全閉係数での分類を継続する。

''';p.write_text(s.replace(anchor,text+anchor));print('TEX_CONDITIONAL_MARKER_INTEGRATED')
