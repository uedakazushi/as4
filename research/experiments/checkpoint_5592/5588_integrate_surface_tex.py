from pathlib import Path
slug='scalar_quarter_two_point_balanced_nondeg_form_I_K_deformation_all_closed_AS';parent='scalar_quarter_two_point_balanced_nondeg_form_I_K_deformation_Gaussian_vertical_all_closed_AS'
for name in ['as4_notes_ja_20261024_v1.tex','as4_paper_ja_20261024_v1.tex']:
 p=Path(name);s=p.read_text();a='\\input{research/proofs/'+parent.upper()+'}';assert s.count(a)==1;p.write_text(s.replace(a,a+'\n\\input{research/proofs/'+slug.upper()+'}'))
p=Path('as4_plan_ja_20261024_v1.tex');s=p.read_text();a='これで一般の二係数証明に残った定数パラメータの五成分を処理したが、残る有限例外点と他の交差パラメータでの全閉 AS 十分条件、第一形式 $t\\ne0$ 全体の網羅性は未完であり、分類を継続する。';assert s.count(a)==1
s=s.replace(a,'さらに、この $K$ 変形の二パラメータ曲面全体を全閉値で判定した。元の二つの有限 Koszul 証明と四つの実際の表示を統合し、残る四十八組の交点を全結果式と代数体上の飽和で厳密に調べた。三十四の既約ファイバーに残る千六十六点を実際の作用で二十三代表にまとめ、全共役点を含む正の完全ノルムと標数零の一般階数上限で全て被覆した。従って全域で AS 正則性は $(Z-2)^4(u+1)^2-64u(Z-3)^2\\ne0$ と同値である。全同型類も $(Z,u+u^{-1})$ を座標とする明示的な開曲面の点で必要十分に表示され、全自己同型群は $\\Gm$ である。第一形式 $t\\ne0$ 全体の網羅性と他の射影形式、全体の独立監査は引き続き未完であり、分類を継続する。')
p.write_text(s);print('SURFACE_TEX_INTEGRATED')
