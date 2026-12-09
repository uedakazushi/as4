from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_ktwo_closed_additional_linear_necessity';parent='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_ktwo_closed_three_linear_necessity';ip=Path('research_inputs/'+slug+'.json');r=json.load(open('certificates/'+slug+'_certificate.json'));assert r['status']=='PASS_FIXED_KAPPA2_ALL_CLOSED_NONZERO_TAU_AS_CANDIDATES_REQUIRE_THREE_ADDITIONAL_A_ROWS'and r['input_sha256']==hashlib.sha256(ip.read_bytes()).hexdigest()
for name in ['as4_notes_ja_20261024_v1.tex','as4_paper_ja_20261024_v1.tex']:
 p=Path(name);s=p.read_text();needle='\\input{research/proofs/'+parent.upper()+'}';assert s.count(needle)==1 and slug.upper()not in s;p.write_text(s.replace(needle,needle+'\n\\input{research/proofs/'+slug.upper()+'}'))
p=Path('as4_plan_ja_20261024_v1.tex');s=p.read_text();assert s.count('\\end{document}')==1;p.write_text(s.replace('\\end{document}',r'''

\medskip\noindent
\textbf{■固定 $\kappa=2$ の追加三一次式も全閉 $\tau$ に必要化。}
元の構成三一次式の九次元核に対し、追加 $A_0,A_1,A_2$ の必要性を示した。
三組の百五十四実源による全百八十三行の整数恒等式を使い、
実際の分母の最大公約数により例外を $\tau=3$ の一点まで縮めた。
この一点も九つの $PU_j$ から定数有理数の必要関係を導出し、
自由 $PU_j$ を全て相殺した直接の三つの整数恒等式で処理した。
元条件からの独立再生成と、四組それぞれの実際の非選択行を変える負例を検査した。
既知の三特殊値では AS 排除を用い、全閉 $\tau\ne0$ に必要性を延ばしている。
ただし $\tau=6/7$ では追加三条件の階数が三から一へ落ちる。
一般係数の六空間をここへ適用せず、この階数落ちと閉係数の幾何を個別に処理する必要がある。
$\kappa=2$ 曲線の AS 排除、二重根係数面全体、別 chart、全分類、独立監査、新規性は未完である。
'''+'\n\\end{document}'));print('CLOSED_ADDITIONAL_A_DOCUMENTS_PREPARED_AFTER_FRESH793PIN_PASS',flush=True)
