from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_ktwo_closed_three_linear_necessity';parent='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_tau2_all_closed_AS_exclusion';ip=Path('research_inputs/'+slug+'.json');inp=json.load(open(ip));cert=json.load(open('certificates/'+slug+'_certificate.json'))
assert cert['status']=='PASS_FIXED_KAPPA2_ALL_CLOSED_NONZERO_TAU_AS_CANDIDATES_REQUIRE_ORIGINAL_THREE_CONSTRUCTION_LINEARS'and cert['input_sha256']==hashlib.sha256(ip.read_bytes()).hexdigest()
Path('research/proofs/'+slug.upper()+'.tex').write_text(Path('work/6437_ktwo_closed_three_linears_draft.tex').read_text())
for name in ['as4_notes_ja_20261024_v1.tex','as4_paper_ja_20261024_v1.tex']:
 p=Path(name);s=p.read_text();needle='\\input{research/proofs/'+parent.upper()+'}';assert s.count(needle)==1 and slug.upper()not in s;p.write_text(s.replace(needle,needle+'\n\\input{research/proofs/'+slug.upper()+'}'))
p=Path('as4_plan_ja_20261024_v1.tex');s=p.read_text();assert s.count('\\end{document}')==1;p.write_text(s.replace('\\end{document}',r'''

\medskip\noindent
\textbf{■固定二重根係数 $\kappa=2$ で構成三一次式を全閉 $\tau$ に必要化。}
元の大域核・$P$ 可逆・階数六 chart で、$\kappa=r^3=2$ を先に代入してから、
元の十五二次式と全四百九十五個の Pfaffian の次数四源を再構成した。
千四十四回の厳密な消去後の八十四源を使い、三つの元の構成一次式に対する
整数多項式恒等式を小行列外も含む全二百三十八行で検査した。
源を変えずに実際の非選択標的行へ $1$ を加えた負例も、同じ証明書で拒否される。
新証明の全反転因子・三倍率・実際の分母と、旧証明の七十八次例外多項式との
一変数最大公約数により、$t^2=\tau$ の全閉値を覆った。
$\tau=2,4,9/2$ は既証の AS 排除を用いるため、
この三特殊値の全階数六候補へ一次式の必要性を延長する主張ではない。
追加条件 $A_0$ の必要性、$\kappa=2$ 曲線自体の AS 排除、二重根係数面全体、
別 chart、全 AS 四次元分類、独立監査、新規性は引き続き未完である。
'''+'\n\\end{document}'));print('K2_CLOSED_THREE_LINEAR_DOCUMENTS_PREPARED_AFTER_FRESH_NATIVE_PASS',flush=True)
