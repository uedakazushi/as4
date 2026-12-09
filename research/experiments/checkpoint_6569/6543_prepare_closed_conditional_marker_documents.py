from pathlib import Path
import hashlib,json
slug='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_closed_conditional_marker_exclusion';parent='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_ktwo_all_closed_AS_exclusion';ip=Path('research_inputs/'+slug+'.json');cert=json.load(open('certificates/'+slug+'_certificate.json'))
assert cert['status']=='PASS_CONDITIONAL_FLAT_SIX_AND_K_ALL_CLOSED_BIVARIATE_BASE_AS_EXCLUSION_BY_EIGHT_INTEGER_MARKER_FRAMES'and cert['input_sha256']==hashlib.sha256(ip.read_bytes()).hexdigest()
for name in ['as4_notes_ja_20261024_v1.tex','as4_paper_ja_20261024_v1.tex']:
    p=Path(name);s=p.read_text();needle='\\input{research/proofs/'+parent.upper()+'}';assert s.count(needle)==1 and slug.upper()not in s;p.write_text(s.replace(needle,needle+'\n\\input{research/proofs/'+slug.upper()+'}'))
p=Path('as4_plan_ja_20261024_v1.tex');s=p.read_text();assert s.count('\\end{document}')==1
p.write_text(s.replace('\\end{document}',r'''

\medskip\noindent
\textbf{■固定六表示と $K=0$ の仮定下で二重根係数面を全閉値へ拡張。}
$\kappa\tau(\kappa^2-1)(\tau-4)(2\kappa+1)\ne0$ の全閉係数で、
指定した六表示に入り $K=0$ を満たす元の $P$ 可逆候補を、既知 AS 排除平面へ戻した。
八組の五十九実源から二標識の $P$ 倍を表し、各組の全七十行を整数多項式で検査した。
八つの実際の非選択行改変も同じ証明係数と全源を固定したまま拒否した。
実際の分母の閉被覆は、最初の分母の五つの非単元曲線へ制限して証明した。
三曲線は $\tau=-B(\kappa)/A(\kappa)$ が全点を覆うことを係数の互いに素性から示し、
残る一有理係数と一二次拡大体も含め、一変数の厳密な最大公約数で交点まで処理した。
三標識の小行列式は $-192\kappa^3$ なので全域で階数三であり、
元の平面と九・六表示との全成分一致から核全体を同定した。
元九・六・五表示で除いた内容は全て $\kappa,\tau$ の単元である。
六表示への包含と $K=0$ は明示的な仮定として残る。
これらの全閉必要性、除外係数、別 chart、全分類、独立監査、新規性は引き続き未完である。
'''+'\n\\end{document}'))
print('CLOSED_CONDITIONAL_MARKER_DOCUMENTS_PREPARED_AFTER_NATIVE571PIN_PASS',flush=True)
