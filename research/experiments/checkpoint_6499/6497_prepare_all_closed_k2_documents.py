from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_ktwo_all_closed_AS_exclusion';parent='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_ktwo_closed_additional_linear_necessity';ip=Path('research_inputs/'+slug+'.json');r=json.load(open('certificates/'+slug+'_certificate.json'));assert r['status']=='PASS_ENTIRE_FIXED_KAPPA2_DOUBLE_ROOT_COEFFICIENT_CURVE_ALL_CLOSED_T_ORIGINAL_PUNIT_RANK6_CANDIDATES_NON_AS'and r['input_sha256']==hashlib.sha256(ip.read_bytes()).hexdigest()
for name in ['as4_notes_ja_20261024_v1.tex','as4_paper_ja_20261024_v1.tex']:
 p=Path(name);s=p.read_text();needle='\\input{research/proofs/'+parent.upper()+'}';assert s.count(needle)==1 and slug.upper()not in s;p.write_text(s.replace(needle,needle+'\n\\input{research/proofs/'+slug.upper()+'}'))
p=Path('as4_plan_ja_20261024_v1.tex');s=p.read_text();assert s.count('\\end{document}')==1;p.write_text(s.replace('\\end{document}',r'''

\medskip\noindent
\textbf{■固定二重根係数 $\kappa=2$ 曲線を全閉 $T$ で AS 排除。}
元の大域核・選択 $P$ 可逆・階数六 chart について、$T=0$ も含む全係数を排除した。
追加三行の階数が一へ落ちる $\tau=6/7$ でも、元九座標の必要条件を全行整数恒等式から導き、
一般六表示と有理数上で同じ部分空間に入ることを確認した。
六表示の必要式 $K$ は全二十一行の二次所属と二つの有理係数の別検証で処理した。
二次式だけでは所属しなかった $\tau=1/2$ でも、元 Pfaffian を加えて
$PK$ の全百二十六行の整数所属式を得た。
さらに五表示の二標識について、異なる二組の五十九実源による全七十行の整数恒等式を作り、
実際の分母の最大公約数が $\tau(\tau-4)^2$ になることで全閉値を覆った。
標識三行の二小行列式の Bézout 恒等式により全閉値での階数三を示し、
元の既知 AS 排除平面と全成分で一致することを確認した。
六組の実際の非選択行を変える負例も、同じ係数と全源を固定したまま拒否される。
$T=0$ は既証の全閉存在条件と $\Delta=0$ により排除する。
両中山符号と全ての根の選択を含む。
これは指定した元 chart の一係数曲線の排除であり、
二重根係数面全体、別の $P=0$ chart、全分類、独立監査、新規性は引き続き未完である。
'''+'\n\\end{document}'));print('ALL_CLOSED_KAPPA2_DOCUMENTS_PREPARED_AFTER_FRESH814PIN_PASS',flush=True)
