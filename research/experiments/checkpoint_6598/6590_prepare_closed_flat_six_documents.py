from pathlib import Path
import hashlib,json
slug='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_closed_flat_six_exclusion';parent='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_closed_conditional_marker_exclusion';ip=Path('research_inputs/'+slug+'.json');cert=json.load(open('certificates/'+slug+'_certificate.json'))
assert cert['status']=='PASS_FIXED_FLAT_SIX_ALL_CLOSED_BIVARIATE_BASE_GLOBAL_J_NECESSARY_AND_ORIGINAL_CANDIDATES_NON_AS'and cert['input_sha256']==hashlib.sha256(ip.read_bytes()).hexdigest()and cert['pinned_files']==599
for name in ['as4_notes_ja_20261024_v1.tex','as4_paper_ja_20261024_v1.tex']:
    p=Path(name);s=p.read_text();needle='\\input{research/proofs/'+parent.upper()+'}';assert s.count(needle)==1 and slug.upper()not in s;p.write_text(s.replace(needle,needle+'\n\\input{research/proofs/'+slug.upper()+'}'))
p=Path('as4_plan_ja_20261024_v1.tex');s=p.read_text();assert s.count('\\end{document}')==1
p.write_text(s.replace('\\end{document}',r'''

\medskip\noindent
\textbf{■二重根の固定六表示を $K$ 仮定なしに全閉値で AS 排除。}
$\kappa\tau(\kappa^2-1)(\tau-4)\ne0$ の全閉係数で、固定六表示に属する元候補を排除した。
十本の二次式の全二十一行整数恒等式から標識条件を必要化し、
実際の分母に残る二つの係数曲線では、元 Pfaffian を含む三百四十八源へ戻った。
各曲線の三組の百十四実源による $P\widetilde K$ の全百二十六行所属式を作り、
実際の三分母の最大公約数がそれぞれ $(\kappa-1)^2$ と
$(\kappa-1)^2(\kappa+1)^3$ になることで全閉値を覆った。
さらに $J=\widetilde K/\kappa$ は $v_5$ に関して全域でモニックであることを用い、
旧正規化で除いていた $\kappa=-1/2$ も別の全五表示で処理した。
二組の全七十行標識所属式の実際の分母の最大公約数は $\tau(\tau-4)^2$ である。
新しい九組の実非選択行改変も、全源と同じ証明係数を変えずに拒否した。
これにより $K=0$ の追加仮定と $2\kappa+1\ne0$ の制限を除去した。
全元候補の固定六表示への包含、元一次式の全閉必要性、追加三行の階数落ち、
別 chart、全分類、独立監査、新規性は引き続き未完である。
'''+'\n\\end{document}'))
print('CLOSED_FLAT_SIX_DOCUMENTS_PREPARED_AFTER_NATIVE599PIN_PASS',flush=True)
