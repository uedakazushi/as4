from pathlib import Path
slug='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_tau2_all_closed_AS_exclusion';parent='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_tau2_open_and_global_extra_exclusion'
for name in ['as4_notes_ja_20261024_v1.tex','as4_paper_ja_20261024_v1.tex']:
 p=Path(name);s=p.read_text();needle='\\input{research/proofs/'+parent.upper()+'}';assert s.count(needle)==1 and slug.upper()not in s;p.write_text(s.replace(needle,needle+'\n\\input{research/proofs/'+slug.upper()+'}'))
p=Path('as4_plan_ja_20261024_v1.tex');s=p.read_text();assert s.count('\\end{document}')==1;p.write_text(s.replace('\\end{document}',r'''

\medskip\noindent
\textbf{■二重根の $t^2=2$ 係数曲線を全閉値で排除。}
元の $P$ 可逆・階数六・大域核表示の chart について、
残っていた分母の零点も含め、$t^2=2$ 曲線の全係数を対象から排除した。
元の消滅源の定数整数線形結合から別の証明行列を作り、
各段の全行恒等式と旧新証明の最大公約因子により、
四十九次・百三十六次などの大きな除外因子を除去した。
最後の必要一次式は $h_3$ の係数を一にして全域の多項式表示へ直し、
三次の核座標分母を使わずに五空間へ帰着した。
既知の排除平面と二つの全域族から自然な五列を作り、
元十五二次式の二組の所属式により、幾何帰着の例外も既証の有限係数だけに縮小した。
二つの二次因子と一つの四次因子の全ての根は、
有限次元係数代数の乗算を有理数行列へ展開して処理した。
最大 $2270$ 次の正方行列を解き、全行の恒等式と元十二座標の包含を検査している。
四つの有理特殊値は元条件から独立に再生成し、
既証の $\kappa=\pm1,\ \kappa^2+1=0$ と合わせて全閉値を覆った。
両中山符号と全ての根の選択を含む。
これは選択した元 chart の全曲線に対する排除であり、
$P=0$ の別 chart、二重根係数面全体、全 AS 四次元分類、独立監査、新規性は未完である。
'''+'\n\\end{document}'));print('WHOLE_TAU2_ALL_CLOSED_DOCUMENTS_PREPARED',flush=True)
