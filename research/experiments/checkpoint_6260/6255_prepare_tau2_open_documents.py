from pathlib import Path
slug='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_tau2_open_and_global_extra_exclusion';parent='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_rational_generator_descent_and_tau2_k2_exclusion'
for name in ['as4_notes_ja_20261024_v1.tex','as4_paper_ja_20261024_v1.tex']:
 p=Path(name);s=p.read_text();needle='\\input{research/proofs/'+parent.upper()+'}';assert s.count(needle)==1 and slug.upper() not in s;p.write_text(s.replace(needle,needle+'\n\\input{research/proofs/'+slug.upper()+'}'))
p=Path('as4_plan_ja_20261024_v1.tex');s=p.read_text();assert s.count('\\end{document}')==1;p.write_text(s.replace('\\end{document}',r'''

\medskip\noindent
\textbf{■二重根の $t^2=2$ 曲線の開集合と二つの全域族の排除。}
元の $P$ 可逆・階数六 chart について、三段階の全行整数多項式恒等式から
全核を九、六、五次元へ帰着した。
五核上の二次式から六つの積の所属式を厳密に導き、
明示した分母・核座標・内容因子が可逆な開集合では、
全候補が既知の排除平面または一本の直線に入ることを証明した。
直線上の二次式の判別式は負の平方であり、
残る二点は $\kappa=r^3$ の次数二以下の二つの全域族で表せる。
両族は全ての $\kappa\ne0$ で元十五二次条件と全四百九十五 Pfaffian を満たし、
選択 $P$ は単元である。
三次根を消した表示で、有理関数体上の次数四までの非可換 Gröbner 計算と
全臨界対を検査し、両中山符号とも一般点で $\dim A_4=37$ を得た。
元関係の多項式行列の階数により全閉係数でも $\dim A_4\ge37>35$ となるため、
この二族は全域で対象から外れる。
開集合の外で追加候補が存在しないことは未証明であり、
$t^2=2$ 曲線全体、別 chart、全 AS 四次元分類、独立監査、新規性は未完である。
'''+'\n\\end{document}'));print('TAU2_OPEN_GLOBAL_EXTRA_DOCUMENTS_PREPARED',flush=True)
