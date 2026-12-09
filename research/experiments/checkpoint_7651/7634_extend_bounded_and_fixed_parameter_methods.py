from pathlib import Path
import json
raw=json.load(open('work/7626_lazy208_rawdegree7_p1000000007.json'));norm=json.load(open('work/7625_lazy208_unitweighted_degree6_p1000000007.json'));fixed=json.load(open('work/7632_fixed_kappa5_univariate_p1000000007.json'));assert raw['nullity']==norm['nullity']==0 and raw['variables']==7488 and norm['variables']==5824;binding=dict(status='PASS_CURRENT208_RAW_QQ_COVECTOR_SPACE_THROUGH_DEGREE7_ZERO_AND_SPECIFIED_UNITWEIGHTED_DEGREE6_ZERO',current_primary='work/7613_exact_lazy208_small_coefficient_domain_block_manifest.json',exact_lazy_expression_sha256=raw['exact_lazy_expression_sha256'],raw_degree7_certificate='work/7626_lazy208_rawdegree7_p1000000007.json',unitweighted_degree6_certificate='work/7625_lazy208_unitweighted_degree6_p1000000007.json',raw_variables_and_rank=[7488,7488],unitweighted_variables_and_rank=[5824,5824],point_count=41,actual_polynomial_anchors_used_for_raw_zero=len(raw['anchor_constraints']),actual_polynomial_anchors_used_for_weighted_zero=len(norm['anchor_constraints']),fixed_kappa5_diagnostic_only='work/7632_fixed_kappa5_univariate_p1000000007.json',formal_AS_claims_unchanged=788,full_classification='OPEN',scope='Bounded QQ polynomial covector absence only. No full R-annihilator absence, target nonmembership, new AS exclusion or classification completion.');Path('work/7634_lazy208_bounded_degree7_and_fixed5_method_binding.json').write_text(json.dumps(binding,indent=2)+'\n')
s=Path('work/7617_global_degree6_complete22_and_small_coefficient208_methods.tex').read_text();new=r'''
\clearpage
\section{208行の次数七以下と既知単元重みの次数六以下}
\texttt{7626}は41厳密有理点と実源の係数条件を使い、208行の未正規化多項式共変量について総次数七以下の必要系を組んだ。変数は$208\binom{9}{2}=7488$個で、必要行列の有限体階数は7488となった。全有理分母は許容されるので、同じ有理数行列も全階数である。従ってこの次数以下の全域共変量空間は零である。最終的な零の確認には八つの実多項式源で足りた。

旧\texttt{7561}の既知単元だけの行重みを208行へ制限した別の必要系も作った。この特定の正規化では、次数六以下の5824変数が全階数となった。41点の後に残った二次元の必要核は、実源211の多項式係数条件で零となった。未知分子は反転せず、正本の源・標的の値は変えない。一般の$R$係数関係や標的所属を否定する結果ではない。

\section{削除行列式の診断と一変数への試験的な特殊化}
削除22列ブロックの行列式の総次数上界は132である。\texttt{7631}は素数1000000007で一変数を固定し、この次数上界の下で行列式を補間した。使った全点での一致に加え、三つの追加点で直接行列式と照合した。$\kappa=5,7$で残る$\tau$次数は62、既知十五因子で割れる部分を除くと52である。$\tau=7,11$での$\kappa$次数は87、同じ除去後は59であった。これらは有限体での因子診断であり、有理数上の因子やAS例外値を確定していない。未知因子を単元ともしない。

別の方法として、\texttt{7632}は$\kappa=5$を固定し、$\mathbb Q[\tau]$係数の共変量を調べた。既存の七つの全実有理点を使い、二段源射影の式も$\kappa=5$で評価した。26実源の一変数の係数式と、全37856個の保持セル評価を有限体で照合した。次数四以下の必要核は154次元で、標本点$\tau=7$と新しい$\tau=31,37,41$での候補の評価階数はいずれも66である。

この154次元は、固定係数での必要候補空間にとどまる。有理数への復元、元の全634源と三標的の一変数恒等式検証は未了である。固定した$\kappa=5$の結果を全$\kappa$やAS分類へ広げない。複数次数での構造と一変数加群基底を調べ、二変数の総次数探索と異なる手順で元の必要条件の証明へ進む。正本208行、正式788件、完全分類未完の状態を維持する。
''';s=s.replace('\\end{document}',new+'\n\\end{document}');Path('work/7634_bounded_degree7_and_fixed_parameter_methods.tex').write_text(s);print(binding['status'],flush=True)
