from pathlib import Path
s=Path('work/6819_localized_module_rows_and_columns.tex').read_text().replace('\\section{三行の関係と共通多項式の正確な除算}','\\section{有限個の行の関係と共通多項式の正確な除算}').replace('拡大行列の三行 $V_1,V_2,V_3$ に対し','拡大行列の行 $V_1,\\ldots,V_h$ に対し').replace('\\ell_1V_1+\\ell_2V_2+\\ell_3V_3=0','\\ell_1V_1+\\cdots+\\ell_hV_h=0').replace('二つの実源列に対する三つの二次小行列式から作れる。',' $h-1$ 個の実源列に対する $h$ 個の $(h-1)$ 次小行列式から作れる。').replace('その後の三行関係を、全源と全標的の各成分で','その後の行関係を、全源と全標的の各成分で').replace('三行の有限体依存は候補を選ぶためにだけ用いる。','有限体依存は候補を選ぶためにだけ用いる。')
needle='例として、$g=\\tau+1$ として'
extra=r'''行列式の候補計算には Bareiss の更新
\[
 a_{ij}\longmapsto (p a_{ij}-a_{ik}a_{kj})/p_{\mathrm{old}}
\]
を使い、各商について未知多項式分子の厳密整除をその場で検査する。
商が $R_{13}$ に属することを確認して保持し、得た行関係を全拡大列で再検証する。
行交換と既知単元分母を含む五次正方行列は、独立な百二十置換の整数多項式展開とも照合する。
割り切れない未知多項式商は拒否する。
四行・六行の対照では共通因子が零となる係数で源の階数が落ちるが、
除算後の行再構成が有効なこと、実標的一成分の改変を拒否することを検査する。

'''
assert needle in s;s=s.replace(needle,extra+needle,1);Path('work/6842_general_sparse_module_method.tex').write_text(s)
