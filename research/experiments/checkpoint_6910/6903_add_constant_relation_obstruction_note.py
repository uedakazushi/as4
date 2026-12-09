from pathlib import Path
import json
audit=json.load(open('work/6901_independent_constant_row_minor.json'));assert audit['independent_determinant_mod_prime']==377136165 and audit['all_actual_source_minor_entries_independently_evaluated']==100489
s=Path('work/6896_dual_row_module_method.tex').read_text()
a=s.index('\\end{document}')
s=s[:a]+r'''
\section{定数係数の行関係が存在しないことの証明}
以下は有限体の標本階数を標数零の一般階数の上限とする議論とは異なる。
定数係数の行関係に対して、評価を積み重ねた行列の階数の下限を使う。

$R=\mathbb Q[\kappa,\tau,f_1^{-1},\ldots,f_s^{-1}]$ とし、$A\in R^{m\times n}$ とする。
素数 $p$ に対して、$A$ の全成分が
$R_0=\mathbb Z_{(p)}[\kappa,\tau,f_1^{-1},\ldots,f_s^{-1}]$ に属すると仮定する。
各 $f_i$ が非零となる $\mathbb F_p$ 上の評価点を有限個選ぶ。
各評価行列の転置を縦に並べた行列を $B$ とする。
$B$ に非零の $m$ 次小行列式があれば
\[
 \lambda\in\mathbb Q^m,\quad\lambda^t A=0\quad\Longrightarrow\quad\lambda=0.
\]
実際、非零の $\lambda$ があれば、分母と整数の共通因子を除いて原始整数ベクトルとできる。
その剰余 $\bar\lambda$ は零ではない。
$R_0$ は $R$ に単射で埋め込まれるので、元の恒等式は $R_0$ でも成立し、選んだすべての評価で $B\bar\lambda=0$ となる。
非零の小行列式に矛盾する。
この証明は $R$ 係数の行関係の不存在を意味しない。

\paragraph{今回の行列への適用.}
317行・660源列の実行列について、$p=1000000007$ を用いた。
九つの評価点から源の評価列だけを選び、$317\times317$ 小行列を得た。
標的列は小行列の選択にも検証にも使っていない。
素数判定、全源成分の有理数分母の $p$ 非可除性、選択した評価点での十三因子の非消滅を確認した。
独立した読み取り・評価実装により、小行列の全 $100489$ 成分を元の実多項式から再計算し、
\[
 \det B_0\equiv377136165\not\equiv0\pmod{1000000007}
\]
を別に確認した。
従って、この実行列には非零の有理数定数係数の行関係が存在しないと結論できる。
固定した小行列データに対し、実際の源係数を一つだけ $1$ 増やす改変も、全成分一致の検査で拒否する。
この否定的結果は次の探索の範囲を明確にするが、多項式係数の行関係や標的所属を決定しない。

\end{document}
'''
Path('work/6903_dual_rows_and_constant_obstruction.tex').write_text(s)
