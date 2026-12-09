from pathlib import Path
s=Path('work/6842_general_sparse_module_method.tex').read_text().replace('既知因子の局所化上での列組合せ・厳密消去・行冗長性','既知因子の局所化上での行列合成・厳密消去・行冗長性')
a=s.index('\\end{document}')
s=s[:a]+r'''
\section{双対的な行合成と逆変換}
$A\in R^{m\times n}$ を源行列、$b$ を標的列とする。源の一列 $a$ に対して
\[
 a_i=u_i n_i,\qquad u_i\in R^\times,\quad n_i\in\mathbb Z[\kappa,\tau],
 \qquad\sum_i c_i n_i=\kappa^p\tau^q\quad(c_i\in\mathbb Q)
\]
が正確に成立すると仮定する。$\alpha_i=c_i/u_i$ と置き、$c_d\ne0$ を満たす行 $d$ を一つ選ぶ。
他の行を固定し、行 $d$ だけを $\sum_i\alpha_i\operatorname{row}_i$ に置換する行列を $E$ とすると
\[
 \det E=\alpha_d\in R^\times,\qquad
 (Ev)_d=\sum_i\alpha_i v_i,\qquad
 v_d=\alpha_d^{-1}\bigl((Ev)_d-\sum_{i\ne d}\alpha_i(Ev)_i\bigr).
\]
従って $b\in\operatorname{im}A$ と $Eb\in\operatorname{im}(EA)$ は同値である。
$EA$ の当該列・行 $d$ の成分は単元 $\kappa^p\tau^q$ だから、既述の単元消去を適用できる。
$\alpha_i$ は、非零なら既知の単元であり、未知の多項式を逆にしていない。
これらの変換と逆変換は、局所化因子が非零である任意の閉係数への特殊化と可換する。

この操作は拡大行列 $[A\mid b]$ 全体に適用する。
実装では、合成後の各源成分と各標的成分の式、及び逆変換の式を分母消去した整数多項式として別に確認する。
合成後の非零の実標的座標に $1$ を加え、同じ旧行列と同じ重みのまま変換式が破れることも確認する。
これは座標変換の検査であり、変更した標的の非所属を意味しない。
行 $d$ の単元消去後は、消去された合成座標は零となる。元の行 $d$ の値は上の逆式から復元する。
残る行の座標と、消去した合成座標の区別及び復元式を、後続の検証にも引き継ぐ必要がある。

\paragraph{未知因子が零になる対照例.}
$g=\tau+1$ として
\[
 A=\begin{pmatrix}\kappa g&\kappa g\\1-g&-g\end{pmatrix},\qquad
 b=\binom{\kappa(g^2+1)}{g},\qquad
 E=\begin{pmatrix}\kappa^{-1}&1\\0&1\end{pmatrix}
\]
なら $EA$ の第一行は $(1,0)$、$Eb$ の第一成分は $g^2+g+1$ である。
$\det E=\kappa^{-1}$、$\det A=-\kappa g$ で、$g=0$ で源の階数は二から一に下がるが、$E$ の可逆性は保たれる。
例えば $(\kappa,\tau)=(3,-1)$ は十三因子がすべて非零である。
実装対照では全拡大成分の順・逆整数恒等式を確認し、源の一係数の改変、重み零、重複行、標的列を源として指定する入力を拒否した。

\paragraph{実行済みの範囲と大きさ.}
三標的を含む実行列の全663列について、六行を組み合わせる四候補の順変換・逆変換と標的座標改変負例を検証した。
行列全体を出力せず、一段消去後の標的だけを予測した。四候補の項数合計は
$222621,211847,227336,230184$ であった。
別の有界探索では、通常単元候補32個の最小値が $183428$ 項、双対合成32候補の最小値が $208179$ 項であった。
開始時の三標的は合計 $160221$ 項であり、この比較では合成法の方が増大が大きい。
これらの候補は未採用で、現在の317行はそのまま保持する。
有界探索の大小関係を一般の性能保証や全候補の最適性と解釈しない。
本節も三標的の消滅やAS分類の達成を主張しない。

\end{document}
'''
Path('work/6896_dual_row_module_method.tex').write_text(s)
