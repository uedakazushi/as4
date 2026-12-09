from pathlib import Path
import shutil,json
assert json.load(open('work/8220_actual_zero_auxiliary_independent_certificate.json'))['candidates']==5
assert json.load(open('work/8218_quotient_lift_certificate.json'))['status'].startswith('PASS_')
extra=r'''
\clearpage
\section*{一次成分による商と単元恒等式の持上げ}
$\mathbb Q[k,\tau]$ の二つの多項式の最大公約因子が1であっても、
その生成するイデアルが全環とは限らない。
例えば $(k+7,\tau+7)$ は最大公約因子が1でも、$(-7,-7)$ で消える真のイデアルである。
そこで、大きい分子を追加した後も、単元を作る係数そのものを求める。

\begin{lemma}
$N_0=\alpha(\tau-c)$ とする。ただし $\alpha\in\mathbb Q^\times$, $c\in\mathbb Q$ である。
$N_j\in\mathbb Q[k,\tau]$, $a_j\in\mathbb Q[k]$ とし、
$R$ の既知単元である多項式 $U\in\mathbb Q[k,\tau]$ が
\[
 \sum_{j=1}^s a_j(k)N_j(k,c)=U(k,c)
\]
を満たすなら、ある $b\in\mathbb Q[k,\tau]$ により
\[
 \sum_{j=1}^s a_j(k)N_j(k,\tau)+b(k,\tau)N_0(k,\tau)=U(k,\tau)
\]
が成り立つ。
\end{lemma}
\begin{proof}
$H=U-\sum_j a_jN_j$ は $\tau=c$ で零である。
多項式の除法により $H=(\tau-c)Q$ となるので、$b=Q/\alpha$ と置けばよい。
これは二変数多項式環での恒等式であり、実際のパラメータを $\tau=c$ に制限しない。
未知の多項式を係数として逆転することもない。
\end{proof}

一変数環 $\mathbb Q[k]$ では拡張最大公約数の計算が使える。
得た右辺 $V(k)$ が、既知因子 $f_i(k,c)$ の積に非零の有理数を掛けたものなら、
同じ積 $U(k,\tau)$ を取って補題を適用できる。
共通の有理定数は全恒等式を割って正規化する。
実装では一変数の等式だけで結論せず、持ち上げた全二変数恒等式を別の厳密演算で確認する。

実成分が $u_jN_j$ で、$u_j$ が既知単元なら、全座標で零の補助源 $Z$ を用い
\[
 Z\longleftarrow Z+\sum_{j=1}^s(a_j/u_j)C_j+(b/u_0)C_0
\]
とすれば、選んだ座標が $U$ になる。
この源操作の逆は同じ和を引く操作である。
恒等式の係数自体が単元であるという仮定は必要ない。
他の全座標での計算量と、後続する三標的の消去は別に検証する。

\clearpage
\section*{大きい実分子を含む五つの単元恒等式}
作業用の小分子の抽出を128項、次数16まで拡張しても、
39行全てに非単元の共通因子が残った。
そこで必要な行と源だけを指定し、2048項、次数80までの実分子を抽出した。
入力全体のハッシュを確認した195成分、107066項を小分子と合わせると、
39行全てで最大公約因子が1となった。
これは全環を生成する証明ではないため、前節の係数付き恒等式へ進んだ。

二変数の基底と係数を同時に追う一般計算では、有理係数が増大して所定の上限に達した。
一方、源1464の成分が一次式になる五行では、一変数の計算を持ち上げられた。
その一次式を除いた商は次の通りである。
\[
\begin{array}{c|ccccc}
\text{行の順序}&1&2&3&4&5\\ \hline
c&8/3&4/3&16/3&16/9&32/15
\end{array}
\]
各行で、源1382、55、1464の三つの実分子について
\[
 A_{1382}N_{1382}+A_{55}N_{55}+A_{1464}N_{1464}
   =(k+2)(2k+1)
\]
を得た。右辺の二因子は、元のチャートで既に認められた二十一因子に含まれる。
各恒等式の三係数は合計551項であり、全係数と実分子を証明書へ保存した。
全五恒等式と、源成分の既知単元部分を含む十五の操作係数を独立に照合した。
係数を変更した場合の拒否と、小例の真のイデアルの非検出も確認した。

この探索に先立つ源の前処理では、同形候補101件のうち、
全成分の項数と標準保存サイズが両方減る25件だけを実適用した。
さらに安価な源178による多項式除算から14件を実適用し、
両段とも全出力照合、実子削除後の再生成、全ハッシュの一致を確認した。
その時点で156源、132行、16665137項、源加算累計124項となった。
単元消去は八段であり、三標的は非零のままである。

五つの恒等式のうち第二行は、零補助源193から全132成分を計算し、137544項の源を作る。
実三項加算、全出力照合、実子削除後の全再生成を通過し、
156源、132行、16802681項、源加算累計127項、既知単元成分一つとなった。
第九段の見積りは全標準出力6GiBの上限で停止したため、消去は適用しない。
五恒等式は保ち、係数や生成元を選び直す。
元の309座標での三標的零は依然必要であり、一般係数の必要性と完全分類は未解決である。

'''
shutil.copy2('as4_plan_ja_20261024_v1.pdf','work/8223_before_main.pdf')
shutil.copy2('work/8200_original_S21_pool_unit8_all_unit_anchors_and_row_factor_diagnostic.pdf','work/8223_before_aux.pdf')
for source,dest in [('as4_plan_ja_20261024_v1.tex','as4_plan_ja_20261024_v1.tex'),('work/8200_original_S21_pool_unit8_all_unit_anchors_and_row_factor_diagnostic.tex','work/8223_original_S21_lifted_quotient_unit_identities.tex')]:
 s=Path(source).read_text();assert '一次成分による商と単元恒等式の持上げ'not in s
 Path(dest).write_text(s.replace('\\end{document}',(extra if dest=='as4_plan_ja_20261024_v1.tex' else extra.replace('\\section*{','\\section{'))+'\n\\end{document}'))
print('LIFTED_QUOTIENT_UNIT_IDENTITIES_NOTE_WRITTEN')
