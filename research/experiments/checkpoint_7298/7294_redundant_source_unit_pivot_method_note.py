from pathlib import Path
s=Path('work/7284_polynomial_source_shift_implementation_methods.tex').read_text().replace('現primaryは636源','第二batch後のprimaryは636源')
append=r'''
\section{全元源を残す冗長な単元列による別方式}
前節の単一列置換では、置換先重みの単元性は必要である。しかし全元源を保持する別方式なら、この重み条件を要求せずに単元行を消去できる。
\begin{lemma}\label{lem:redundant-unit-pivot}
$R$を任意の可換環、$C_1,\ldots,C_n,T\in R^m$とし、$B=\sum_j\alpha_jC_j$、$\alpha_j\in R$とする。ある行$r$で$p=B_r\in R^\times$なら、$v\mapsto v-v_rp^{-1}B$の後に$r$行を除く写像を$\pi$と置く。このとき
\[
 T\in\sum_j RC_j\quad\Longleftrightarrow\quad
 \pi(T)\in\sum_j R\pi(C_j).
\]
ここでは全$n$本の元源を残す。$\alpha_j$の単元性や$R$の整域性は要らず、任意の係数環の変更後にも同値が成り立つ。
\end{lemma}
\begin{proof}
$\pi$は$R$線形だから順方向は直ちに従う。逆方向で
$\pi(T)=\sum_j f_j\pi(C_j)$とする。$E=T-\sum_j f_jC_j$と置けば$\pi(E)=0$なので、除いた行以外も$E_i=E_rp^{-1}B_i$である。除いた行では同じ式が$p=B_r$により成り立つ。従って$E=\gamma B$、$\gamma=E_rp^{-1}\in R$であり、
\[
 T=\sum_j(f_j+\gamma\alpha_j)C_j
\]
を得る。任意の環準同型で$p$は単元のままなので、同じ証明が変更後の環でも成立する。
\end{proof}

この補題は、元の源部分加群に既に属する$B$を冗長な源として一時追加し、その列をpivotする操作である。元源の本数は減らないが、行数を一つ減らせる。非単元重みしか得られなかった組合せも使える。前節の反例にこの方式を用いると、$(\kappa,\tau)=(5,-5)$で消去後の元第一源は非零のまま保持される。単一置換してそれを捨てる場合の階数低下を避けられる。\texttt{7292}で三行・二源・独立な係数$F_0,F_1,L$を含む標的について、全ベクトル恒等式、正の証明係数の持上げ、特殊点での残る実源を独立に検査した。

この方式は新たな一般補題であり、現nativeエンジンにはまだ実装していない。実装する場合は、元列キー全てを保持し、冗長pivot列$B$と全元列・標的の消去係数$\lambda_j$を保存する。各元列は$C_j^\mathrm{old}=C_j^\mathrm{new}+\lambda_jB$で戻せる。既存\texttt{7250}はpivotキーが元源に属して実際に削除されることを検査するため、そのままでは新方式に使えない。新modeと独立な全親バイト逆対照を実装する必要がある。以前に適用した未知非単元係数の行射影については、閉値ごとの逆向き同値を依然として主張しない。全AS分類は未完である。
'''
s=s.replace('\\end{document}',append+'\n\\end{document}');Path('work/7294_redundant_source_unit_pivot_methods.tex').write_text(s)
