from pathlib import Path
import json
c=json.load(open('work/8121_sparse_source_candidate_chain.json'));x=c['cycles'][-1];assert len(c['cycles'])==22 and x['literal_trace_version']==36 and(c['candidate_pool_completed_unit_pivots'],c['candidate_pool_source_AXPY_operations'])==(10,771)
section=r'''
\clearpage
\section*{補助行の実追加と核の作業座標}
前節の補助行追加を実適用した。元の18156成分の同一性と、全157列について
追加成分の整数係数恒等式を別に確認し、実出力の削除後にも全再生成した。
154源131行、分子19332400項、標準保存量2996930902バイトとなった。
非零の追加成分は129個で、源1464の新成分は実際に $\tau$、源282は作業行列で全零だった。
源加減算771回と単元消去10回は変わらない。
次の通常消去を、この実追加が終わったことだけから完了扱いにはしない。

次段の出力を整理するため、核上の作業座標について条件付き補題を示す。
$\varphi(x)=\sum_i f_ix_i$ とし、異なる二座標 $B,C$ と $h\in R$ に対し、
\[
 a=f_B+h f_C\in R^\times
\]
が既知とする。$\ker\varphi$ 上で、座標 $B$ を落とし、座標 $C$ を
\[
 x_C^*=x_C-hx_B
\]
に換え、他を保つ写像 $Q$ は $R^{n-1}$ への同型である。
実際、$\varphi(x)=0$ に上式を代入すると、逆写像は
\[
 x_B=-a^{-1}\left(f_Cx_C^*+\sum_{i\ne B,C}f_ix_i\right),
 \qquad x_C=x_C^*+hx_B
\]
で与えられる。従って、全源と全標的が実際に $\ker\varphi$ に入ることを
確認した後なら、所属問題をこの作業座標で同値に扱える。
逆にするのは既知単元 $a$ だけである。

今回の汎関数の二係数を $f_B=U_Bb$, $f_C=U_Cc$ と分けると、
$U_B,U_C$ は既知単元、$b,c\in\mathbb Q[\tau]$ は比例しない一次式である。
$ub+vc=1$ を満たす非零有理数 $u,v$ を厳密に求め、
$h=(v/u)(U_B/U_C)$ とすれば $a=U_B/u$ が既知単元となる。
独立な記号計算で逆写像と線形性を確認した。
見積り器でも全源・標的の核条件と単元 $a$ を検査し、
小例の全標準出力が別の計算と一致し、核外の標的と非単元の係数を拒否した。

この核の座標圧縮は、次の大行列の消去結果にはまだ適用していない。
圧縮後の行ラベルは作業座標として扱い、元の単項式座標と同一視しない。
源係数の回路を元の全309座標へ戻す最終検証と完全分類は未完である。
'''
for f in ['as4_plan_ja_20261024_v1.tex','work/8361_original_S21_short_integer_quotient_units.tex']:
 p=Path(f);s=p.read_text();assert section not in s;p.write_text(s.replace('\\end{document}',section+'\n\\end{document}'))
for src,dst in [('work/8406_exact_Git_app_checkpoint.py','work/8414_exact_Git_app_checkpoint.py'),('work/8406_upload_exact_Git_app_checkpoint.js','work/8414_upload_exact_Git_app_checkpoint.js')]:Path(dst).write_text(Path(src).read_text().replace('8406','8414'))
Path('work/8414_transfer_uploaded_blobs.json').write_text('{}\n')
