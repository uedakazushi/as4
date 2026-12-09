from pathlib import Path
import json
G=json.load(open('work/7608_global_degree6_verification_binding.json'));K=json.load(open('work/7610_complete_old230_degree6_space_certificate.json'));M=json.load(open('work/7613_exact_lazy208_small_coefficient_domain_block_manifest.json'));T=json.load(open('work/7612_actual_lazy208_target_snapshot_binding.json'));large=json.load(open('work/7600_actual_third_projection_target_inverse_binding.json'));assert G['status'].startswith('PASS_')and K['status'].startswith('PASS_')and M['status'].startswith('PASS_')and G['all_actual_ZZ']==14014 and G['actual_target_plusone_rejections']==66;smallbytes=T['target_snapshot_compressed_bytes'];largebytes=large['target_snapshot_compressed_bytes']
p=Path('as4_plan_ja_20261024_v1.tex');s=p.read_text().replace('現残余は元の六百三十四源を全て式で保持する仮想二百二十九行で、三標的は各二百二十九行支持でなお非零である。','現残余は元の六百三十四源を全て式で保持する仮想二百八行で、三標的は各二百八行支持でなお非零である。');new=r'''
\clearpage
\section{次数六の全域関係と係数サイズの制御}
二段の源消去後の二百三十行表示で、未正規化の有理多項式係数による総次数六以下の全域関係空間は二十二次元であることを証明した。三十三の厳密有理点、二十五実源の係数条件、四素数からの有理部分空間復元を用いた。全二十二関係を物理二百六十一行へ厳密に戻し、全六百三十四源と三標的に対する一万四千十四の整数多項式恒等式、六十六の標的改変拒否、全親RAWのハッシュと厳密gzipを確認した。独立な係数座標小行列の非零性と必要系の階数上界から、同次数空間の完全性も得た。

二十二関係の削除行ブロックは厳密有理点で非零の行列式を持つ。この行列式の逆元は使わず、係数整域上の行制限補題を適用する。二百三十行から更に二十二行を削除し、同じ$R$所属証明係数を保つ二百八行表示を得た。元の三標的をそのまま行制限し、全親RAWと厳密gzipを確認した。全六百三十四源は零列になっても保持し、未知因子は可逆化しない。

第三の単元源による二百二十九行表示も既に厳密に検証済みであるが、源射影によって標的データの係数が大きくなる。今回は二段目の二百三十行へ直接戻って行だけを制限する表現を計算の正本とした。検証済みの同値な表現を取り消すものではない。全源を含む二百八行の新RAW行列は生成せず、基底と作用素から全保持値を正確に定義する。主張の完全性は旧二百三十行の次数六以下に限り、現表示の全次数関係や標的所属は未解決である。

全体の分類は依然として未完であり、存在条件、全特殊値、族内・族間の同型と網羅性までを最終目標とする。分類対象にdomain、noetherian、PBWを全体仮定として加えない。正式成果は七百八十八件のままである。
''';s=s.replace('\\end{document}',new+'\n\\end{document}');p.write_text(s)
s=Path('work/7604_degree6_necessary_space_and_third_unit_source_methods.tex').read_text();new=r'''
\clearpage
\section{次数六の二十二関係の全列検証と完全性}
旧230行の二十二候補を、第二単元行$r_2$、第一単元行$r_1$の順に持ち上げた。230行の共変量を他の削除行で零延長し、まず
\[
 \ell^{(1)}_{r_2}=-\frac{\langle\ell^{(2)},B_2\rangle}{p_2},
 \qquad
 v_{r_1}=-\frac{\langle\ell^{(1)},B_1\rangle}{p_1}
\]
を加える。$p_1=\delta^2,p_2=\tau^2(\tau-4)$は既知単元であり、それぞれの段で保持係数は変えない。全ての元列$C^0$に対し、得た$v$は$vC^0=\ell^{(2)}C^2$を満たす。

\texttt{7607}は二十六の完全な実源と572個の整数多項式恒等式、二十二の実係数改変拒否、両仮想源との内積零、保持係数の同一性を独立に検証した。\texttt{7608}は全634源・三標的を読み、二十二関係の全14014整数恒等式と66標的改変拒否を確認した。全物理親6085680111RAWバイトのSHA256と厳密gzipも確認した。有限個の特殊化を全域恒等式の代わりには用いていない。

\begin{proposition}
二段の源消去後の旧230行表示で、全634源と三標的を消す未正規化の有理多項式共変量のうち、総次数六以下の空間は22次元である。
\end{proposition}
\begin{proof}
変数は$230\cdot28=6440$個である。三十三の厳密有理点と二十五実源の多項式係数条件による必要系は、許容素数で階数6418を持つので、有理数上の階数は少なくとも6418である。従って空間の次元は高々22である。一方、全列恒等式を終えた二十二本の実係数を展開し、総次数六以下であることと、係数座標の22次小行列が有理数上で非零であることを独立に確認した。よって下界も22である。
\end{proof}
この完全性を、第三の源射影や追加の行制限の後の低次数空間へ移してはならない。全次数の$R$係数関係加群、標的所属、分類はこの命題の対象外である。

\section{同値な208行表示を計算に用いる}
二十二関係から、行302055424を含む22列ブロックを選んだ。点$(5,7)$での行列式を有理数で計算して非零を確認し、有限体での行列式とも一致した。関係の一行を重複させる対照例では行列式が零となる。係数整域上の非零小行列補題により、同じ$R$所属証明係数を保って旧230行から208行へ制限できる。未知の行列式は反転しない。

第三単元源の消去後の229行も正しい同値表示である。ただし、その三標的のgzipは LARGE_BYTES バイトとなった。今回の208行表示は旧230行の二段目係数をそのまま保持し、三標的は SMALL_BYTES バイトである。この係数サイズの差を理由に\texttt{7613}の208行を計算の正本とした。第三の源消去をこの表現に重ねてはいない。過去の検証済み229行は別の同値表示として保存する。

\texttt{7612}は三標的の624個の保持セルをリテラルに制限し、全親RAWと厳密gzipを通した。各標的は208行支持で非零である。全634源は元の鍵のまま保持し、源の非零個数は未計算である。保存済みの小さい源セルも行だけを制限し、未保存セルを零とはしない。全源・標的の新しい行列RAWを生成したとは主張しない。基底となる物理261行と二段の既知作用素は引き続き必要である。

有効な行関係削除は計82行、今回の正本で実際に使う源単元消去は計9行なので、元の299行から208行となる。第三の源単元消去は検証済みだが今回の正本では使わない。削除行の行列式が零となる閉点で負の所属を逆向きに戻すことは一般にはできない。将来得る正の$R$所属恒等式は同じ係数で許容閉点へ特殊化できる。

\section{行と列を別々に整数化する検証法}
\begin{lemma}
有限ベクトル$v$の各成分が$q_iN_i\prod_jF_j^{e_{ij}}\in R$であるとする。非零成分の有理分母の最小公倍数を$D_v$、各指数の最小値を$m_{vj}$と置くと、既知単元$u_v=D_v\prod_jF_j^{-m_{vj}}$により$Z_v=u_vv$は整数多項式ベクトルとなる。従って$\ell\cdot v=0$と$Z_\ell\cdot Z_v=0$は同値である。
\end{lemma}
\begin{proof}
各成分は$D_vq_iN_i\prod_jF_j^{e_{ij}-m_{vj}}$となり、整数係数かつ全指数が非負である。内積は$Z_\ell\cdot Z_v=u_\ell u_v(\ell\cdot v)$で、乗数は$R$の単元である。空ベクトルの乗数は一とする。
\end{proof}
これにより関係ごとの整数化は一度、各実列の整数化も一度で済む。\texttt{7615}は非定数共変量、負の既知単元指数、使わない行、混合反例、零標的、源・標的の役割と厳密trailerを独立な記号例で検証した。\texttt{7616}は実八源に対する二十二関係の176整数式を既存実装と照合した。一回の同時実行下の測定では約12.77秒から10.27秒となったが、全入力での速度保証ではない。今回の全634源・三標的の全域証明には既存実装を使った。新実装の全実列検証はまだ行っていない。

正式788件と完全分類未完の状態を維持する。計算表現の縮約と有限次数空間の完全性は、元のAS必要条件や全分類を完了させるものではない。
''';new=new.replace('LARGE_BYTES',str(largebytes)).replace('SMALL_BYTES',str(smallbytes));s=s.replace('\\end{document}',new+'\n\\end{document}');Path('work/7617_global_degree6_complete22_and_small_coefficient208_methods.tex').write_text(s);print('UPDATED_MAIN208_AND_DEGREE6_GLOBAL_METHODS',smallbytes,largebytes,flush=True)
