from pathlib import Path
section=r'''
\clearpage
\section*{二源から作る一次担体と単元恒等式}
第十一消去後の行4144で、実分子に
\[
 N_{1382}=(20\kappa+43)(15\tau-2),\qquad
 N_{1441}=(254372\kappa+553297)(15\tau-2)
\]
を得た。二つの $\kappa$ 一次式は比例しないので、非零有理数 $u,v$ により
\[
 u(20\kappa+43)+v(254372\kappa+553297)=1
\]
とできる。従って $L=15\tau-2=uN_{1382}+vN_{1441}$ である。
$L$ を新しい実源として追加する必要はない。

実際、商 $\mathbb Q[\kappa,\tau]/(L)\simeq\mathbb Q[\kappa]$ で
\[
 \sum_j a_j(\kappa)N_j(\kappa,2/15)=1
\]
を得れば、元の二変数での残差は $L$ の倍数であり、
\[
 1-\sum_j a_jN_j=cL
      =cuN_{1382}+cvN_{1441}
\]
となる。これは元の多項式環での恒等式であり、未知因子 $L$ は逆にしていない。
$\tau=2/15$ は恒等式を探索する商計算であり、最終的なパラメータの特殊化ではない。

この方法で四源の単元恒等式を得た。
さらに商の多数の実分子を定数係数で結合する方法から八源の恒等式を得た。
全ての元の二変数の係数を、別の整数畳込みで確認した。
実際の有理定数・既知単元の冪・分子への結び付きと、変換に使う各 $R$ 係数も確認した。
四源の式では係数項数198、最大係数字符数105である。

全源を読んだ三つの試算では、構成する源は162988--164023項となり、
三標的の次段の合計は1629472--1629550項だった。
八源の定数係数型には既知単元の係数があり、既存の源を変換の先頭にできる。
この試算は源の構成と三標的の値に関するもので、行列全体の消去完了を意味しない。
全出力の保存量と資源内での実出力・独立照合・削除後の再生成は別に必要である。

小分子に見えた $15\tau-2$ などは、行全体の共通因子ではなかった。
全源を含める検査では源55が割り切れず、行全体の除算は行っていない。
また別の三源の座標方向の次数2探索は時間境界までで不成立だったが、
これを一般の単元不存在や全源への非所属とはしていない。
元の全309座標の三標的零、一般の必要条件、完全分類は引き続き未完である。
'''
for f in ['as4_plan_ja_20261024_v1.tex','work/8361_original_S21_short_integer_quotient_units.tex']:
 p=Path(f);s=p.read_text();assert section not in s;p.write_text(s.replace('\\end{document}',section+'\n\\end{document}'))
for src,dst in [('work/8423_exact_Git_app_checkpoint.py','work/8435_exact_Git_app_checkpoint.py'),('work/8423_upload_exact_Git_app_checkpoint.js','work/8435_upload_exact_Git_app_checkpoint.js')]:Path(dst).write_text(Path(src).read_text().replace('8423','8435'))
Path('work/8435_transfer_uploaded_blobs.json').write_text('{}\n')
