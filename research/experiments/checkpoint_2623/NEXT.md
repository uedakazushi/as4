# 研究再開 — 第二形式の全 a² 補正直線を完了

2026-10-31 JST。今回のユーザー指示で研究を再開。過去の STOP_CHECKPOINT.md は履歴であり、現在の停止指示ではない。
最新main dcff64317e3981a373e8fc54f73a172752ab78d9を通常fetch/fast-forwardで復帰。元のローカル作業はcleanで、他研究の変更なし。ネットワークを使うexecは追加network権限を指定する。通常のsandboxからproxyへ到達できなかった初回失敗は認証不良ではない。git fetch自体は成功した。認証設定変更不要。

## 新たな証明済み結果（593件目、独立監査pending）
Q=b²+bc+za² の全閉値を分類。z非零では元P可逆rank6巡回候補そのものがない。z0は既証の唯一AS4類/中山符号、全次数付きAut Gm×mu3。
2608で失われた二つのQQ証明書を123.48秒で再生成。全域核54/12、行列式1の基底T、元Pf8に対するP*v6²とP*v11²の恒等式（2214/1513項）。2613でv6=v11=0商の三恒等式（58/1173/109項）を全係数QQ確認：P*v7²、z*P*v8²、P*v9²。さらにv7=v9=0でP=v8*v10*(v1-2v4-3v10/2)。非零zではv8零となりP非零と矛盾。

永久再現:
  .venv/bin/python code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_x_line_complete.py
全元巡回核と五つのQQ恒等式、最後のP因数分解を約4秒で確認。有限体/CAS不要。元の二つの証明書と商の三つの証明書はresearch_inputsにliteral保存済み。
証明はresearch/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_II_X_LINE_{SQUARES,COMPLETE}.tex。
全三PDF同期完了。2612は初回240秒でタイムアウト、paperのaux/outが途中となり2617/2619再生が失敗。2620で生成sidecarsを退避し再構築成功。2621 plan更新も成功。2625診断はundefined/rerun零、新overfull零（既存0/3/3のみ）、font/hyperref警告は保存。新証明ノート1080頁を目視確認。

## 次の実際の研究
第二形式 x=0 の非零yで、既構成AS4族以外の候補がないか調べる。既構成族の存在・族内同型条件yprime³=y³・全Autは証明済みだが、ambient被覆は未証。
2615でQ=b²+bc+za*cの全域核を弱Popov簡約：14操作、detT1、列次数高々1。実際のC3指標も全係数確認、パラメータの指標は2。新座標で既知族は(0,0,0,0,3/4,0,0,0,1,0,1,0)。さらにNの第10列へ3/4第4列+第8列を加えると既知族が第10座標軸となる。
2616のz冪0,1 sourceでは三指標とも個々の平方targetは得られなかった（ansatzの限界）。2618でz冪0..2 sourcesと全二次式targetの指標2ブロックを試し、GF1000000007で46個の有理再構成proposalを得た。まだQQ必要性未証。初回はfmpzのJSON変換だけ失敗、修正後の再走は81.65秒で46提案を保存済み。2624はこの46提案を仮定した条件付きQQ GB、全体/v11zero/v11unitの三場合ともproper。input包含だけ確認。これを全候補被覆と呼ばない。次はv11unit族を直接構成できる可能性：v11=1,v9=r,z=-r²/4、v7=-r,v2=1。GB先頭式から他座標を解き、元の全Pf/巡回で確認する。実際のAS性は未調査。
2611はx直線商環の有限体探索、2613のQQ証明を導いた。有限体探索のoriginal_coordinateというラベルはfull reduced vの添字であり、compact uと混同しない。

## 残余・運用
一般(x,y)補正、一般第三形式のambient被覆、他配置/階数層、一般基点/空基点、全体網羅性と独立監査は未完。
一つの局所分類で停止せず次を続ける。通常mainへfast-forward commit/push、PR/branches/force/Actionsなし。次の成功push時刻をSTATEへ記録。実行上限で不可避の中断なら、未検証WIPと次のコマンドを保存する。
