# Active four-cycle research — WIP checkpoint

2026-10-31 07:20UTC頃。ユーザーの「極力停止せず」に従い研究を継続中。595主張を維持し、以下の新成果は正式原稿・永久検証器への統合前のWIP。checkpoint後にそのまま続ける。

## 新たな厳密計算
- r−2の二つの四周期は、各約8千GFflatsまで探索しても有限Koszul族が閉じなかった。再走しない。
- r−1のGF1009では、二nilpotent点と一四周期から11idealの閉濾過を発見（2657）。
- 元の点対応QQ(r)[ii]/(ii²+1)のgeneric全affine長さ24（ii拡大込み）、QQ(i)で12。2656/59は正しいFGLM再生。
- 底の二次式は t²+(r³+8)t/(2r²)+(r6+64)/(8r4)。判別式=−(r³−8)²/(4r4)でQQ(i)(r)上分裂。
  tplus=((-1+i)r³−8(1+i))/(4r²)。残る座標ellの判別式=(r³+8)(3r³+8)(r³+8i)²/(8r8)。従って h²=2(r³+8)(3r³+8) の一二次拡大で全四周期を定義できる。
- b=−(1+i)(r³+4+4i)/(2r), ell=−b/2+(r³+8i)h/(8r4)。点は (1,q1,ell,tplus)、q1=(i−1)(r6−64)/(8r(r³+8i))−(1+i)r³ell/(r³+8i)。元六関係からannを三回取り四回目で元へ戻ることを全係数で証明（2663）。
- 2663 native標数零で11idealsの全colon、197normの非零、四周期全辺を8.61秒でPASS。literal112KB jsonあり。これは関数体の有限certificate。全閉値のunit条件は未完。
- 2664の単純pivot norm inventoryは余分な31多項式（T=r³のradical次数183）を生じた。巨大なL.factor_listを中止し、残余31式を保存。展開radicalそのものは保存不要。r−1の正しい197有限certificateにより共通閉Koszul開は有限に定義可能だが、例外を不用意に全排除しない。
- 2666でliteral全point/space/quotient_point係数の分母は D=r(r³−8)(r³+8)(3r³+8)(r6+64) の因子だけと厳密確認。edge inversionの余計な因子は最終座標で消える。

## 次のすぐ実行するコマンド
`timeout 180s .venv/bin/python -u work/2667_uniform_four_cycle_filtration_attempt.py > work/2667_uniform_four_cycle_filtration_attempt_replay.log 2>&1`
2667はcanonical coordinatesでflatteningの偽例外を除く試行。初回degree4代表元をdictそのもので渡してAttributeErrorになった（数学的失敗でない）。入力形式をリスト一個のdictへ修正済み、まだ修正版未実行。
E1coords=I、E2coords=元六関係R、E4coords=Wとu11=1を抽出する定数frame left inverse、E3だけ固定minorを使う。W3=iW1転置の全係数を確認し、E3minorの非零/unitからE1rankも保証する。E2rank6はPunitから。単なるcoordinate_dataの分解恒等式だけではoriginal_imageの独立性は従わないので、この外側のrank証明を省略しない。
unit_callbackはDとE3minorの因子以外を拒否し、unit_pivot_search=Trueでideal/colonの小行列を選び直す。全閉値正則性は未主張。

原稿を新定理へ更新したらLuaLaTeX/PDF、CLAIMS/STATE/HANDOFFを更新してmain通常push。全体分類・全閉値・候補被覆・監査は未完。以前の595主張と三PDF/二周期障害ノートは464b3cebに保存済み。
