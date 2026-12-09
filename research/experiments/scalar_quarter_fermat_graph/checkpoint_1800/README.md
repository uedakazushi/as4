# WIP: 残余係数加群計算（未解決）

二主チャートの疎な完全核基底は、全値核からの行列恒等式・自由行単位行列・既知単位分母で全域を確認した。
QQ[x,y]次数四係数加群（495生成元、476成分、整数入力3.2MB）は240秒で時間制限に達し、正則性の結論は得ていない。
GF1009による定数パラメータ次数零のspan探索でも必要な恒等式を得なかった。これはQQ上の非所属定理ではない。
同じ時間制限の計算を無制限に反復しない。

再生はリポジトリルートから次を実行する（raw研究スクリプトのworkパスを維持する）。

```bash
mkdir -p work
cp research/experiments/scalar_quarter_fermat_graph/checkpoint_1800/* work/
.venv/bin/python work/1800_compact_kernel.py two_mixed_open
.venv/bin/python work/1800_compact_kernel.py three_mixed
.venv/bin/python work/1801_global_QQ_span.py two_mixed_open 0
.venv/bin/python work/1801_global_QQ_span.py three_mixed 0
.venv/bin/python work/1798_parameter_module.py two_mixed_open
```

大きなmodule入力は生成器から再現し、SHA256だけをMANIFESTに保存した。
次はパラメータの零・非零の支持で分岐し、全活性パラメータを明記して反転するLaurent係数計算を試す。
座標零の境界も別に被覆する。全体分類と独立監査は未完了。
