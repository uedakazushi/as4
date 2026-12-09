# 三乗根元A0：元整数疎系による有限Dixon探索

2026-11-11。v18では元A0必要性を全許容係数で証明し、当該三乗根枝をAS排除した。
旧QQ11596密有理系の1200秒停止を再試行するものではない。

## 対象と実装

元710源を `first_I_cyclotomic_localized_source.data` で再生成する。
源の共通内容のうちUに支えられた部分だけを除き、
標的を `tau^2*(tau-4)^2*P*A0`、重み次数上限を19とする。
係数比較はQ(omega)上12366行14200列、元非零セル1790300。
全係数の定数分母LCMは480、整数化後の係数は最大29bit、
元全行のL1上界は33bit、標的は32bit。

`export_first_I_sparse_padic.py` は元小整数行列を保持し、
疎なQ(omega)定数消去3860pivotと有限体の行列選択を使い、
rank9658の正方小行列、残密部分5798を得た。
有限体の階数から標数零の所属を結論しない。
入力出力は238.206秒。選択後の元疎行列は1514075セル。
素数1073741719、omega二根1055852462/17889256を使う。
invpivotを整数化LCMで割り、残Schur行列をLCM倍する。
消去乗数と正規化上三角係数はそのままである。

`first_I_sparse_padic.cpp` はこの二埋込みで逆作用を作る。
補正を整数の1,omega基底へ補間し、元行列Aで
`R <- (R-A*delta)/p` を厳密更新する。
各座標の中間絶対値は `max_rhs+(p+2)*max_row_L1` 未満に抑えられ、
実入力では63bit、符号付き128bitで安全である。
この上界を入力から再計算して実行時にも検査する。
密次元6000以下、元セル300万以下、1024桁、1200秒、外側timeout1250秒。

全有理復元が成功しても候補にすぎない。
共通整数分母を払い、選外の行を含む元12366行全てを整数で再乗算する。
さらに `replay_first_I_sparse_padic.py` が元の交代行列と710源を新しく生成し、
全495個の四次単項式の多項式係数を標数零で照合して初めて採用する。
本番は1024桁で全有理復元、元12366行全ての整数照合に214.548秒で成功した。
さらに別scratchの元495多項式係数再乗算に10.667秒で成功した。
圧縮証明書は `certificates/first_I_cyclotomic_all_closed_A0.json.gz`、
新検算器は元源と全閉核補題まで含め21.360秒でPASSした。

## 対照検査

`test_sparse_padic_native.py` で既知の二次体有理解を復元した。
選外の第三行だけを一だけ改変した負例は、全復元候補で厳密に拒否し、
4桁の有限上限で非成功終了する。
実exporterを通すLCM30の例でも、逆pivotのLCM倍率を含め既知解を復元した。
これはアルゴリズムの対照であり、本番A0必要性の証明ではない。

## 再現

```sh
timeout 600 .venv/bin/python -u code/export_first_I_sparse_padic.py \
  --scratch work/cyclotomic_closed/sparse_padic_export \
  --output work/cyclotomic_closed/sparse_padic_integer
```

FLINT2.9のヘッダ・共有ライブラリを用いてC++17でnativeをビルドする。
当環境では下記のローカル展開を使う（恒久的環境の一部とはしない）。

```sh
LD_LIBRARY_PATH=/tmp/as4-singular/usr/lib/x86_64-linux-gnu \
g++ -O3 -std=c++17 -I/tmp/as4-singular/usr/include \
  code/first_I_sparse_padic.cpp \
  /tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0 \
  -lgmp -pthread -Wl,-rpath,/tmp/as4-singular/usr/lib/x86_64-linux-gnu \
  -o /tmp/as4_sparse_padic
LD_LIBRARY_PATH=/tmp/as4-singular/usr/lib/x86_64-linux-gnu \
.venv/bin/python code/test_sparse_padic_native.py /tmp/as4_sparse_padic
LD_LIBRARY_PATH=/tmp/as4-singular/usr/lib/x86_64-linux-gnu \
timeout 1250 /tmp/as4_sparse_padic work/cyclotomic_closed/sparse_padic_integer
```

全行成功時だけ `coordinates.tsv` と `native_status.json` を書く。
新しいsource恒等式の採用前に別scratchで再生成する。
失敗・timeout・部分復元をPASSへ変更しない。
