# ローカルSingular・FLINT環境

2026-11-10 JST。公式Debianパッケージを/tmp/as4-singularへdpkg-deb -xで展開した。システム設定は変更していない。

| パッケージ（pool/mainの末尾） | SHA256 |
|---|---|
| singular/singular-ui_4.3.1-p3+ds-2_amd64.deb | ed2ccfd3a78421114a3bd8b77718a5e97a1e13c5beba41469ccfa66a8001eafd |
| singular/singular-data_4.3.1-p3+ds-2_all.deb | e436386d694682efdd5b3e97ed3df64e9cccaa58c1ebe21294d29f837260c4e2 |
| singular/singular-modules_4.3.1-p3+ds-2_amd64.deb | ad6e3936baabe44de57fa6134fd9e57977004058df69891ce855a60b3e51d8e7 |
| flint/libflint17_2.9.0-5_amd64.deb | 114f2ec9184fdfd5de242bb14c5ff134e578ebee1eb5d5f3fcd2acc7405cb107 |
| ntl/libntl44_11.5.1-1+b2_amd64.deb | 1ec859c23f8875141a2ddb4c7a81f0a1b837b64cd4cb822917b1e3f725c4540e |
| gf2x/libgf2x3_1.3.0-2_amd64.deb | 432d96c40aed60c25987fe1456eb5ea8b1cf6bc60032a90ab06325505786d1bd |
| flint/libflint-dev_2.9.0-5_amd64.deb | 134855d68e018fb01e103eca2e43470cda9243744ca176d0210e0f8c02769fa5 |
| mpfr4/libmpfr-dev_4.2.0-1_amd64.deb | 9831a86897b68d401ff371a3af5ac2c29b4f9447e0228731ec9f2e571fef3fe5 |
| singular/libsingular4m3n0_4.3.1-p3+ds-2_amd64.deb | c81276f618d041a53666bd96cd294c0c79e8e3a93c221530915221fdbd0e3a6b |

取得元は https://deb.debian.org/debian/pool/main/ の対応する頭文字ディレクトリ。Singularはs、FLINTはf、NTLはn、GF2Xはg、MPFRはm。

親の完全再実行（約6分、上限900秒）：

```
LD_LIBRARY_PATH=/tmp/as4-singular/usr/lib/x86_64-linux-gnu AS4_FLINT_INCLUDE=/tmp/as4-singular/usr/include AS4_FLINT_LIBRARY=/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0 .venv/bin/python code/verify_first_I_parent_replay.py --run
```

SingularではLD_LIBRARY_PATHに加え、SINGULARPATH=/tmp/as4-singular/usr/share/singular/LIBとSINGULAR_PROCS_DIR=/tmp/as4-singular/usr/libexec/x86_64-linux-gnu/singular/MODを指定する。
初回二試行はPROCS_DIR不足で低速フォールバックとなりtimeout。成功とは扱わない。

304列の有限体診断の再実行（全係数域の証明ではない）：

```
g++ -std=c++17 -O2 -I/tmp/as4-singular/usr/include code/diagnose_first_I_selected304_rank.cpp /tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0 -lgmp -o work/rank304
LD_LIBRARY_PATH=/tmp/as4-singular/usr/lib/x86_64-linux-gnu work/rank304 work/first_I_parent_full_replay/native/fresh_selected304.bin
```

入力行列のSHA256はcertificates/first_I_selected304_rank_diagnostic.jsonにある。
再生成可能な66MB/182MBの二行列、コンパイル済みバイナリとdeb本体はbundleへ入れず、元入力・ソース・取得元・固定ハッシュ・手順を保持する。

## 有限数体の多倍長整数残差版

C1/F15以降の直接RAW数体列は110bitを超えるため、別のGMP版を使う。
標準GMP開発ヘッダの`gmpxx.h`と`libgmpxx`も必要である。
符号付き128bit版の入力上限は変更しない。

```
g++ -std=c++17 -O2 -pthread -DAS4_BIG_RESIDUAL -I/tmp/as4-singular/usr/include code/first_I_factored_field_padic.cpp /tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0 -lgmpxx -lgmp -o work/solve_field_big
LD_LIBRARY_PATH=/tmp/as4-singular/usr/lib/x86_64-linux-gnu .venv/bin/python code/test_factored_field_padic_controls.py --big-residual
```

GMP版は入力・整数残差4096bitを検査し、600秒・4096桁・数体次数64・選択列500・入力1000000項・core5000・全component6000・front1000を保持する。
元710源を`first_I_quadratic_integer_profile.py`で数体へ直接評価し、整数定数だけで払う。
`first_I_quadratic_sparse_sources.py`の二次RREFや`first_I_quadratic_candidate_sources.py`を使う場合は、全追加二次式の元源への厳密な写像を保存する。
後者は既存候補のgeneric GB証明を特殊化せず、各数体で元二次式spanを毎回正確に検査する。
復元後は`verify_first_I_quadratic_scalar_poles.py --from-native <入力ディレクトリ>`で写像と全定数を戻し、元binaryの独立直接評価による全495成分を採用条件とする。
探索用巨大JSON、native入力、コンパイル済み実行物はworkに置き、bundleには再生成可能なコード・固定入力・採用した元重み証明書を保持する。

`-DAS4_PARALLEL_RESIDUAL`を加える版は、選択された残差行を四workerへ分割する。
各GMP出力セルは一workerだけが書き、元係数とdigitは読み取り専用である。
時間、項数、数体次数、桁数等のゲートは同じである。
`code/test_factored_field_padic_controls.py --big-residual --parallel-residual`は四つの非空行bucketを全て使う正例と、選択外第五行・CRTの二種類の実改変を検査する。

## theta整数表示と非展開Fq行列

`code/first_I_theta_field_padic.cpp`の標準版はGMP、`-DAS4_THETA_SIGNED128`版は元の110bit入力・124bit残差を検査する。
`-DAS4_EXTENSION_MATRICES`は別の行列方式で、展開Fp行列を一切作らず、各Fp^e上のn正方行列を反転する。
全因子を合わせたn*n*deg(g)係数を25000000以下へ制限する。
`-DAS4_AGGREGATE_FIELDS`はこの方式専用で、各Fq次数64、全体次数128、残差200000cell、選択列500、入力1000000項、600秒・4096桁の明示予算を持つ。
元の展開Fpドライバの6000行上限や次数64を引き上げて同じ計算を再起動するものではない。
証明と採用条件は`THETA_INTEGER_PRESENTATION.md`。

残差152bitのC2/F38には固定幅256bit版`-DAS4_THETA_FIXED256`を使う。
入力230bit、残差252bit、L1加算の226bit前後検査を行い、固定幅演算での溢れを防ぐ。
Boost1.74のheaderだけを/tmp/as4-boostへ展開した。システム設定は変更していない。
取得元は https://deb.debian.org/debian/pool/main/b/boost1.74/libboost1.74-dev_1.74.0+ds1-21_amd64.deb 、
9507888bytes、SHA256 `ba14fe04d7f138f874bd3ab3a20c4fd1e9f654e271449b8f3e48d20f942dbb93`。
`dpkg-deb -x <deb> /tmp/as4-boost`で再現でき、`AS4_BOOST_INCLUDE`で別のheader位置を指定できる。

```
.venv/bin/python code/test_theta_field_padic_controls.py --fixed256 --extension-matrices --aggregate-fields
.venv/bin/python code/first_I_theta_profile.py --pole C2 --curve 38 --aggregate-fields
.venv/bin/python code/first_I_theta_export.py work/first_I_theta_C2_F38/theta_sources.json work/first_I_theta_C2_F38_fq --extension-matrices --aggregate-fields
LD_LIBRARY_PATH=/tmp/as4-singular/usr/lib/x86_64-linux-gnu timeout 720s work/first_I_theta_controls_fixed256_fq_aggregate/solve work/first_I_theta_C2_F38_fq/native
```

末尾の本計算は現時点で未完。元RAW495行の別検算を通るまでAS排除を主張しない。

## 共有分母の同時復元

first_I_shared_denominator.hppのLLLは候補探索だけに使い、全重みと元全行を採用条件に保つ。追加依存は既存FLINTのfmpz_lllである。

```
.venv/bin/python code/test_theta_field_padic_controls.py --fixed256 --extension-matrices --aggregate-fields --residual192 --shared-denominator
LD_LIBRARY_PATH=/tmp/as4-singular/usr/lib/x86_64-linux-gnu timeout 720s work/first_I_theta_controls_fixed256_fq_aggregate_res192_shared/solve work/first_I_theta_C2_F38_fq/native
```

入力の600秒は反復探索のゲート、外側720秒は全過程の強制上限である。最後の全行検算・出力にかかった実時間もnative_statusに記録し、600秒未満と偽って報告しない。

## 原始四乗根の有理数上の消去に使う Singular 4.4.1

零交換子の正次元基点では、検証器が Singular の版、元の全イデアル列の剰余、終了コードを検査する。この再計算は Debian 13 amd64、Python 3.12 の環境で行った。次を as4 のルートで実行すると、固定済み8パッケージを作業用の一時ディレクトリに展開し、五射影のうち最初の排除を再現できる。[パッケージ名と SHA-256](../experiments/checkpoint_2307/2288_clean_singular_packages.json)

```sh
set -e
cas_stage=$(mktemp -d)
python3 - "$cas_stage" <<'PY'
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from urllib.request import urlopen

dest = Path(sys.argv[1])
manifest = Path("research/experiments/checkpoint_2307/2288_clean_singular_packages.json")
pins = json.loads(manifest.read_text())
pool = {"libcdd0t64": "c/cddlib", "libflint19": "f/flint",
        "libgf2x3": "g/gf2x", "libntl44": "n/ntl"}
for package in pins["packages"]:
    name = package["file"]
    directory = pool.get(name.split("_", 1)[0], "s/singular")
    with urlopen(pins["source"] + directory + "/" + name, timeout=90) as response:
        data = response.read()
    if hashlib.sha256(data).hexdigest() != package["sha256"]:
        raise ValueError(f"SHA-256 mismatch for {name}")
    path = dest / name
    path.write_bytes(data)
    subprocess.run(["dpkg-deb", "-x", path, dest / "root"], check=True)
PY
export AS4_SINGULAR="$cas_stage/root/usr/bin/Singular"
.venv/bin/python code/verify_scalar_quarter_zero_commutators_line_binary_ranktwo_excluded.py
```

同じ環境で `verify_scalar_quarter_zero_commutators_line_Q01_excluded.py` と `Q02_excluded`、`Q10_candidate_reduction` と `Q10_complete`、`Q11_open_complete`・`Q11_boundary_excluded`・`Q11_complete` を実行する。略記にも同じ `code/verify_scalar_quarter_zero_commutators_line_` と `.py` を付ける。五つの射影の網羅性は `verify_scalar_quarter_zero_commutators_line_projection_geometry.py`、最後の統合は `verify_scalar_quarter_zero_commutators_positive_base_complete.py` で確認する。
