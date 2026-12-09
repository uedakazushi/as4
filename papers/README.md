# 論文の読み方と組版

2026-12-09 / 研究第509版（分類本体477・モジュライ稿31）・編集運用版31。日本語 LuaLaTeX の未投稿原稿。
研究の目標・確実性・次の課題は [研究方針](../research/plan_ja.tex)、実際に確認した範囲は [VALIDATION](../research/VALIDATION.md) を参照する。

有限射影自己同型の開部では中山の特性多項式が局所定数で、正次元部分の被覆は六トーラスと四単冪群で足りる。位数5・10の四単根型の全通常像は35・44の相対成分に分解した。
CY 一交換子の二重分裂射影の通常像を六成分に分解した。混合階数5の半単純補面の三支持は一つの十八次元因子で、含有成分は釣合い族に限られる。原始四乗根二重平面の非交換割線で三成分、単一平方項 Ore 族で一成分を認定した。
分類六稿による有限係数表示から、独立モジュライ稿は関係空間の全277成分を決定する。先行文献に対する個別の同定状況は下記の比較ノートを参照する。

## まず主論文を読む

[as4.tex](as4.tex) が本文のある主論文である。対象は標数零の代数閉体上、連結局所有限・次数一生成、大域次元4、Hilbert級数 `(1-t)^(-4)` のAS正則代数。

主定理は、任意の対象が **中山自己同型の四乗がスカラーとなる対象の、一回の次数付き自己同型twist** として得られるという帰着である。七型・38参照の全許容係数による表示と、関係六平面の比較による全同型を精密な分類定理にまとめる。38は同型類や既約成分の数ではない。有限係数表示から関係平面の可構成性も導く。

Introductionは、既知の有限位数化、三次元分類、四次元の構成・部分分類、変形量子化、モジュライ研究との仮定・結論の違いを比較する。一次資料の版・参照箇所・未確認点は [文献比較](../research/literature/CURRENT_COMPARISONS.md) にある。

## 詳しい証明を探す

| 接頭字 | 原稿と生成PDF | 入力する結果・探す内容 |
|---|---|---|
| なし | [as4.tex](as4.tex) → `build/as4.pdf` | 短い構造定理、明示的な全体被覆、全同型、可構成性、共通係数表示 |
| S | [as4-spectra.tex](as4-spectra.tex) → `build/as4-spectra.pdf` | 中山スペクトルの有限下降、標準単冪解除、復元と中央化群、共通の正則性補題 |
| C | [as4-calabi-yau.tex](as4-calabi-yau.tex) → `build/as4-calabi-yau.pdf` | 中山が恒等の層。純交換子数から [統合定理](../research/proofs/CY_COMPLETE.tex) の表を引く |
| N | [as4-scalar-minus.tex](as4-scalar-minus.tex) → `build/as4-scalar-minus.pdf` | 中山が負恒等の層。交換子数・混合階数・Jordan型から [終端表](../research/proofs/SCALAR_MINUS_TERMINAL_COVER.tex) を引く |
| Q | [as4-scalar-quarter.tex](as4-scalar-quarter.tex) → `build/as4-scalar-quarter.pdf` | 中山が原始四乗根スカラーの層。[非空基点の分類表](../research/proofs/SCALAR_QUARTER_NONEMPTY_AND_THREE_BASE_SPECTRA.tex) と [空基点の排除](../research/proofs/SCALAR_QUARTER_ALL_BASES_COMPLETE.tex) を入口とする |
| F | [finite_cubic_pfaffian_ja.tex](finite_cubic_pfaffian_ja.tex) → `build/finite_cubic_pfaffian_ja.pdf` | 第一形式の必要式、有限三次被覆、Pfaffian降下と全閉係数。冒頭で射影と固定入力を定義する |

証明の正本は各原稿が読み込む [research/proofs](../research/proofs/) にあり、同じ証明を複数稿へ複製しない。所属は [series.json](series.json) と各原稿の実際の `input` で決まる。PDF内の S・C・N・Q・F は定理・節の番号の一部であり、参照先の稿を示す。

六稿の主張には依存の方向がある。Sのスペクトル帰着は各終端の十分性を代替せず、C・N・Qの分類とFの第一形式が主論文へ入力される。QとFの相互引用は、指定された共通核・正則な種点・境界の分類・一般のKoszul判定補題に限って用いる。各稿の序論で使用する局所結果を明示し、主論文の全体分類をその入力の証明へ戻さない。Qの巡回核は二正規化チャート上の自由直和因子、独立な正則種は候補全消去を使わない六関係と11イデアルの証明として分離した。Fの二対合判定にはFrobenius性・中山条件を仮定しないが、六つの全次数コロンと完全対合を要する。定理単位の確認範囲は検証記録で区別する。

融合積については、主論文の [認識と障害](sections/as4-consequences.tex) が相互零積との同値・必要な二次接合元数・非共有二平方の全有限チャートの非平坦性を扱う。Sの [共通構成](sections/spectra-opening.tex) は三次両族と負三重四次五行について、三次元因子から全許容係数の正則性を導く。通常の融合積の存在と、正則性を導く左右自由融合積の条件を分けて読む。

[nonkoszul_frobenius_ja.tex](nonkoszul_frobenius_ja.tex) は二次Frobenius代数の非Koszul例を扱う独立稿である。分類シリーズの参照番号や証明の所有には混ぜない。 この独立稿のgraded symmetric例はBILN v1 Question2.12への既存の肯定例である。モジュライ稿の階数5境界例は通常の対称Frobeniusで中山作用が異なるため、別例として扱い、同じ本文は複製しない。

[as4-moduli.tex](as4-moduli.tex) は通常同型に関する全277成分の独立稿である。冒頭の [全体定理](../research/proofs/MODULI_COMPLETE.tex) は分類六稿の可構成性・全係数の正則性・同型と自己同型の計算を入力とする。全関係閉包の分解・各成分の局所認定はこの独立稿で証明する。一般族と商次元の成分表は末尾にある。

## 組版する

先行研究比較の入口は主稿序論の `sec:ingalls-comparison` です。Ingalls v1との規約・被覆・位数の比較と、一般Hopf cocycle同値の文献を統合しています。主稿の `prop:ingalls-f71-f72-regular` は二つの未認証正規形の同型とAS正則性を証明し、Sの局所Koszul filtrationだけを使います。モジュライ稿は同じ必要条件スキームでの91族と277成分、Q/Vの全係数分離、三周期Ore族の枝、開性定理の依存を比較します。文献の確認範囲は [CURRENT_COMPARISONS](../research/literature/CURRENT_COMPARISONS.md)、今回の計算・論理点検・組版は [VALIDATION](../research/VALIDATION.md) にあります。

リポジトリ直下で実行する。LuaLaTeX、latexmk、日本語フォント、Python 3 が必要で、設定はルートの `.latexmkrc`・`.vscode/` と `common.tex` にある。

```sh
# 六稿を相互参照が安定するまで組版
python3 code/build_pdfs.py --only as4

# モジュライ稿だけ
python3 code/build_pdfs.py --only as4-moduli

# 方針・研究ノート・独立二稿を含む十文書
python3 code/build_pdfs.py

# input・証明分担・label・引用・現行ソースのdigestを確認
python3 code/verify_paper_series.py

# 固定証明入力に対する組版・公表文言の規則を照合
texlua papers/proof_rewrite.lua --check
```

六稿のうち一稿を指定しても、外部参照を解決するため六稿すべてを組版する。PDFとSyncTeXは `build/` に出力する。PDF同士のリンクを使うときは六ファイルを同じディレクトリに置き、ファイル名を保つ。外部PDFリンクの実行可否はPDFビューアの対応にも依存する。

静的なソース検査、TeXの組版、表示の確認、数学の証明点検、有限計算の再実行は別の確認である。上の二つの組版コマンドは数学検証や大容量データの取得を行わない。必要な固定証拠だけを [assetsの手順](../assets/README.md) で選び、各証明・検証器が指定する入力を使う。非公開の固定資産について、第三者の取得が可能であるとは仮定しない。

## 編集するとき

論文の仮定・結論・証明は現在の数学として書く。「未完」「次に調べる」などの研究進度を定理の主張に混ぜない。必要な局所的帰着は残し、その後の完成先への案内は証明の外に置く。固定入力を参照する証明源を変えるときは、元の計算内容・生成時の来歴・現在の本文の対応を検査してから保存する。

### 固定証明入力と公表本文

一部の証明ファイルは計算証明書や他研究の固定入力でもある。その原文を保ったまま公表用に整える箇所は、次の明示的な編集規則を本文と一緒に管理する。公表本文は、各原稿の入力とこれらの規則を合わせたものとして読む。

| ファイル | 役割と検査 |
|---|---|
| [proof_layout.lua](proof_layout.lua) | 56証明源・89箇所の行分割、表示数式、長い識別子、小見出し。印字されるトークンを保持する。 |
| [proof_scope_rules.json](proof_scope_rules.json)・[proof_scope.lua](proof_scope.lua) | 113証明源・121箇所の原文と公表用文言、編集理由。旧い全体の進捗表現を各節の適用範囲に改める。数式と参照を機械照合し、対象・局所化・例外・未判定範囲は別に内容を点検した。 |
| [proof_rewrite.lua](proof_rewrite.lua) | 原文が一意に一致し、両編集層の対象が重ならず、読み込んだファイルの各規則が一回だけ適用されることを検査する。欠落や不一致では組版を停止する。 |

処理順は行分割・表示調整、適用範囲の文言、LuaTeX-jaである。`common.tex` が読み込み、全稿の通常ビルドでも原文一致と適用回数を検査する。LuaTeX付属の `lualibs` を用いる。個別の静的検査は `texlua papers/proof_layout.lua --check` と `texlua papers/proof_scope.lua --check`。数式トークンの保持は文言の数学的な同値性を証明するものではないため、後者では原文と置換後を全件読んで確認した。

新たな仮定・補題・証明の訂正はこの文言層で隠さず、証明の正本と利用側を更新する。固定入力が変われば、必要な元計算を再実行し、利用側の照合を通してから新しい証拠を採用する。共通入力の三証明源の点検、固定証明書の検証、他研究の旧本文を同一bytesで復元する方法、および現行の融合積節と二つの新しい係数検算の確認範囲は [VALIDATION](../research/VALIDATION.md) に記す。

著者欄、公表・投稿先、配布する計算資産の範囲は別途決定する事項である。通常の編集・mainへの保存から、著者の合意や投稿済み状態を推定しない。PDF・組版中間生成物はGitで追跡しない。
