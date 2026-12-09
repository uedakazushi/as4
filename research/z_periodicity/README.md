# AS4 Z-algebraの周期性

2026-11-12 / v2。再開時は **research/plan_ja.tex（またはPDF）** を最初に読む。

## 結論

標数零の代数閉体上、全生成空間4次元、行Hilbert級数 `(1-t)^(-4)`、有限最小線型解消14641型のquadratic AS-regular Z-algebraも、全て1周期的ではない。左右noetherianな明示反例がある。標準14641型は4周期的であり、最小周期1,2,4は全て実現する。二周期の正則な平坦族は、1周期的な特殊点と非1周期的な一般点を持つ。

現行の全証明は `papers/as4_z_periodicity_ja.tex` にある。研究上の注意と検証範囲は `research/notes_ja.tex`、再現計算は `code/` を参照する。文献の識別子と参照箇所は論文末尾に収録した。

2026-10-28の保存原稿に由来する内容を再点検し、有限計算を独立に再実装した。本版で初めて反例を発見したとの主張はしない。第三者査読、形式検証、先行研究上の新規性の確定は未実施。既存as4全体のgraded分類の証明を監査したものでも、全体の自動実行キューを変更したものでもない。

## 再現

Python 3.10以上（本版の実行環境3.13.5）、SymPy 1.14.0を使用する。

```sh
python -m pip install -r requirements.txt
python code/verify_periodicity.py
python code/verify_period4.py
```

両スクリプトは厳密な有限恒等式を検査し、失敗時に例外で停止する。正常時はJSONを出力する。一般のホモロジー論、点配置の全被覆、射影群の論証等は本文にあり、コードのPASSだけで代用しない。

組版にはLuaLaTeX、latexmk、LuaTeX-ja、Harano Ajiフォントを含むTeX Liveが必要である。このディレクトリをrootとして

```sh
bash build.sh
```

を実行すると、3文書を組版して各ソースの隣にPDFを置く。中間物は `.build/` に入り、配布bundleやGitには含めない。GitHub Actionsは使用しない。

## 構成・保存

- `research/plan_ja.*`：現在の方針、到達点、次の着手方法、一般原則とLibrary保存許可。
- `research/notes_ja.*`：検証の論理、分類上の注意、文献確認の範囲。
- `papers/as4_z_periodicity_ja.*`：一般4周期性、二周期族と四周期例の統合原稿。
- `common.tex`, `code/`, `requirements.txt`, `build.sh`：組版と厳密計算の最小依存。
- `validation/`：本版で実行した検証の結果と範囲。大量の再生成可能な出力は収録しない。

GitHubでは `research/z_periodicity/` 以下のソースを保存する。PDFはGitで追跡せず、Libraryの現行bundleに含める。Library保存とGitHubへの反映は別の操作であり、結果をそれぞれ確認する。旧原稿・旧bundle・外部論文PDF・変更履歴・キャッシュを同梱しない。既存Libraryファイルは削除しない。
