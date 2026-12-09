# 現在の検証範囲

2026-11-09 JST / v3。原稿の証明、本文監査、有限計算、実行制御、組版を区別する。
固定入力mainは `18df2e416d3d79c54fc526dec3425c5a0da4fef0`。この評価に必要なソース・入力・証明書を取得し、変更前の取得ファイルのGit blob SHAを照合した。全履歴・全計算資産を一括取得した検証ではない。

## 本文と文献

- `UNIPOTENT_UNTWIST.tex` の一般定理 `thm:unipotent-untwist` を本文監査。単冪根の関係保存、top作用とhdet、右twistの規約、関係空間、自然な逆対応、自己同型中央化群を確認した。詳細は `SEMISIMPLE_REDUCTION.md`。後半の全Jordan分類や外部査読を完了したとはしない。
- BILN v1 Proposition 5.1の一般成分判定に対する尖点の反例を直接確認し、ノートへ統合した。個別族の成分結論を一括して否定しない。
- Pym、Mori–Smith、BSW、Bhatoy–Ingalls、BILNの適用範囲を一次資料と比較した。確認箇所とMori–Smith訂正本文の取得制約は `research/literature/CURRENT_COMPARISONS.md` に記す。優先権の網羅的確認は未完了。

## 実行済みの有限検証

| コマンド・対象 | 確認できた範囲 |
|---|---|
| `python3 code/verify_finite_cubic_descent.py` | PASS。巡回基底の行列式、左右逆行列、元Q15との1170係数恒等式、改変入力の拒否。保存証明書の入力hashが末尾LF一つ分ずれていた点を、固定Git blobの実バイト列に訂正。入力と数学的内容は変更していない。 |
| `python3 code/verify_frobenius_witness.py` | PASS。Z[1/2]上の12規則・35重なり、次元(1,4,6,4,1,0)、積対合、41項barサイクル・52項汎関数の値−32。標数2以外の非Koszul性を支える。 |
| `python3 code/verify_frobenius_witness.py --full-tor` | PASS。有理数上でbar微分階数(0,56,568,966)、dim Tor(4,5)=2。任意標数で次元2と主張する検証ではない。 |
| `.venv/bin/python code/verify_unipotent_untwist.py` | PASS。5 Jordan型×4スカラーの20候補次元、principal層のスカラー排除とPBW先頭テンソル。一般twist定理の形式検証ではない。 |

有限三次降下の詳細は `FINITE_CUBIC_DESCENT.md`。今回改めて実行していない既存監査は、本版の再実行として数えない。

## 検証器と実行制御

- `python3 scripts/check_project.py`：PASS、次課題 `CY-CLASSIFICATION-003`、必要パス・課題別検証の契約に整合。
- `python3 scripts/test_research_cycle.py` と `python3 scripts/test_research_progress.py`：20件＋21件、計41件PASS。fake Codexと一時Gitを用いる回帰試験であり、実モデルによる次の研究課題は起動していない。
- `planned` の自動起動を禁止し、明示的なready変更後だけ実行する。課題別検証の削除による迂回、検証失敗・timeout時の未検証WIP、進捗ゲート、main単一writer、remote検査を含む。
- CY被覆検証器を旧互換入口・旧連続区間から現行正本の主題別抽出へ修正。正本が選ぶ依存173件と既存CY証明書の集合が完全一致することを確認。欠落proof/certの集約診断等を一時fixtureで確認。これは参照・来歴の回帰確認であり、173証明の独立監査ではない。`verify_cy_complete.py` のmain全体とCY証明書の再生成は未実行。

## 組版

`python3 code/build_pdfs.py --only research/plan_ja research/notes_ja` をLuaLaTeXで実行し、両文書の参照が安定した。使用環境はLuaHBTeX 1.17.0 / TeX Live 2023、LuaTeX-ja、原ノ味フォント。`common.tex` はIPAexが存在する環境では従来のフォントを使い、存在しない環境では原ノ味を使う。

最終PDFは研究方針7頁、研究ノート30頁。最終ログに未定義参照・未定義引用・重複ラベル・overfull/underfull・欠落文字の診断なし。PDFの読み取りとページ数を確認した。全頁の縮小画像、方針の構造帰着・評価表・最終参考文献頁、ノートの非Koszul条件・半単純化・尖点反例を拡大表示で点検した。全頁の数学的な校正完了を意味しない。

- `research/plan_ja.pdf` SHA-256: `8b929d4c91ecbd29ecedf8fcceab6ad29b5d44d538711d8680a0307bf87d6e93`
- `research/notes_ja.pdf` SHA-256: `c71d6156bf6719ddc92bb2d558252d32037aaeeda3acbdfcd2911c228cfedab1`

## 未実行・未確定

広範な `make verify`、全CY依存の独立監査、第一形式rank0の再実行、Q15必要性の親証明書、一般十八切断の巨大証明書、公表用三原稿の再組版は今回実行していない。全AS4分類、一般有限Koszul判定、新規性・優先権の網羅的確認、外部査読は未完了。

リポジトリを現在の再開単位として更新する。ZIPは今回作成していない。Git上の保存はpush後のmain先端を別途確認し、未送信の内容を送信済みと報告しない。
