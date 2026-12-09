# 作業用ディレクトリの日本語LuaLaTeX

## 現行の証明内見出し互換性（2026-12-01）

利用者提供のMac上の実行ログで、TeX Live 2026（LuaHBTeX 1.24.0、latexmk 4.88）の回帰試験2回と全五文書の組版成功を確認した。方針2回、ノート3回、主稿3回、有限三次稿3回、非Koszul稿2回で参照安定。PDF全頁の表示・行幅超過は未確認。

証明内の段落見出しを common.tex で局所的なrun-in見出しに切替え、固定証明のbytesを保持した。TeX Live 2025/dev（LuaHBTeX 1.18.0、LaTeX2e 2024-11-01 patch 2）で make tex-proof-smoke 相当のlatexmkコマンドが成功し、1頁の表示・参照・QED・証明外のparagraph復元を確認。修正時点では旧エラー全文は未取得だったが、上記の利用者ログで2026の全稿組版を確認した。

移管時の記録では TeX Live 2026 が証明中の段落見出しで停止した。実際の固定証明の例は `research/proofs/SCALAR_MINUS_ZERO_SIMPLE_TWELVE_COMPLETE.tex` の7行目（proof冒頭のparagraph）。エラー全文は残っておらず、原因の確定ではなく、報告された構造を回避する修正である。`amsthm` の proof はリスト型の環境であり、証明を節見出しから開始する際の衝突が知られている。証明中の paragraph は番号付き節としてではなく、本文内の太字の小見出しとして扱う。星・任意の短見出し引数も受け取り、表示は長見出しを用いる。証明外では既存の節見出しに戻る。共通プリアンブルを利用する主稿・詳論・非Koszul稿・研究ノートに同じ処置が及ぶ。固定 proof inputs の変更はない。

```sh
make tex-proof-smoke
python3 code/build_pdfs.py
```

回帰試験は `scripts/tex-proof-smoke.tex`。証明冒頭、数式直後、星付き・任意引数、enumerate、qedhere、相互参照、証明外のparagraph復元を確認する。TeX Live 2026の五文書の組版・参照安定は確認済み。版面確認は別途行う。今回の環境はシステムfmtの場所を `TEXFORMATS=/var/lib/texmf/web2c/luahbtex:` で明示して試験した。これは当該環境固有の指定で、repoの通常設定に追加しない。

## 既存の組版環境記録

2026-11-10 JST。ホストのTeX Live 2025/devは日本語クラスとluaotfloadが不足していた。
システム設定を変更せず、公式Debianパッケージを`dpkg-deb -x`で`/tmp/as4-texmf`へ展開した。

| 取得元 | SHA-256 |
|---|---|
| https://deb.debian.org/debian/pool/main/t/texlive-lang/texlive-lang-japanese_2024.20250309-1_all.deb | 80dbfdc745a40dc51138e5da05ed4bb409683f333da4f8614e0770f5810d3916 |
| https://deb.debian.org/debian/pool/main/t/texlive-base/texlive-luatex_2024.20250309-1_all.deb | c6601d6856af0b9cd25c64fcdab4a219a6ce7fd7a37724f532305add28fc72ff |

再生成は、この二パッケージを同じディレクトリへ展開し、次を実行する。

```
TEXMFHOME=/tmp/as4-texmf/usr/share/texlive/texmf-dist .venv/bin/python code/build_pdfs.py --only research/plan_ja research/notes_ja papers/finite_cubic_pfaffian_ja papers/as4
TEXMFHOME=/tmp/as4-texmf/usr/share/texlive/texmf-dist .venv/bin/python scripts/build_checkpoint_pdf.py
```

配布用の第一形式原稿は日付付きファイル名、表紙の作成日時(JST)とファイル名を持つ。
`build/dated/BUILD_MANIFEST.json`に現行本文の入力ハッシュとPDFハッシュを記録する。
bundle作成時にこれらを照合し、古いPDFの混入を拒否する。
LuaLaTeXの参照安定性の検査は組版上の検証であり、数学の完全性や独立査読ではない。
