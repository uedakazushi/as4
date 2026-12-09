# 正則拡大 — 著者自己点検、独立監査 pending

- 原典 `https://arxiv.org/pdf/1806.06829`、Theorems 1.6,1.7（PDF5–6頁）を読んだ。以前の `1806.06844` のHilbert級数固定分類とは別である。
- 関係階数3の全非退化候補のうち、多項式Hilbert級数かつKoszulでないP9–P14、T19–T21の級数は三種類にまとまる。三分母は0で正、2/3で負、分子は正。残りP1–P8、T1–T18はKoszulかつHilbert=(1-z)^-3。
- Frobenius性は本稿の非退化収縮から導く。既知一覧の「exact」を未定義のままAS正則性と置換していない。
- 原典 `https://sites.math.washington.edu/~smith/Research/Central-extns.pdf`、Theorem2.6/Corollary2.7（PDF8–9頁）を読んだ。仮定はnormal, 1-regular, σの存在、商のKoszul/AS3、三次syzygy射影全射である。
- 先に商BのAS3を示すので循環論法にならない。1-regularは純粋関係の独立性と可逆混合グラフから。全射は∂_t wの射影=fから。t全正則やdomainを仮定していない。
- 同型は中山の異なる固有空間によりdiag(P,c)。テンソルのt一つの成分と三つの成分の比較から係数はc²となる。
- 自己同型群は方程式付きの群として完全に記述している。各Bでの射影軌道の明示正規形はまだ未展開であり、全AS4分類と混同しない。
- 有限検証は三Hilbert分母、追加項のある量子全族の四重なり、全flattening所属と同型のc²指数。文献の全分類やホモロジー定理をPythonで形式検証したという主張ではない。

検証57 PASS。新証明の独立監査と新規性調査はpending。
