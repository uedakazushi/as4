# 四重四乗根のJordan型(3,1)

前pushd6623580a58ea71a3067e63123fbe1d26a54d9e1、23:17:45 UTCにremote確認。

全四固有値で最高重みflatteningを調べた。λ=±iでは、c13!=0を八minorで排除し、c11=0を指数増大商で排除。
残る通常域はPBW量子多項式変形で、Schur条件は九係数の線型消去と一つの積になる。
全中心化群のt/x0およびz/t混合で二係数を除き、残る有効一パラメータ作用で各λの全対象をk³⊔(k×k*)へ分類。
全同型と自己同型群まで記述。検証62は全テンソル作用を含めPASS。

λ1の探索では、c12!=0のSchur条件を部分消去済み（work/quadruple31_pbw_solution_1.json）。
最高重みの退化枝c12=0,c14!=0,c16=±ic14ではrank5の固定ブロックを使って残余rank1条件へ帰着。
対角零の行は全て零となることから多数の係数を消去でき、残余は00,30の二座標だけ（work/quadruple31_exception_rank_one.json）。
この退化枝を排除したとはまだ主張しない。λ−1も未分類。

初回検証器の最後のassertは展開形と因数分解形の構造比較で失敗し、両辺を展開して再確認した。
独立監査pending。全AS4分類は未完了。

三PDF再構築PASS。原稿103–104頁を視認。新規overfullなし、make checkとdiff check PASS。
