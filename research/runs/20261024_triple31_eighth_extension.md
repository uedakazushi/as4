# 半単純三重八乗根境界の正則拡大

前push fc32c67996378437b0fa5e13111aa3a8cd3cb86b、22:27:30 UTC確認。

normalからregularを無条件に推論する経路は不採用。Rogalskiのsurveyの簡略な記述を追うと、引用先Rogalski–Zhang1101.1998 Lemma1.1はregularを、Corollary1.2はdomainを仮定する。
双対の有限次元Frobenius部分代数からKoszul性を自動降下させる方法も未証明で使用しない。

別の既知分類1806.06829はHilbert仮定がなく、非退化かつ多項式増大から三次元AS正則性を得る。これを使ってLBSV96の正規拡大判定の全仮定を満たした。
全g∈ker(theta+a²I)の存在、t正則性、全同型条件c²Pg=lambda gprimeを証明。
追加検証57 PASS、make checkとdiff check PASS。PDF再構築を実行。

次: 非半単純境界の退化支持排除、各三次元基底の射影固有空間軌道。

三PDF構築PASS。新節95–96頁の数式と参照を視認。新規overfullなし（既存の一箇所のみ）。
