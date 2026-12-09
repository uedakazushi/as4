# 半単純化帰着の本文監査

2026-11-09 JST / v1。固定入力main: `18df2e416d3d79c54fc526dec3425c5a0da4fef0`。

対象は `research/proofs/UNIPOTENT_UNTWIST.tex` の **thm:unipotent-untwistのみ**。同ファイル後半のprincipal Jordan層、全20候補次元、全CY統合定理を今回一括監査したとはしない。

## 点検した論理

1. 標数零、四生成元、二次関係、14641解消の対象でν=SG。関係空間はν tensor2の不変部分空間なので、その乗法的Jordan分解S tensor2、G tensor2でも不変。
2. N=logGは生成空間上で冪零。exp(tN)の関係保存は整数tで成立する多項式恒等式から従う。H=G^(1/4)は単冪自己同型。無限次元の対数の収束を仮定しない。
3. top直線への単冪作用は恒等。hdet(H)=1はここから出て、通常のdetとhdetの一般的一致を仮定しない。
4. 右twist u*v=uH^(deg u)(v)、Phi=H^3 tensor H^2 tensor H tensor I、T_C=(C tensor I^3)tauとするとT_SG Phi=Phi H^(tensor4) T_S。関係空間は(id tensor H^-1)R_Bであり原稿と整合。
5. twistは線型解消・Hilbert級数・Frobenius双対性を保つ。Mori–Smith Thm5.5の非noetherian版とも整合。B=A^(H^-1)の中山はS。逆構成では中山S=ν_Bの中心性（Cor4.9）により任意のG∈Aut_gr(B)とSが可換し、SGの半単純部分と単冪部分はS,Gである。逆のB^HでSGを回復。
6. graded同型はcanonical中山とJordan分解を絡め、一意な単冪四乗根も絡める。従って組(B,G)の同型との両方向対応、Aut_gr(A)=C_Aut_gr(B)(G)が成り立つ。

## 状態と限界

上の一般証明を本文監査し、研究ノートに同型類・中央化群への帰結を整理した。人間による外部査読や形式検証ではない。原稿後半の有限計算の再実行状態はCURRENT_VALIDATIONに別記する。

既存の C-UNIPOTENT-UNTWIST は一般定理とprincipal Jordanの主張を一つに束ねているため、これを丸ごと監査済みに昇格させない。今回の一般帰着の監査は別の主張IDに分離する。

これは代数閉標数零体上の対象・同型のgroupoidの帰着。一般のtwisting system、任意基底上の相対stack同値、全CY化、全AS正則Z-algebraの分類は未主張。Aut_gr(B)内単冪共役をGL4のJordan型で代用しない。

## 一次文献

- Mori–Smith, *m-Koszul Artin-Schelter regular algebras*, [arXiv:1502.06015v1](https://arxiv.org/pdf/1502.06015), Thm3.2/3.3（top直線とAut/hdet）、Cor4.9（中山の中心性）、Thm5.5（twistと中山）。訂正の書誌・hdet規約はreferences.texのMScorrを併用。
- 本整理の新規性は未確認。既知一般論からの帰着として扱い、独立の新定理と宣伝しない。
