#pragma once
#include "7205_exact_R15_determinant.hpp"
// A is m by (m+1), with nonsingular first m columns over Frac(R).
// Bareiss elimination is shared across ALL cofactors. Every division is exact in R.
inline std::vector<RatUnit> exact_rectangular_source_kernel_R(std::vector<std::vector<RatUnit>> A){
 size_t m=A.size();if(!m)throw std::runtime_error("empty source kernel frame");for(auto&row:A)if(row.size()!=m+1)throw std::runtime_error("rectangular source kernel frame");RatUnit previous=rational_constant("1");
 for(size_t k=0;k+1<m;k++){size_t row=k;while(row<m&&!nonzero(A[row][k]))row++;if(row==m)throw std::runtime_error("singular selected first-m source frame");if(row!=k)std::swap(A[row],A[k]);RatUnit pivot=A[k][k];for(size_t i=k+1;i<m;i++){for(size_t j=k+1;j<=m;j++){RatUnit numerator=add_or_subtract(multiply(pivot,A[i][j]),multiply(A[i][k],A[k][j]),true);A[i][j]=exact_quotient_R(numerator,previous);}A[i][k]=RatUnit();}previous=std::move(pivot);}
 if(!nonzero(A[m-1][m-1]))throw std::runtime_error("singular final selected source frame");std::vector<RatUnit>ell(m+1);ell[m]=A[m-1][m-1];for(size_t ii=m;ii>0;ii--){size_t i=ii-1;RatUnit sum;for(size_t j=i+1;j<=m;j++)sum=add_or_subtract(sum,multiply(A[i][j],ell[j]),false);ell[i]=exact_quotient_R(negate(sum),A[i][i]);}return ell;
}
