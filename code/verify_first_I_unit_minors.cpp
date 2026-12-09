#include <flint/fmpz.h>
#include <flint/nmod_poly_mat.h>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <set>
#include <stdexcept>
#include <vector>

// Recompute both polynomial determinants from the28 integer generators.
// No numerical pivot selection or discovery trace is read here.
using U = uint32_t;
U r32(std::ifstream& f) {
    U v; f.read(reinterpret_cast<char*>(&v), 4);
    if (!f) throw std::runtime_error("truncated binary input");
    return v;
}

int main(int argc, char** argv) {
    try {
        if (argc != 4) return 2;
        constexpr U p = 1000000007;
        nmod_poly_mat_t matrix;
        nmod_poly_mat_init(matrix, 90, 1232, p);
        std::ifstream source(argv[1], std::ios::binary);
        if (r32(source) != 0x554e4954 || r32(source) != 28 ||
            r32(source) != 43 || r32(source) != 90) return 3;
        fmpz_t coefficient;
        fmpz_init(coefficient);
        for (U i = 0; i < 28; ++i) {
            U terms = r32(source);
            std::set<std::pair<U,U>> seen;
            for (U j = 0; j < terms; ++j) {
                U a = r32(source), b = r32(source), length = r32(source);
                if (a > 46 || b > 255 || !seen.emplace(a,b).second) return 4;
                std::string text(length, 0);
                source.read(text.data(), length);
                if (!source || fmpz_set_str(coefficient, text.c_str(), 10)) return 5;
                for (U shift = 0; shift <= 43; ++shift)
                    nmod_poly_set_coeff_ui(nmod_poly_mat_entry(matrix, a+shift, 28*shift+i),
                                           b, fmpz_fdiv_ui(coefficient, p));
            }
        }
        if (source.peek() != std::char_traits<char>::eof()) return 6;
        nmod_poly_t factor, monic, quotient, remainder, determinant, boundary, linear;
        nmod_poly_init(factor,p); nmod_poly_init(monic,p);
        nmod_poly_init(quotient,p); nmod_poly_init(remainder,p);
        nmod_poly_init(determinant,p); nmod_poly_init(boundary,p);
        nmod_poly_init(linear,p);
        std::ifstream specification(argv[2]);
        for (U row = 0; row < 90; ++row) {
            U length; specification >> length;
            if (!specification || !length) return 7;
            nmod_poly_zero(factor);
            for (U j = 0; j < length; ++j) {
                std::string text; specification >> text;
                if (fmpz_set_str(coefficient, text.c_str(), 10)) return 8;
                nmod_poly_set_coeff_ui(factor, j, fmpz_fdiv_ui(coefficient,p));
            }
            if (factor->length != length) return 9;
            nmod_poly_make_monic(monic, factor);
            if (length == 1) continue;
            for (U col = 0; col < 1232; ++col) {
                auto entry = nmod_poly_mat_entry(matrix,row,col);
                nmod_poly_divrem(quotient,remainder,entry,monic);
                if (remainder->length) throw std::runtime_error("nonexact row division modp");
                nmod_poly_set(entry,quotient);
            }
        }
        nmod_poly_set_coeff_ui(linear,0,p-4);
        nmod_poly_set_coeff_ui(linear,1,1);
        nmod_poly_pow(boundary,linear,196);
        nmod_poly_shift_left(boundary,boundary,3);
        U count; specification >> count;
        if (count != 2) return 10;
        std::ofstream output(argv[3]);
        output << "{\"prime\":" << p << ",\"frames\":[";
        for (U frame = 0; frame < count; ++frame) {
            std::vector<U> columns(90);
            std::set<U> unique;
            for (auto& col : columns) {
                specification >> col;
                if (col >= 1232 || !unique.insert(col).second) return 11;
            }
            if (!specification) return 12;
            nmod_poly_mat_t square;
            nmod_poly_mat_init(square,90,90,p);
            for (U i = 0; i < 90; ++i)
                for (U j = 0; j < 90; ++j)
                    nmod_poly_set(nmod_poly_mat_entry(square,i,j),
                                  nmod_poly_mat_entry(matrix,i,columns[j]));
            nmod_poly_mat_det(determinant,square);
            if (!determinant->length) return 13;
            nmod_poly_divrem(quotient,remainder,determinant,boundary);
            if (remainder->length) return 14;
            if (frame) output << ',';
            output << "{\"det_degree_mod\":" << nmod_poly_degree(determinant)
                   << ",\"cofactor_mod_p\":[";
            for (slong i = 0; i < quotient->length; ++i)
                output << (i ? "," : "") << nmod_poly_get_coeff_ui(quotient,i);
            output << "]}";
            std::cout << "PASS fresh polynomial determinant " << frame
                      << " degree " << nmod_poly_degree(determinant) << std::endl;
            nmod_poly_mat_clear(square);
        }
        std::string trailing;
        if (specification >> trailing) return 15;
        output << "]}\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << std::endl;
        return 1;
    }
}
