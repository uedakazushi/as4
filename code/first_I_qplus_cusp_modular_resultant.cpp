// Exact evaluation and interpolation modulo the Fermat prime for the cusp certificate.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

using Polynomial = std::vector<int>;
constexpr int prime = 65537, order = 65536, block = 128;
int inverse[prime];

int product(int a, int b) {
    return std::uint64_t(a) * b % prime;
}

int power(int a, int exponent) {
    int result = 1;
    for (; exponent; exponent >>= 1) {
        if (exponent & 1) result = product(result, a);
        a = product(a, a);
    }
    return result;
}

void fourier(Polynomial& values, bool reverse = false) {
    int size = values.size();
    for (int i = 1, j = 0; i < size; ++i) {
        int bit = size / 2;
        for (; j & bit; bit /= 2) j ^= bit;
        j ^= bit;
        if (i < j) std::swap(values[i], values[j]);
    }
    int root = reverse ? inverse[3] : 3;
    for (int length = 2; length <= size; length *= 2) {
        int step = power(root, order / length);
        for (int first = 0; first < size; first += length) {
            int twiddle = 1;
            for (int j = first; j < first + length / 2; ++j) {
                int left = values[j], right = product(values[j + length / 2], twiddle);
                values[j] = (left + right) % prime;
                values[j + length / 2] = (left + prime - right) % prime;
                twiddle = product(twiddle, step);
            }
        }
    }
    if (reverse)
        for (int& value : values) value = product(value, inverse[size]);
}

int degree(const Polynomial& f, int cap) {
    while (cap >= 0 && f[cap] == 0) --cap;
    return cap;
}

int resultant(Polynomial a, Polynomial b) {
    int formal_a = a.size() - 1, formal_b = b.size() - 1;
    int n = degree(a, formal_a), m = degree(b, formal_b);
    if (n < 0 || m < 0 || (n < formal_a && m < formal_b)) return 0;
    // Preserve the homogeneous Sylvester determinant when a leading coefficient drops.
    int result = product(power(b[m], formal_a - n), power(a[n], formal_b - m));
    if ((formal_a - n) * m % 2) result = (prime - result) % prime;
    while (m > 0) {
        if (n < m) {
            if (n * m % 2) result = (prime - result) % prime;
            std::swap(n, m);
            a.swap(b);
        }
        if (m == 0) break;
        int old_n = n;
        for (int i = n; i >= m; --i) {
            int q = product(a[i], inverse[b[m]]);
            if (!q) continue;
            for (int j = 0; j < m; ++j)
                a[i-m+j] = (a[i-m+j] + prime - product(q, b[j])) % prime;
        }
        n = degree(a, m-1);
        if (n < 0) return 0;
        result = product(result, power(b[m], old_n-n));
        if (old_n * m % 2) result = (prime - result) % prime;
        a.swap(b);
        std::swap(n, m);
    }
    return product(result, power(b[0], n));
}

int main() {
    std::ios::sync_with_stdio(false);
    inverse[1] = 1;
    for (int i = 2; i < prime; ++i) inverse[i] = prime-product(prime/i, inverse[prime%i]);
    assert(power(3, order/2) == prime-1 && power(3, order) == 1);
    std::vector<Polynomial> rows;
    int n_degree[2], t_degree[2];
    for (int k = 0; k < 2; ++k) {
        std::cin >> n_degree[k] >> t_degree[k];
        for (int i = 0; i <= n_degree[k]; ++i) {
            Polynomial row(t_degree[k]+1);
            for (int& value : row) std::cin >> value;
            rows.push_back(row);
        }
    }
    assert(std::cin && n_degree[0]*t_degree[1]+n_degree[1]*t_degree[0] < order);
    Polynomial outputs(order);
    int base = 1;
    for (int off = 0; off < order/block; ++off) {
        std::vector<Polynomial> slices;
        for (const auto& row : rows) {
            Polynomial slice(block);
            int base_power = 1;
            for (int j = 0; j < int(row.size()); ++j) {
                slice[j%block] = (slice[j%block] + product(row[j], base_power)) % prime;
                base_power = product(base_power, base);
            }
            fourier(slice);
            slices.push_back(slice);
        }
        for (int j = 0; j < block; ++j) {
            Polynomial a(n_degree[0]+1), b(n_degree[1]+1);
            for (int i = 0; i <= n_degree[0]; ++i) a[i] = slices[i][j];
            for (int i = 0; i <= n_degree[1]; ++i) b[i] = slices[i+n_degree[0]+1][j];
            outputs[off + (order/block)*j] = resultant(a, b);
        }
        base = product(base, 3);
    }
    fourier(outputs, true);
    for (int x : outputs) std::cout << x << ' ';
    return 0;
}
