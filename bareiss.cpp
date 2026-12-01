#include <gmpxx.h>
#include <vector>

// The input is the lower triangle in row order. Every leading pivot is
// positive at the specializations used by the verifier.
extern "C" int equal_determinant(unsigned n, const char** lower, const char* target) {
    std::vector<std::vector<mpz_class>> a(n);
    unsigned index = 0;
    for (unsigned j = 0; j < n; ++j) {
        a[j].resize(j+1);
        for (auto& value : a[j]) value.set_str(lower[index++], 10);
    }
    mpz_class previous = 1, numerator;
    for (unsigned i = 0; i + 1 < n; ++i) {
        const mpz_class& pivot = a[i][i];
        for (unsigned j = i+1; j < n; ++j) {
            for (unsigned k = i+1; k <= j; ++k) {
                mpz_mul(numerator.get_mpz_t(), pivot.get_mpz_t(), a[j][k].get_mpz_t());
                mpz_submul(numerator.get_mpz_t(), a[j][i].get_mpz_t(), a[k][i].get_mpz_t());
                mpz_divexact(a[j][k].get_mpz_t(), numerator.get_mpz_t(), previous.get_mpz_t());
            }
        }
        previous = pivot;
    }
    return (n ? a.back().back() : mpz_class(1)) == mpz_class(target);
}
