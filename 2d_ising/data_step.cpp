#include "data_step.h"
#include <cmath>

double get_magnetization(spin const* const* const lattice, int L) {
    double sum = 0.0;
    for (int i = 0; i < L; ++i) {
        for (int j = 0; j < L; ++j) {
            sum += lattice[i][j].z;
        }
    }
    return sum / static_cast<double>(L * L);
}

double get_abs_magnetization(spin const* const* const lattice, int L) {
    return std::abs(get_magnetization(lattice, L));
}

double get_sqr_magnetization(spin const* const* const lattice, int L) {
    const double m = get_magnetization(lattice, L);
    return m * m;
}
