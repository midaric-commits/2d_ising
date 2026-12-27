#pragma once
#include "spin.h"

double get_magnetization(spin const* const* const lattice, int L);
double get_abs_magnetization(spin const* const* const lattice, int L);
double get_sqr_magnetization(spin const* const* const lattice, int L);
