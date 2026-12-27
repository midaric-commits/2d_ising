#pragma once
#include <array>

constexpr std::array<int, 3> L_VALUES = { 16, 32, 64 };
constexpr std::array<int, 4> MAX_MCS_VALUES = { 5000, 10000, 15000, 20000 };

constexpr double J = 1.0;
constexpr int static_configuration = 200;
constexpr int time_termalization = 2000;

// Основной диапазон для M(T), Chi(T) и U4(T)
constexpr double T_start = 1.5;
constexpr double T_end = 3.0;
constexpr double dT = 0.05;

// Этап 1: широкий диапазон для U4(T)
constexpr double B1_T_start = 1.8;
constexpr double B1_T_end = 2.5;
constexpr double B1_dT = 0.1;

// Этап 2: сужение диапазона вокруг фазового перехода
constexpr double B2_T_start = 2.15;
constexpr double B2_T_end = 2.40;
constexpr double B2_dT = 0.01;

// Этап 3: точная область пересечения кумулянт Биндера
constexpr double B3_T_start = 2.23;
constexpr double B3_T_end = 2.31;
constexpr double B3_dT = 0.005;

// Точки для графика релаксации M(MCS/s) при L=16, maxMCS=20000
constexpr std::array<double, 3> RELAX_TEMPS = { 2.0, 2.2692, 2.5 };
