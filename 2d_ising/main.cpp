#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <map>
#include <mutex>
#include <random>
#include <string>
#include <vector>

#include "config.h"
#include "data_work.h"
#include "output_data.h"

namespace {
    std::mutex g_io_mutex;

    struct NeighborTables {
        std::vector<std::array<int, 4>> site;
    };

    struct Task {
        int L;
        int max_mcs;
        double T;
        std::string tag;
        bool save_time_series;
    };

    NeighborTables build_neighbors(int L) {
        NeighborTables nb;
        const int n_sites = L * L;
        nb.site.resize(static_cast<size_t>(n_sites));
        for (int i = 0; i < L; ++i) {
            const int up = (i == 0) ? (L - 1) : (i - 1);
            const int down = (i == L - 1) ? 0 : (i + 1);
            for (int j = 0; j < L; ++j) {
                const int left = (j == 0) ? (L - 1) : (j - 1);
                const int right = (j == L - 1) ? 0 : (j + 1);
                const int idx = i * L + j;
                nb.site[static_cast<size_t>(idx)] = {
                    up * L + j, down * L + j, i * L + left, i * L + right
                };
            }
        }
        return nb;
    }

    void algoritm_Metropolis(const Task& task, const NeighborTables& nb, uint64_t seed) {
        const int L = task.L;
        const int max_mcs = task.max_mcs;
        const double T = task.T;

        std::vector<output_data> data_for_file(max_mcs);
        const int n_sites = L * L;
        const double inv_n_sites = 1.0 / static_cast<double>(n_sites);

        std::vector<int> lattice(static_cast<size_t>(n_sites), 1);

        std::mt19937_64 rng(seed);
        std::uniform_int_distribution<int> site_dist(0, n_sites - 1);
        std::uniform_real_distribution<double> uni_dist(0.0, 1.0);

        // Единоразовый предрасчёт вероятностей принятия для данной температуры T
        const double inv_T = 1.0 / T;
        const double exp_4J = std::exp(-4.0 * J * inv_T);
        const double exp_8J = std::exp(-8.0 * J * inv_T);

        double accept_prob[2][9]{};
        for (int s_idx = 0; s_idx < 2; ++s_idx) {
            const int s = (s_idx == 0) ? -1 : 1;
            for (int sum_nb = -4; sum_nb <= 4; sum_nb += 2) {
                const double dE = 2.0 * J * static_cast<double>(s * sum_nb);
                if (dE <= 0.0) {
                    accept_prob[s_idx][sum_nb + 4] = 1.0;
                }
                else if (s * sum_nb == 2) {
                    accept_prob[s_idx][sum_nb + 4] = exp_4J;
                }
                else {
                    accept_prob[s_idx][sum_nb + 4] = exp_8J;
                }
            }
        }

        for (int step = 0; step < static_configuration; ++step) {
            std::fill(lattice.begin(), lattice.end(), 1);
            long long sum_z = n_sites;
            double total_energy = -2.0 * J * static_cast<double>(n_sites);

            for (int mcs = 0; mcs < max_mcs; ++mcs) {
                for (int n = 0; n < n_sites; ++n) {
                    const int idx = site_dist(rng);
                    const int s = lattice[static_cast<size_t>(idx)];
                    const auto& neighbors = nb.site[static_cast<size_t>(idx)];
                    const int sum_nb =
                        lattice[static_cast<size_t>(neighbors[0])] +
                        lattice[static_cast<size_t>(neighbors[1])] +
                        lattice[static_cast<size_t>(neighbors[2])] +
                        lattice[static_cast<size_t>(neighbors[3])];

                    const int s_idx = (s > 0) ? 1 : 0;
                    const double p = accept_prob[s_idx][sum_nb + 4];
                    if (p >= 1.0 || uni_dist(rng) < p) {
                        const double delta_energy = 2.0 * J * static_cast<double>(s * sum_nb);
                        lattice[static_cast<size_t>(idx)] = -s;
                        sum_z += 2LL * static_cast<long long>(-s);
                        total_energy += delta_energy;
                    }
                }

                const double m = static_cast<double>(sum_z) * inv_n_sites;
                const double abs_m = std::abs(m);
                const double m2 = m * m;
                const double m4 = m2 * m2;

                auto& out = data_for_file[static_cast<size_t>(mcs)];
                const double energy_per_spin = total_energy * inv_n_sites;
                out.e += energy_per_spin;
                out.e2 += energy_per_spin * energy_per_spin;
                out.magnetization += m;
                out.abs_magnetization += abs_m;
                out.sqr_magnetization += m2;
                out.fourth_moment += m4;
            }
        }

        {
            std::lock_guard<std::mutex> lock(g_io_mutex);
            Data_work::data_output(&data_for_file, L, max_mcs, T, task.tag, task.save_time_series);
        }
    }

    void add_range(
        std::vector<Task>& tasks,
        int L,
        int max_mcs,
        double t0,
        double t1,
        double dt,
        const std::string& tag,
        bool save_time_series)
    {
        const int n_steps = static_cast<int>(std::floor((t1 - t0) / dt + 1e-9));
        for (int k = 0; k <= n_steps; ++k) {
            tasks.push_back(Task{ L, max_mcs, t0 + k * dt, tag, save_time_series });
        }
    }
} // namespace

int main() {
    Data_work::ensure_data_dir();

    std::vector<Task> tasks;

    // 1. Точки релаксации M(MCS/s) при L=16, maxMCS=20000
    for (double T : RELAX_TEMPS) {
        tasks.push_back(Task{ 16, 20000, T, "relax", true });
    }

    // 2. Сравнение maxMCS = 5000, 10000, 15000, 20000 для L=16
    for (int max_mcs : MAX_MCS_VALUES) {
        add_range(tasks, 16, max_mcs, T_start, T_end, dT, "", false);
    }

    // 3. Основные серии для L=32, 64 при maxMCS=20000
    for (int L : L_VALUES) {
        if (L == 16) continue;
        add_range(tasks, L, 20000, T_start, T_end, dT, "", false);
    }

    // 4. Этапы сужения диапазона для кумулянта Биндера U4(T) (L=16, 32, 64, maxMCS=20000)
    for (int L : L_VALUES) {
        add_range(tasks, L, 20000, B1_T_start, B1_T_end, B1_dT, "b1", false);
        add_range(tasks, L, 20000, B2_T_start, B2_T_end, B2_dT, "b2", false);
        add_range(tasks, L, 20000, B3_T_start, B3_T_end, B3_dT, "b3", false);
    }

    // Единоразовое построение таблиц соседей для каждого L
    std::map<int, NeighborTables> neighbors_by_L;
    for (int L : L_VALUES) {
        neighbors_by_L[L] = build_neighbors(L);
    }

    // Сначала тяжёлые задачи (больший L и maxMCS) для лучшей загрузки OpenMP
    std::sort(tasks.begin(), tasks.end(),
        [](const Task& a, const Task& b) {
            if (a.L != b.L) return a.L > b.L;
            if (a.max_mcs != b.max_mcs) return a.max_mcs > b.max_mcs;
            return a.T < b.T;
        });

    std::cout << "Starting simulation (" << tasks.size() << " tasks)...\n";
    std::cout << "Stage\tL\tmaxMCS\tT\t|M|\t\tChi\t\tU4\n" << std::flush;

#pragma omp parallel for schedule(dynamic, 1)
    for (int idx = 0; idx < static_cast<int>(tasks.size()); ++idx) {
        const Task& t = tasks[idx];
        const NeighborTables& nb = neighbors_by_L.at(t.L);
        const uint64_t seed =
            20261224ULL ^
            (static_cast<uint64_t>(t.L) << 32) ^
            (static_cast<uint64_t>(t.max_mcs) << 16) ^
            (static_cast<uint64_t>(idx + 1) * 1315423911ULL);
        algoritm_Metropolis(t, nb, seed);
    }

    Data_work::close_all();
    return 0;
}
