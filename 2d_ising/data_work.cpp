#include "data_work.h"
#include "config.h"
#include "spin.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <tuple>

namespace {
    struct SummaryRow {
        double T = 0.0;
        double E_avr = 0.0;
        double E2_avr = 0.0;
        double M_avr = 0.0;
        double M_abs_avr = 0.0;
        double M_sqr_avr = 0.0;
        double M_fourth_avr = 0.0;
        double susceptibility = 0.0;
        double binder_cumulant = 0.0;
    };

    struct OutputBucket {
        std::vector<SummaryRow> rows;
    };

    using BucketKey = std::tuple<int, int, std::string>; // (L, max_mcs, tag)
    std::map<BucketKey, OutputBucket> g_buckets;
    bool g_dir_created = false;

    std::string make_summary_dat_path(int L, int max_mcs, const std::string& tag) {
        std::ostringstream oss;
        oss << "data/summary_L" << L
            << "_M" << max_mcs
            << "_st" << static_configuration;
        if (!tag.empty()) oss << "_" << tag;
        oss << ".dat";
        return oss.str();
    }

    std::string make_origin_csv_path(int L, int max_mcs, const std::string& tag) {
        std::ostringstream oss;
        oss << "data/origin_summary"
            << "_L=" << L
            << "_st=" << static_configuration
            << "_mcs=" << max_mcs;
        if (!tag.empty()) oss << "_tag=" << tag;
        oss << ".csv";
        return oss.str();
    }

    void write_bucket(int L, int max_mcs, const std::string& tag, OutputBucket& bucket) {
        if (bucket.rows.empty()) return;

        Data_work::ensure_data_dir();
        std::sort(bucket.rows.begin(), bucket.rows.end(),
            [](const SummaryRow& a, const SummaryRow& b) { return a.T < b.T; });

        {
            std::ofstream dat(make_summary_dat_path(L, max_mcs, tag), std::ios_base::trunc);
            dat << "T\tE\tE2\tM\tM_abs\tM2\tM4\n";
            for (const auto& r : bucket.rows) {
                dat << std::fixed << std::setprecision(6) << r.T << "\t"
                    << std::setprecision(12)
                    << r.E_avr << "\t"
                    << r.E2_avr << "\t"
                    << r.M_avr << "\t"
                    << r.M_abs_avr << "\t"
                    << r.M_sqr_avr << "\t"
                    << r.M_fourth_avr << "\n";
            }
        }

        {
            std::ofstream csv(make_origin_csv_path(L, max_mcs, tag), std::ios_base::trunc);
            csv << "T;M;abs_M;M2;M4;Chi;U4;L;static_configuration;maxMCS;time_termalization;tag;E;E2\n";
            for (const auto& r : bucket.rows) {
                csv << std::fixed << std::setprecision(6) << r.T << ";"
                    << std::setprecision(12)
                    << r.M_avr << ";"
                    << r.M_abs_avr << ";"
                    << r.M_sqr_avr << ";"
                    << r.M_fourth_avr << ";"
                    << r.susceptibility << ";"
                    << r.binder_cumulant << ";"
                    << L << ";"
                    << static_configuration << ";"
                    << max_mcs << ";"
                    << time_termalization << ";"
                    << tag << ";"
                    << r.E_avr << ";"
                    << r.E2_avr << "\n";
            }
        }

        bucket.rows.clear();
    }
} // namespace

void Data_work::ensure_data_dir() {
    if (g_dir_created) return;
#ifdef _WIN32
    std::system("if not exist data mkdir data");
#else
    std::system("mkdir -p data");
#endif
    g_dir_created = true;
}

static magnetic_output_data measure_magnetization(
    spin components_for_magnetization,
    int size_of_lattice)
{
    magnetic_output_data data{};
    data.magnetization = static_cast<double>(components_for_magnetization.z) / size_of_lattice;
    data.abs_magnetization = std::abs(data.magnetization);
    data.sqr_magnetization = data.magnetization * data.magnetization;
    data.fourth_moment = data.sqr_magnetization * data.sqr_magnetization;
    return data;
}

void Data_work::update_output_data(
    spin const* const* const sp,
    int L,
    output_data& data)
{
    spin components_for_magnetization{ 0 };
    for (int i = 0; i < L; ++i) {
        for (int j = 0; j < L; ++j) {
            components_for_magnetization.z += sp[i][j].z;
        }
    }
    const magnetic_output_data mag = measure_magnetization(components_for_magnetization, L * L);
    data.magnetization += mag.magnetization;
    data.abs_magnetization += mag.abs_magnetization;
    data.sqr_magnetization += mag.sqr_magnetization;
    data.fourth_moment += mag.fourth_moment;
}

static void normalize_data(output_data& data, int count_of_steps) {
    if (count_of_steps <= 0) return;
    data.e /= count_of_steps;
    data.e2 /= count_of_steps;
    data.magnetization /= count_of_steps;
    data.abs_magnetization /= count_of_steps;
    data.sqr_magnetization /= count_of_steps;
    data.fourth_moment /= count_of_steps;
}

void Data_work::data_output(
    std::vector<output_data>* data_for_file,
    int L,
    int max_mcs,
    double T,
    const std::string& tag,
    bool save_time_series)
{
    if (!data_for_file || data_for_file->empty()) return;

    const int observations = static_cast<int>(data_for_file->size());
    const int first_observation = (time_termalization < 0) ? 0 : time_termalization;
    const int time_observ = observations - first_observation;

    if (time_observ <= 0) {
        std::cerr << "Warning: maxMCS <= time_termalization for L = " << L
            << ", maxMCS = " << max_mcs << ", T = " << T << "\n";
        return;
    }

    double sum_E = 0.0;
    double sum_E2 = 0.0;
    double sum_M = 0.0;
    double sum_M_abs = 0.0;
    double sum_M_sqr = 0.0;
    double sum_M_fourth = 0.0;

    // Keep a normalized copy only when a time-series file is requested.
    std::vector<output_data> normalized;
    if (save_time_series) normalized.resize(static_cast<size_t>(observations));

    for (int steps = 0; steps < observations; ++steps) {
        output_data current = (*data_for_file)[static_cast<size_t>(steps)];
        normalize_data(current, static_configuration);
        if (save_time_series) normalized[static_cast<size_t>(steps)] = current;

        if (steps < first_observation) continue;

        sum_E += current.e;
        sum_E2 += current.e2;
        sum_M += current.magnetization;
        sum_M_abs += current.abs_magnetization;
        sum_M_sqr += current.sqr_magnetization;
        sum_M_fourth += current.fourth_moment;
    }

    const double count = static_cast<double>(time_observ);
    const double E_avr = sum_E / count;
    const double E2_avr = sum_E2 / count;
    const double M_avr = sum_M / count;
    const double M_abs_avr = sum_M_abs / count;
    const double M_sqr_avr = sum_M_sqr / count;
    const double M_fourth_avr = sum_M_fourth / count;

    const double N = static_cast<double>(L) * L;
    const double susceptibility = (T > 0.0)
        ? (N / T) * (M_sqr_avr - M_abs_avr * M_abs_avr)
        : 0.0;

    const double binder_cumulant = (M_sqr_avr > 0.0)
        ? (1.0 - M_fourth_avr / (3.0 * M_sqr_avr * M_sqr_avr))
        : std::numeric_limits<double>::quiet_NaN();

    std::cout
        << (tag.empty() ? "main" : tag) << "\t"
        << L << "\t"
        << max_mcs << "\t"
        << std::fixed << std::setprecision(4) << T << "\t"
        << std::setprecision(8)
        << M_abs_avr << "\t"
        << susceptibility << "\t"
        << binder_cumulant << "\n"
        << std::flush;

    g_buckets[{L, max_mcs, tag}].rows.push_back(SummaryRow{
        T, E_avr, E2_avr, M_avr, M_abs_avr, M_sqr_avr, M_fourth_avr,
        susceptibility, binder_cumulant
        });

    if (save_time_series) {
        Data_work::ensure_data_dir();
        std::ostringstream file_name;
        file_name
            << "data/T = " << std::fixed << std::setprecision(4) << T
            << " L = " << L
            << " MCS = " << max_mcs
            << "_st = " << static_configuration;
        if (!tag.empty()) file_name << "_" << tag;
        file_name << ".dat";

        std::ofstream output_file(file_name.str(), std::ios_base::trunc);
        output_file << "steps\tm\tabs_m\tm2\tm4\n";
        output_file << std::fixed << std::setprecision(15);

        for (int steps = 0; steps < observations; ++steps) {
            const auto& current = normalized[steps];
            output_file
                << steps << "\t"
                << current.magnetization << "\t"
                << current.abs_magnetization << "\t"
                << current.sqr_magnetization << "\t"
                << current.fourth_moment << "\n";
        }
    }
}

void Data_work::close_all() {
    Data_work::ensure_data_dir();
    for (auto& kv : g_buckets) {
        write_bucket(std::get<0>(kv.first), std::get<1>(kv.first), std::get<2>(kv.first), kv.second);
    }
    g_buckets.clear();
}
