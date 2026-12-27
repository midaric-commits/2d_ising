#pragma once
#include <string>
#include <vector>
#include "spin.h"
#include "output_data.h"

class Data_work {
public:
    static void ensure_data_dir();
    static void update_output_data(spin const* const* const sp, int L, output_data& data);
    static void data_output(
        std::vector<output_data>* data_for_file,
        int L,
        int max_mcs,
        double T,
        const std::string& tag = "",
        bool save_time_series = true);
    static void close_all();
};
