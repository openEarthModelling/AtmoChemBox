#ifndef SIM_CONFIG_H
#define SIM_CONFIG_H

#include <string>
#include <map>
#include <vector>

struct SimConfig {
    std::string output_dir = "./sim_output";
    std::string yaml_file;
    std::string custom_rates_module;  // not used in C++, but kept for compatibility
    double T = 298.0;
    std::string pressure_mode = "air_density_cgs_derived";
    double air_density_cgs = 2.5e19;
    double given_pressure_value = 101325.0;
    double t_start = 0.0;
    double t_end = 86400.0;
    double dt_output = 1200.0;
    double dt_step = 60.0;
    std::string linear_solver = "DENSE";
    double rtol = 1e-8;
    double atol = 1e-15;
    std::string output_units = "cgs";
    std::string output_index_mode = "kpp_id";
    std::map<std::string, double> X_init;
    std::vector<std::string> monitor_species_names;
    std::vector<std::string> monitor_reaction_eqs;
    bool save_all_species = true;
    bool save_all_rates = true;
    bool save_selected_species = true;
    bool save_photolysis_rates = true;
    bool save_selected_rates = true;
    std::string all_species_file = "all_species_concentrations.csv";
    std::string all_rates_file = "all_reaction_rates.csv";
    std::string selected_species_file = "selected_species_concentrations.csv";
    std::string photolysis_rates_file = "all_photolysis_rates.csv";
    std::string selected_rates_file = "selected_reaction_rates.csv";
};

struct PlotConfig {
    std::string input_dir;
    std::string output_dir;
};

struct AppConfig {
    std::string mode = "full";
    SimConfig sim;
    PlotConfig plot;
};

AppConfig loadConfig(const std::string& filepath);

#endif
