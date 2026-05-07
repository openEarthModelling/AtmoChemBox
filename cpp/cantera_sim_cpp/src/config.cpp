#include "config.h"
#include <yaml-cpp/yaml.h>
#include <iostream>
#include <fstream>

static double getDouble(const YAML::Node& node, const std::string& key, double defaultVal) {
    return node[key] ? node[key].as<double>() : defaultVal;
}

static std::string getString(const YAML::Node& node, const std::string& key, const std::string& defaultVal) {
    return node[key] ? node[key].as<std::string>() : defaultVal;
}

static bool getBool(const YAML::Node& node, const std::string& key, bool defaultVal) {
    return node[key] ? node[key].as<bool>() : defaultVal;
}

AppConfig loadConfig(const std::string& filepath)
{
    AppConfig cfg;
    YAML::Node root = YAML::LoadFile(filepath);

    cfg.mode = getString(root, "mode", "full");

    if (root["sim"]) {
        const YAML::Node& sim = root["sim"];
        cfg.sim.output_dir = getString(sim, "output_dir", "./sim_output");
        cfg.sim.yaml_file = getString(sim, "yaml_file", "");
        cfg.sim.custom_rates_module = getString(sim, "custom_rates_module", "");
        cfg.sim.T = getDouble(sim, "T", 298.0);
        cfg.sim.pressure_mode = getString(sim, "pressure_mode", "air_density_cgs_derived");
        cfg.sim.air_density_cgs = getDouble(sim, "air_density_cgs", 2.5e19);
        cfg.sim.given_pressure_value = getDouble(sim, "given_pressure_value", 101325.0);
        cfg.sim.t_start = getDouble(sim, "t_start", 0.0);
        cfg.sim.t_end = getDouble(sim, "t_end", 86400.0);
        cfg.sim.dt_output = getDouble(sim, "dt_output", 1200.0);
        cfg.sim.dt_step = getDouble(sim, "dt_step", 60.0);
        cfg.sim.linear_solver = getString(sim, "linear_solver", "DENSE");
        cfg.sim.rtol = getDouble(sim, "rtol", 1e-8);
        cfg.sim.atol = getDouble(sim, "atol", 1e-15);
        cfg.sim.output_units = getString(sim, "output_units", "cgs");
        cfg.sim.output_index_mode = getString(sim, "output_index_mode", "kpp_id");

        if (sim["X_init"]) {
            for (const auto& kv : sim["X_init"]) {
                cfg.sim.X_init[kv.first.as<std::string>()] = kv.second.as<double>();
            }
        }
        if (sim["monitor_species_names"]) {
            for (const auto& item : sim["monitor_species_names"]) {
                cfg.sim.monitor_species_names.push_back(item.as<std::string>());
            }
        }
        if (sim["monitor_reaction_eqs"]) {
            for (const auto& item : sim["monitor_reaction_eqs"]) {
                cfg.sim.monitor_reaction_eqs.push_back(item.as<std::string>());
            }
        }
        cfg.sim.save_all_species = getBool(sim, "save_all_species", true);
        cfg.sim.save_all_rates = getBool(sim, "save_all_rates", true);
        cfg.sim.save_selected_species = getBool(sim, "save_selected_species", true);
        cfg.sim.save_photolysis_rates = getBool(sim, "save_photolysis_rates", true);
        cfg.sim.save_selected_rates = getBool(sim, "save_selected_rates", true);

        if (sim["output_files"]) {
            const YAML::Node& of = sim["output_files"];
            cfg.sim.all_species_file = getString(of, "all_species", "all_species_concentrations.csv");
            cfg.sim.all_rates_file = getString(of, "all_rates", "all_reaction_rates.csv");
            cfg.sim.selected_species_file = getString(of, "selected_species", "selected_species_concentrations.csv");
            cfg.sim.photolysis_rates_file = getString(of, "photolysis_rates", "all_photolysis_rates.csv");
            cfg.sim.selected_rates_file = getString(of, "selected_rates", "selected_reaction_rates.csv");
        }
    }

    if (root["plot"]) {
        const YAML::Node& plot = root["plot"];
        cfg.plot.input_dir = getString(plot, "input_dir", "");
        cfg.plot.output_dir = getString(plot, "output_dir", "");
    }

    return cfg;
}
