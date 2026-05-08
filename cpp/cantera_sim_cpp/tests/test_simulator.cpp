#include "config.h"
#include "simulator.h"
#include <iostream>
#include <filesystem>
#include <fstream>

namespace fs = std::filesystem;

// Compute repo root relative to this executable (cpp/build/cantera_sim_cpp/test_simulator)
fs::path exeDir = fs::canonical("/proc/self/exe").parent_path();
fs::path repoRoot = exeDir / ".." / ".." / "..";

int main()
{
    SimConfig cfg;
    cfg.yaml_file = (repoRoot / "examples" / "geoschem_fullchem" / "output" / "fullchem_gas.yaml").string();
    cfg.output_dir = (repoRoot / "test_sim_output_cpp").string();
    cfg.T = 270.0;
    cfg.pressure_mode = "given_pressure";
    cfg.given_pressure_value = 101325.0;
    cfg.t_start = 43200.0;
    cfg.t_end = 43260.0;  // 1 minute
    cfg.dt_output = 30.0;
    cfg.dt_step = 5.0;
    cfg.X_init = {
        {"O2", 0.2090},
        {"O3", 6.5591e-06},
        {"NO", 1.0745e-08},
        {"NO2", 2.7586e-09},
        {"O", 8.1576e-09},
        {"O1D", 1.2200e-15},
        {"N2", 0.79092},
        {"H2O", 1.0e-03},
        {"CO", 1.0e-07},
        {"CH4", 1.8e-06}
    };
    cfg.save_all_species = true;
    cfg.save_all_rates = false;
    cfg.save_selected_species = true;
    cfg.monitor_species_names = {"O3", "O", "O1D", "NO", "NO2", "H2O", "OH", "HO2"};
    cfg.save_photolysis_rates = false;
    cfg.save_selected_rates = false;

    try {
        CanteraSimulator sim(cfg);
        sim.run();
        sim.save();

        // Check output file exists and has data
        std::string csvPath = cfg.output_dir + "/" + cfg.all_species_file;
        if (!fs::exists(csvPath)) {
            std::cerr << "FAIL: Output CSV not created: " << csvPath << "\n";
            return 1;
        }

        std::ifstream f(csvPath);
        std::string line;
        int rows = 0;
        while (std::getline(f, line)) ++rows;

        if (rows < 3) {  // header + initial + at least one data row
            std::cerr << "FAIL: CSV has only " << rows << " rows\n";
            return 1;
        }

        std::cout << "PASS: Simulator smoke test (" << rows << " rows)\n";
        return 0;

    } catch (const std::exception& e) {
        std::cerr << "FAIL: Exception: " << e.what() << "\n";
        return 1;
    }
}
