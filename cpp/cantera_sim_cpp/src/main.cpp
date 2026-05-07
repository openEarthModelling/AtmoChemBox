#include "config.h"
#include "simulator.h"
#include <iostream>
#include <cstdlib>

int main(int argc, char* argv[])
{
    std::string configFile = "geoschem_sim.yaml";
    if (argc > 1) {
        configFile = argv[1];
    }

    try {
        AppConfig cfg = loadConfig(configFile);

        if (cfg.mode == "sim" || cfg.mode == "full") {
            CanteraSimulator sim(cfg.sim);
            sim.run();
            sim.save();
        }

        if (cfg.mode == "plot") {
            std::cerr << "Plot mode not supported in C++ simulator. "
                      << "Use Python plotter on generated CSV files.\n";
            return 1;
        }

    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }

    return 0;
}
