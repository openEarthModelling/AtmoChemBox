#ifndef SIMULATOR_H
#define SIMULATOR_H

#include "config.h"
#include "environment.h"
#include "cantera/base/Solution.h"
#include "cantera/zerodim.h"
#include <vector>
#include <fstream>
#include <memory>

class CanteraSimulator {
public:
    explicit CanteraSimulator(const SimConfig& cfg);
    void run();
    void save();

private:
    SimConfig m_cfg;
    Cantera::shared_ptr<Cantera::Solution> m_gas;
    Cantera::IdealGasConstPressureReactor m_reactor;
    Cantera::ReactorNet m_net;
    std::unique_ptr<Environment> m_env;

    // CSV output files
    std::ofstream m_fAllSpecies;
    std::ofstream m_fSelectedSpecies;
    std::ofstream m_fAllRates;
    std::ofstream m_fEnv;

    // Monitor indices
    std::vector<size_t> m_monitorSpeciesIdx;
    std::vector<size_t> m_monitorReactionIdx;

    void setupOutputFiles();
    void writeRow(double t);
    void findMonitorIndices();
};

#endif
