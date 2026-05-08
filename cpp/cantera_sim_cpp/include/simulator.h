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
    std::unique_ptr<Cantera::IdealGasConstPressureReactor> m_reactor;
    Cantera::ReactorNet m_net;
    std::unique_ptr<Environment> m_env;

    // CSV output files
    std::ofstream m_fAllSpecies;
    std::ofstream m_fSelectedSpecies;
    std::ofstream m_fAllRates;
    std::ofstream m_fEnv;
    std::ofstream m_fPhotolysisRates;
    std::ofstream m_fSelectedRates;

    // Monitor indices
    std::vector<size_t> m_monitorSpeciesIdx;
    std::vector<size_t> m_monitorReactionIdx;
    std::vector<size_t> m_photolysisIdx;
    std::vector<std::string> m_photolysisNames;
    std::vector<std::string> m_reactionEqs;

    void setupOutputFiles();
    void writeRow(double t);
    void findMonitorIndices();
};

#endif
