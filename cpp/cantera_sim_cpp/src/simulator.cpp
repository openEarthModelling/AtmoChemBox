#include "simulator.h"
#include "environment.h"
#include "geoschem/registry.h"
#include "cantera/thermo/ThermoPhase.h"
#include "cantera/kinetics/Kinetics.h"
#include <iostream>
#include <filesystem>
#include <cmath>
#include <unordered_map>

namespace fs = std::filesystem;

CanteraSimulator::CanteraSimulator(const SimConfig& cfg)
    : m_cfg(cfg)
{
    // Register custom rates
    geoschem::registerAllGeoschemRates();

    // Load mechanism
    if (!fs::exists(m_cfg.yaml_file)) {
        throw std::runtime_error("Mechanism file not found: " + m_cfg.yaml_file);
    }
    std::cout << "Loading mechanism: " << m_cfg.yaml_file << "\n";
    m_gas = Cantera::newSolution(m_cfg.yaml_file);

    auto& thermo = *m_gas->thermo();
    auto& kin = *m_gas->kinetics();

    // Set initial mole fractions
    std::vector<double> X(thermo.nSpecies(), 0.0);
    for (const auto& [name, val] : m_cfg.X_init) {
        size_t k = thermo.speciesIndex(name);
        if (k != Cantera::npos) {
            X[k] = val;
        }
    }
    thermo.setMoleFractions(&X[0]);

    // Set T/P
    if (m_cfg.pressure_mode == "air_density_cgs_derived") {
        double n_kmol_m3 = m_cfg.air_density_cgs / 6.02214076e20;
        thermo.setState_TD(m_cfg.T, n_kmol_m3);
    } else {
        thermo.setState_TP(m_cfg.T, m_cfg.given_pressure_value);
    }

    std::cout << "Initial State: T=" << thermo.temperature()
              << " K, P=" << thermo.pressure()
              << " Pa, M=" << thermo.molarDensity() * 6.02214076e20
              << " molec/cm3\n";

    // Setup reactor with clone=false to preserve custom rate cache state
    m_reactor = std::make_unique<Cantera::IdealGasConstPressureReactor>(m_gas, false, "reactor");
    m_reactor->setEnergyEnabled(false);  // energy='off'
    m_net.addReactor(*m_reactor);
    m_net.setTolerances(m_cfg.rtol, m_cfg.atol);
    m_net.setMaxTimeStep(std::min(100.0, m_cfg.dt_step));

    if (m_cfg.linear_solver == "DENSE") {
        m_net.setLinearSolverType("DENSE");
    } else if (m_cfg.linear_solver == "GMRES") {
        m_net.setLinearSolverType("GMRES");
    } else if (m_cfg.linear_solver == "BICGSTAB") {
        m_net.setLinearSolverType("BICGSTAB");
    }

    // Environment model
    m_env = std::make_unique<Environment>(m_cfg);

    findMonitorIndices();

    // ReactorNet is auto-initialized on first advance() call
}

static std::string cleanEquation(const std::string& eq)
{
    std::string out;
    out.reserve(eq.size());
    for (char c : eq) {
        if (c != ' ') out += c;
    }
    return out;
}

void CanteraSimulator::findMonitorIndices()
{
    auto& thermo = *m_gas->thermo();
    auto& kin = *m_gas->kinetics();

    for (const auto& name : m_cfg.monitor_species_names) {
        size_t k = thermo.speciesIndex(name);
        if (k != Cantera::npos) {
            m_monitorSpeciesIdx.push_back(k);
        }
    }

    // Detect photolysis reactions by photolysis-index metadata
    if (m_cfg.save_photolysis_rates) {
        for (size_t i = 0; i < kin.nReactions(); ++i) {
            const auto& r = *kin.reaction(i);
            if (r.input.hasKey("photolysis-index")) {
                m_photolysisIdx.push_back(i);
                m_photolysisNames.push_back("J_" + std::to_string(i) + "_" + cleanEquation(r.equation()));
            }
        }
        if (!m_photolysisIdx.empty()) {
            std::cout << "Found " << m_photolysisIdx.size() << " photolysis reactions.\n";
        }
    }

    // Map monitored reactions by equation string
    if (m_cfg.save_selected_rates && !m_cfg.monitor_reaction_eqs.empty()) {
        // Build equation -> index map
        std::unordered_map<std::string, size_t> eqMap;
        for (size_t i = 0; i < kin.nReactions(); ++i) {
            std::string eq = cleanEquation(kin.reaction(i)->equation());
            // Normalize reversible arrows
            size_t pos;
            while ((pos = eq.find("<=>")) != std::string::npos) {
                eq.replace(pos, 3, "=>");
            }
            eqMap[eq] = i;
        }

        for (const auto& target : m_cfg.monitor_reaction_eqs) {
            std::string norm = cleanEquation(target);
            size_t pos;
            while ((pos = norm.find("<=>")) != std::string::npos) {
                norm.replace(pos, 3, "=>");
            }
            auto it = eqMap.find(norm);
            if (it != eqMap.end()) {
                m_monitorReactionIdx.push_back(it->second);
                m_reactionEqs.push_back(cleanEquation(kin.reaction(it->second)->equation()));
            }
        }
    }
}

void CanteraSimulator::setupOutputFiles()
{
    fs::create_directories(m_cfg.output_dir);

    if (m_cfg.save_all_species) {
        m_fAllSpecies.open(m_cfg.output_dir + "/" + m_cfg.all_species_file);
        auto& thermo = *m_gas->thermo();
        m_fAllSpecies << "time";
        for (size_t k = 0; k < thermo.nSpecies(); ++k) {
            m_fAllSpecies << "," << thermo.speciesName(k);
        }
        m_fAllSpecies << "\n";
    }

    if (m_cfg.save_selected_species && !m_monitorSpeciesIdx.empty()) {
        m_fSelectedSpecies.open(m_cfg.output_dir + "/" + m_cfg.selected_species_file);
        m_fSelectedSpecies << "time";
        for (size_t k : m_monitorSpeciesIdx) {
            m_fSelectedSpecies << "," << m_gas->thermo()->speciesName(k);
        }
        m_fSelectedSpecies << "\n";
    }

    if (m_cfg.save_all_rates) {
        m_fAllRates.open(m_cfg.output_dir + "/" + m_cfg.all_rates_file);
        auto& kin = *m_gas->kinetics();
        m_fAllRates << "time";
        for (size_t i = 0; i < kin.nReactions(); ++i) {
            std::string eq = cleanEquation(kin.reaction(i)->equation());
            m_fAllRates << ",ROP_Rxn_" << i << "_" << eq << ",k_Rxn_" << i << "_" << eq;
        }
        m_fAllRates << "\n";
    }

    if (m_cfg.save_photolysis_rates && !m_photolysisIdx.empty()) {
        m_fPhotolysisRates.open(m_cfg.output_dir + "/" + m_cfg.photolysis_rates_file);
        m_fPhotolysisRates << "time";
        for (const auto& name : m_photolysisNames) {
            m_fPhotolysisRates << ",ROP_" << name << ",k_" << name;
        }
        m_fPhotolysisRates << "\n";
    }

    if (m_cfg.save_selected_rates && !m_monitorReactionIdx.empty()) {
        m_fSelectedRates.open(m_cfg.output_dir + "/" + m_cfg.selected_rates_file);
        m_fSelectedRates << "time";
        for (const auto& eq : m_reactionEqs) {
            m_fSelectedRates << ",ROP_" << eq << ",k_" << eq;
        }
        m_fSelectedRates << "\n";
    }

    m_fEnv.open(m_cfg.output_dir + "/environment_variables.csv");
    m_fEnv << "time,zenith,sun\n";
}

void CanteraSimulator::writeRow(double t)
{
    auto& thermo = *m_gas->thermo();
    auto& kin = *m_gas->kinetics();

    if (m_cfg.save_all_species && m_fAllSpecies.is_open()) {
        m_fAllSpecies << t;
        std::vector<double> X(thermo.nSpecies());
        thermo.getMoleFractions(&X[0]);
        double M = thermo.molarDensity() * 6.02214076e20;  // molec/cm^3
        for (size_t k = 0; k < thermo.nSpecies(); ++k) {
            double conc = X[k] * M;
            m_fAllSpecies << "," << conc;
        }
        m_fAllSpecies << "\n";
    }

    if (m_cfg.save_selected_species && m_fSelectedSpecies.is_open()) {
        m_fSelectedSpecies << t;
        std::vector<double> X(thermo.nSpecies());
        thermo.getMoleFractions(&X[0]);
        double M = thermo.molarDensity() * 6.02214076e20;
        for (size_t k : m_monitorSpeciesIdx) {
            double conc = X[k] * M;
            m_fSelectedSpecies << "," << conc;
        }
        m_fSelectedSpecies << "\n";
    }

    if (m_cfg.save_all_rates && m_fAllRates.is_open()) {
        m_fAllRates << t;
        size_t nRxn = kin.nReactions();
        std::vector<double> rop(nRxn);
        std::vector<double> kfwd(nRxn);
        kin.getNetRatesOfProgress(&rop[0]);
        kin.getFwdRateConstants(&kfwd[0]);
        double f_conc = 6.02214076e14;  // N_A * 1e-6 for CGS conversion
        for (size_t i = 0; i < nRxn; ++i) {
            double order = 0.0;
            for (const auto& [_, stoich] : kin.reaction(i)->reactants) {
                order += stoich;
            }
            double rop_cgs = rop[i] * f_conc;
            double k_cgs = kfwd[i];
            if (order > 1.0) {
                k_cgs /= std::pow(f_conc, order - 1.0);
            }
            m_fAllRates << "," << rop_cgs << "," << k_cgs;
        }
        m_fAllRates << "\n";
    }

    if (m_cfg.save_photolysis_rates && m_fPhotolysisRates.is_open()) {
        m_fPhotolysisRates << t;
        size_t nRxn = kin.nReactions();
        std::vector<double> rop(nRxn);
        std::vector<double> kfwd(nRxn);
        kin.getNetRatesOfProgress(&rop[0]);
        kin.getFwdRateConstants(&kfwd[0]);
        double f_conc = 6.02214076e14;
        for (size_t idx : m_photolysisIdx) {
            double order = 0.0;
            for (const auto& [_, stoich] : kin.reaction(idx)->reactants) {
                order += stoich;
            }
            double rop_cgs = rop[idx] * f_conc;
            double k_cgs = kfwd[idx];
            if (order > 1.0) {
                k_cgs /= std::pow(f_conc, order - 1.0);
            }
            m_fPhotolysisRates << "," << rop_cgs << "," << k_cgs;
        }
        m_fPhotolysisRates << "\n";
    }

    if (m_cfg.save_selected_rates && m_fSelectedRates.is_open()) {
        m_fSelectedRates << t;
        size_t nRxn = kin.nReactions();
        std::vector<double> rop(nRxn);
        std::vector<double> kfwd(nRxn);
        kin.getNetRatesOfProgress(&rop[0]);
        kin.getFwdRateConstants(&kfwd[0]);
        double f_conc = 6.02214076e14;
        for (size_t idx : m_monitorReactionIdx) {
            double order = 0.0;
            for (const auto& [_, stoich] : kin.reaction(idx)->reactants) {
                order += stoich;
            }
            double rop_cgs = rop[idx] * f_conc;
            double k_cgs = kfwd[idx];
            if (order > 1.0) {
                k_cgs /= std::pow(f_conc, order - 1.0);
            }
            m_fSelectedRates << "," << rop_cgs << "," << k_cgs;
        }
        m_fSelectedRates << "\n";
    }

    if (m_fEnv.is_open()) {
        m_fEnv << t << "," << m_env->zenith() << "," << m_env->sun() << "\n";
    }

    // Flush all open streams to prevent data loss on crash
    if (m_fAllSpecies.is_open()) m_fAllSpecies.flush();
    if (m_fSelectedSpecies.is_open()) m_fSelectedSpecies.flush();
    if (m_fAllRates.is_open()) m_fAllRates.flush();
    if (m_fPhotolysisRates.is_open()) m_fPhotolysisRates.flush();
    if (m_fSelectedRates.is_open()) m_fSelectedRates.flush();
    if (m_fEnv.is_open()) m_fEnv.flush();
}

void CanteraSimulator::run()
{
    setupOutputFiles();

    double t = m_cfg.t_start;
    double t_end = m_cfg.t_end;
    double dt_out = m_cfg.dt_output;

    std::cout << "Simulation started: " << t << "s -> " << t_end << "s\n";

    // Write initial state
    writeRow(t);

    double t_next_out = t + dt_out;
    while (t < t_end) {
        t_next_out = std::min(t_next_out, t_end);

        // Sub-stepping loop matching Python behavior
        while (t < t_next_out - 1e-9) {
            double time_remaining = t_next_out - t;
            double current_step = std::min(m_cfg.dt_step, time_remaining);
            double t_target = t + current_step - m_cfg.t_start;

            // Update environment before integration
            m_env->update(t + current_step, m_gas);

            try {
                m_net.advance(t_target);
            } catch (const std::exception& e) {
                std::cerr << "Cantera error at t=" << t << ": " << e.what() << "\n";
                break;
            }

            t = m_net.time() + m_cfg.t_start;
        }

        // Write output at output interval
        writeRow(t);

        // Progress reporting (hourly)
        int hour = static_cast<int>(t / 3600.0);
        int prev_hour = static_cast<int>((t - dt_out) / 3600.0);
        if (hour > prev_hour) {
            std::cout << "  t = " << hour << " h\n";
        }

        t_next_out += dt_out;
    }

    std::cout << "Simulation complete.\n";
}

void CanteraSimulator::save()
{
    if (m_fAllSpecies.is_open()) m_fAllSpecies.close();
    if (m_fSelectedSpecies.is_open()) m_fSelectedSpecies.close();
    if (m_fAllRates.is_open()) m_fAllRates.close();
    if (m_fPhotolysisRates.is_open()) m_fPhotolysisRates.close();
    if (m_fSelectedRates.is_open()) m_fSelectedRates.close();
    if (m_fEnv.is_open()) m_fEnv.close();
}
