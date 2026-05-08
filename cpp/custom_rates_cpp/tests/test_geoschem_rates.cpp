#include <iostream>
#include <cmath>
#include "geoschem/registry.h"
#include "geoschem/GCEpoRate.h"
#include "geoschem/GCNitAlkRate.h"
#include "geoschem/GCRO2HO2Rate.h"
#include "geoschem/GCTemperatureBranchRate.h"
#include "geoschem/GCTunnelingPlusRate.h"
#include "geoschem/GCRO2NoAdditionalCarbonRate.h"
#include "geoschem/GCHO2HO2Rate.h"
#include "geoschem/GCISORate.h"
#include "geoschem/GCJPLAcRate.h"
#include "geoschem/GCJPLEqRate.h"
#include "geoschem/GCDMSOhRate.h"
#include "geoschem/GCGlyxNO3Rate.h"
#include "geoschem/GCGlycohRate.h"
#include "geoschem/GCHacohRate.h"
#include "geoschem/GeoschemRateData.h"
#include "cantera/base/AnyMap.h"

static bool approx_equal(double a, double b, double tol = 1e-10) {
    if (std::abs(a) < 1e-300 && std::abs(b) < 1e-300) return true;
    return std::abs(a - b) <= tol * std::max(std::abs(a), std::abs(b));
}

static geoschem::GeoschemRateData makeData(double T, double c_si)
{
    geoschem::GeoschemRateData data;
    data.temperature = T;
    data.logT = std::log(T);
    data.recipT = 1.0 / T;
    data.C_SI = c_si;
    return data;
}

static const double MOL_CM3_PER_KMOL_M3 = 6.02214076e20;

static int test_gcepo_rate()
{
    Cantera::AnyMap node;
    node["a1"] = 1.0e-12;
    node["e1"] = -1500.0;
    node["m1"] = 0.0;
    node["order"] = 2;

    geoschem::GCEpoRate rate(node, Cantera::UnitStack());
    auto data = makeData(300.0, 1.0);

    double k = rate.evalFromStruct(data);
    double expected = 1.0e-12 * std::exp(-5.0) * MOL_CM3_PER_KMOL_M3;

    if (!approx_equal(k, expected, 1e-6)) {
        std::cerr << "FAIL GCEpoRate: k=" << k << " expected=" << expected << "\n";
        return 1;
    }
    std::cout << "PASS GCEpoRate\n";
    return 0;
}

static int test_gcnitalk_rate()
{
    Cantera::AnyMap node;
    node["a0"] = 1.0e-12;
    node["b0"] = -1500.0;
    node["c0"] = 0.5;
    node["n"] = 0.0;
    node["x0"] = 300.0;
    node["y0"] = 1.0;
    node["branch"] = "nit";
    node["order"] = 2;

    geoschem::GCNitAlkRate rate(node, Cantera::UnitStack());
    auto data = makeData(298.0, 1.0);
    double M_cgs = data.C_SI * MOL_CM3_PER_KMOL_M3;

    double k = rate.evalFromStruct(data);
    double k0 = 2.0e-22 * std::exp(0.0) * M_cgs;
    double k1 = 0.43 * std::pow(298.0 / 298.0, -8.0);
    double xyrat = k0 / k1;
    double blog = std::log10(std::max(xyrat, 1e-30));
    double fexp = 1.0 / (1.0 + blog * blog);
    double k2 = (k0 / (1.0 + xyrat)) * std::pow(0.41, fexp);
    double k4 = 1.0e-12 * (300.0 - 298.0 * 1.0);
    double k_arr = k4 * std::exp(-1500.0 / 298.0);
    double expected = k_arr * k2 / (k2 + 0.5) * MOL_CM3_PER_KMOL_M3;

    if (!approx_equal(k, expected, 1e-6)) {
        std::cerr << "FAIL GCNitAlkRate: k=" << k << " expected=" << expected << "\n";
        return 1;
    }
    std::cout << "PASS GCNitAlkRate\n";
    return 0;
}

static int test_gcro2ho2_rate()
{
    Cantera::AnyMap node;
    node["a0"] = 1.0e-12;
    node["c0"] = -1500.0;
    node["a1"] = 2.0;
    node["order"] = 2;

    geoschem::GCRO2HO2Rate rate(node, Cantera::UnitStack());
    auto data = makeData(300.0, 1.0);

    double k = rate.evalFromStruct(data);
    double expected = 1.0e-12 * std::exp(-5.0) * (1.0 - std::exp(-0.49)) * MOL_CM3_PER_KMOL_M3;

    if (!approx_equal(k, expected, 1e-6)) {
        std::cerr << "FAIL GCRO2HO2Rate: k=" << k << " expected=" << expected << "\n";
        return 1;
    }
    std::cout << "PASS GCRO2HO2Rate\n";
    return 0;
}

static int test_gctemperaturebranch_rate()
{
    Cantera::AnyMap node;
    node["a0"] = 1.0e-12;
    node["c0"] = -1500.0;
    node["a1"] = 1.0;
    node["c1"] = -500.0;
    node["order"] = 2;

    geoschem::GCTemperatureBranchRate rate(node, Cantera::UnitStack());
    auto data = makeData(300.0, 1.0);

    double k = rate.evalFromStruct(data);
    double k0 = 1.0e-12 * std::exp(-5.0);
    double k1 = 1.0 * std::exp(-500.0 / 300.0);
    double expected = k0 / (1.0 + k1) * MOL_CM3_PER_KMOL_M3;

    if (!approx_equal(k, expected, 1e-6)) {
        std::cerr << "FAIL GCTemperatureBranchRate: k=" << k << " expected=" << expected << "\n";
        return 1;
    }
    std::cout << "PASS GCTemperatureBranchRate\n";
    return 0;
}

static int test_gctunnelingplus_rate()
{
    Cantera::AnyMap node;
    node["a0"] = 1.0e-12;
    node["b0"] = -1500.0;
    node["c0"] = -1.0e8;
    node["d0"] = 1.0;
    node["e0"] = 0.0;
    node["order"] = 2;

    geoschem::GCTunnelingPlusRate rate(node, Cantera::UnitStack());
    auto data = makeData(300.0, 1.0);

    double k = rate.evalFromStruct(data);
    double expected = 1.0e-12 * 1.0 * std::exp(-5.0) * std::exp(-1.0e8 / 27.0e6) * MOL_CM3_PER_KMOL_M3;

    if (!approx_equal(k, expected, 1e-6)) {
        std::cerr << "FAIL GCTunnelingPlusRate: k=" << k << " expected=" << expected << "\n";
        return 1;
    }
    std::cout << "PASS GCTunnelingPlusRate\n";
    return 0;
}

static int test_gcro2noadditionalcarbon_rate()
{
    Cantera::AnyMap node;
    node["a0"] = 1.0e-12;
    node["c0"] = -1500.0;
    node["a1"] = 2.0;
    node["branch"] = "A";
    node["order"] = 2;

    geoschem::GCRO2NoAdditionalCarbonRate rate(node, Cantera::UnitStack());
    auto data = makeData(300.0, 1.0);
    double M_cgs = data.C_SI * MOL_CM3_PER_KMOL_M3;

    double k = rate.evalFromStruct(data);
    double k0 = 1.0e-12 * std::exp(-1500.0 / 300.0);
    double xxyn = 1.94e-22 * std::exp(0.97 * 2.0) * M_cgs;
    double yyyn = 0.826 * std::pow(300.0 / 300.0, 8.1);
    double xyrat = xxyn / yyyn;
    double aaa = std::log10(std::max(xyrat, 1e-30));
    double zzyn = 1.0 / (1.0 + aaa * aaa);
    double rarb = (xxyn / (1.0 + xyrat)) * std::pow(0.411, zzyn);
    double fyrno3 = rarb / (1.0 + rarb);
    double expected = k0 * fyrno3 * MOL_CM3_PER_KMOL_M3;

    if (!approx_equal(k, expected, 1e-6)) {
        std::cerr << "FAIL GCRO2NoAdditionalCarbonRate: k=" << k << " expected=" << expected << "\n";
        return 1;
    }
    std::cout << "PASS GCRO2NoAdditionalCarbonRate\n";
    return 0;
}

static int test_gcho2ho2_rate()
{
    Cantera::AnyMap node;
    node["a0"] = 3.0e-13;
    node["c0"] = 460.0;
    node["a1"] = 2.1e-33;
    node["c1"] = 920.0;
    node["order"] = 2;

    geoschem::GCHO2HO2Rate rate(node, Cantera::UnitStack());
    auto data = makeData(300.0, 1.0);
    double M_cgs = data.C_SI * MOL_CM3_PER_KMOL_M3;

    double k = rate.evalFromStruct(data);
    double k0 = 3.0e-13 * std::exp(460.0 / 300.0);
    double k1 = 2.1e-33 * std::exp(920.0 / 300.0);
    double expected = (k0 + k1 * M_cgs) * MOL_CM3_PER_KMOL_M3;

    if (!approx_equal(k, expected, 1e-6)) {
        std::cerr << "FAIL GCHO2HO2Rate: k=" << k << " expected=" << expected << "\n";
        return 1;
    }
    std::cout << "PASS GCHO2HO2Rate\n";
    return 0;
}

static int test_gciso_rate()
{
    Cantera::AnyMap node;
    node["a0"] = 1.0e-12;
    node["b0"] = -1500.0;
    node["c0"] = 0.5;
    node["d0"] = 1.0e-11;
    node["e0"] = -2000.0;
    node["f0"] = 2.0;
    node["g0"] = -1000.0;
    node["branch"] = "1";
    node["order"] = 2;

    geoschem::GCISORate rate(node, Cantera::UnitStack());
    auto data = makeData(300.0, 1.0);

    double k = rate.evalFromStruct(data);
    double k0 = 1.0e-11 * std::exp(-2000.0 / 300.0) * std::exp(1.0e8 / (300.0 * 300.0 * 300.0));
    double k1 = 2.0 * std::exp(-1000.0 / 300.0);
    double k2 = 0.5 * k0 / (k0 + k1);
    double k_arr = 1.0e-12 * std::exp(-1500.0 / 300.0);
    double expected = k_arr * (1.0 - k2) * MOL_CM3_PER_KMOL_M3;

    if (!approx_equal(k, expected, 1e-6)) {
        std::cerr << "FAIL GCISORate: k=" << k << " expected=" << expected << "\n";
        return 1;
    }
    std::cout << "PASS GCISORate\n";
    return 0;
}

static int test_gcjplac_rate()
{
    Cantera::AnyMap node;
    node["a1"] = 6.9e-33;
    node["b1"] = 2.1;
    node["a2"] = 1.1e-12;
    node["b2"] = -1.3;
    node["a3"] = 1.85e-13;
    node["c3"] = -65.0;
    node["fv"] = 0.6;
    node["order"] = 2;

    geoschem::GCJPLAcRate rate(node, Cantera::UnitStack());
    auto data = makeData(300.0, 1.0);
    double M_cgs = data.C_SI * MOL_CM3_PER_KMOL_M3;

    double k = rate.evalFromStruct(data);
    double k300 = 300.0 / 300.0;
    double rlow = 6.9e-33 * std::pow(k300, 2.1) * M_cgs;
    double rhigh = 1.1e-12 * std::pow(k300, -1.3);
    double xyrat = rlow / rhigh;
    double blog = std::log10(std::max(xyrat, 1e-30));
    double fexp = 1.0 / (1.0 + blog * blog);
    double k1 = rlow * std::pow(0.6, fexp) / (1.0 + xyrat);
    double k2 = 1.85e-13 * std::exp(-65.0 / 300.0);
    double expected = k2 * (1.0 - k1 / rhigh) * MOL_CM3_PER_KMOL_M3;

    if (!approx_equal(k, expected, 1e-6)) {
        std::cerr << "FAIL GCJPLAcRate: k=" << k << " expected=" << expected << "\n";
        return 1;
    }
    std::cout << "PASS GCJPLAcRate\n";
    return 0;
}

static int test_gcjpleq_rate()
{
    Cantera::AnyMap node;
    node["a0"] = 6.6e-25;
    node["c0"] = 2502.0;
    node["a1"] = 2.2e-33;
    node["b1"] = 3.1;
    node["a2"] = 1.8e-10;
    node["b2"] = 0.0;
    node["fv"] = 0.6;
    node["order"] = 2;

    geoschem::GCJPLEqRate rate(node, Cantera::UnitStack());
    auto data = makeData(300.0, 1.0);
    double M_cgs = data.C_SI * MOL_CM3_PER_KMOL_M3;

    double k = rate.evalFromStruct(data);
    double k300 = 300.0 / 300.0;
    double rlow = 2.2e-33 * std::pow(k300, 3.1) * M_cgs;
    double rhigh = 1.8e-10 * std::pow(k300, 0.0);
    double xyrat = rlow / rhigh;
    double blog = std::log10(std::max(xyrat, 1e-30));
    double fexp = 1.0 / (1.0 + blog * blog);
    double k_falloff = rlow * std::pow(0.6, fexp) / (1.0 + xyrat);
    double k_back = 6.6e-25 * std::exp(2502.0 / 300.0);
    double expected = k_falloff / k_back * MOL_CM3_PER_KMOL_M3;

    if (!approx_equal(k, expected, 1e-6)) {
        std::cerr << "FAIL GCJPLEqRate: k=" << k << " expected=" << expected << "\n";
        return 1;
    }
    std::cout << "PASS GCJPLEqRate\n";
    return 0;
}

static int test_gcdmsoh_rate()
{
    Cantera::AnyMap node;
    node["a0"] = 8.2e-39;
    node["c0"] = 5376.0;
    node["a1"] = 1.05e-5;
    node["c1"] = 3644.0;
    node["order"] = 2;

    geoschem::GCDMSOhRate rate(node, Cantera::UnitStack());
    auto data = makeData(300.0, 1.0);
    double M_cgs = data.C_SI * MOL_CM3_PER_KMOL_M3;

    double k = rate.evalFromStruct(data);
    double expected = (8.2e-39 * std::exp(5376.0 / 300.0) * M_cgs * 0.2095) /
                      (1.0 + 1.05e-5 * std::exp(3644.0 / 300.0) * 0.2095);
    expected *= MOL_CM3_PER_KMOL_M3;

    if (!approx_equal(k, expected, 1e-6)) {
        std::cerr << "FAIL GCDMSOhRate: k=" << k << " expected=" << expected << "\n";
        return 1;
    }
    std::cout << "PASS GCDMSOhRate\n";
    return 0;
}

static int test_gcglyxno3_rate()
{
    Cantera::AnyMap node;
    node["a0"] = 1.4e-12;
    node["c0"] = -1860.0;
    node["order"] = 2;

    geoschem::GCGlyxNO3Rate rate(node, Cantera::UnitStack());
    auto data = makeData(300.0, 1.0);
    double M_cgs = data.C_SI * MOL_CM3_PER_KMOL_M3;

    double k = rate.evalFromStruct(data);
    double O2 = M_cgs * 0.2095;
    double expected = 1.4e-12 * std::exp(-1860.0 / 300.0) * (O2 + 3.5e18) / (2.0 * O2 + 3.5e18);
    expected *= MOL_CM3_PER_KMOL_M3;

    if (!approx_equal(k, expected, 1e-6)) {
        std::cerr << "FAIL GCGlyxNO3Rate: k=" << k << " expected=" << expected << "\n";
        return 1;
    }
    std::cout << "PASS GCGlyxNO3Rate\n";
    return 0;
}

static int test_gcglycoh_rate()
{
    Cantera::AnyMap node;
    node["a0"] = 1.0e-12;
    node["branch"] = "A";
    node["order"] = 2;

    geoschem::GCGlycohRate rate(node, Cantera::UnitStack());
    auto data = makeData(300.0, 1.0);

    double k = rate.evalFromStruct(data);
    double frac = std::max(1.0 - 11.0729 * std::exp(-300.0 / 73.0), 0.0);
    double expected = 1.0e-12 * frac * MOL_CM3_PER_KMOL_M3;

    if (!approx_equal(k, expected, 1e-6)) {
        std::cerr << "FAIL GCGlycohRate: k=" << k << " expected=" << expected << "\n";
        return 1;
    }
    std::cout << "PASS GCGlycohRate\n";
    return 0;
}

static int test_gchacoh_rate()
{
    Cantera::AnyMap node;
    node["a0"] = 2.0e-12;
    node["c0"] = 320.0;
    node["branch"] = "A";
    node["order"] = 2;

    geoschem::GCHacohRate rate(node, Cantera::UnitStack());
    auto data = makeData(300.0, 1.0);

    double k = rate.evalFromStruct(data);
    double k0 = 2.0e-12 * std::exp(320.0 / 300.0);
    double frac = std::max(1.0 - 23.7 * std::exp(-300.0 / 60.0), 0.0);
    double expected = k0 * frac * MOL_CM3_PER_KMOL_M3;

    if (!approx_equal(k, expected, 1e-6)) {
        std::cerr << "FAIL GCHacohRate: k=" << k << " expected=" << expected << "\n";
        return 1;
    }
    std::cout << "PASS GCHacohRate\n";
    return 0;
}

int main()
{
    geoschem::registerAllGeoschemRates();

    int failures = 0;
    failures += test_gcepo_rate();
    failures += test_gcnitalk_rate();
    failures += test_gcro2ho2_rate();
    failures += test_gctemperaturebranch_rate();
    failures += test_gctunnelingplus_rate();
    failures += test_gcro2noadditionalcarbon_rate();
    failures += test_gcho2ho2_rate();
    failures += test_gciso_rate();
    failures += test_gcjplac_rate();
    failures += test_gcjpleq_rate();
    failures += test_gcdmsoh_rate();
    failures += test_gcglyxno3_rate();
    failures += test_gcglycoh_rate();
    failures += test_gchacoh_rate();

    if (failures == 0) {
        std::cout << "\nAll tests PASSED\n";
    } else {
        std::cerr << "\n" << failures << " test(s) FAILED\n";
    }
    return failures;
}
