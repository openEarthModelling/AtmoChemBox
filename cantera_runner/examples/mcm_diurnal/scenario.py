"""Shared physical inputs, with concentrations expressed in wet ppbv."""

import math

TEMPERATURE = 298.15
PRESSURE = 101325.0
AIR_CGS = PRESSURE / (1.380649e-23 * TEMPERATURE) / 1e6
WATER = 0.01
OXYGEN = 0.2079
DAY = 86400
OUTPUT_STEP = 60
CONTINUOUS_MAX_STEP = 600
INITIAL = {"O3": 40.0, "NO": 0.2, "NO2": 1.0, "C5H8": 2.0, "CO": 100.0}
DAYTIME = INITIAL | {
    "O": 1e-3, "O1D": 1e-7, "OH": 1e-3, "HO2": 0.02, "NO3": 0.02,
    "N2O5": 0.05, "HNO3": 0.1, "H2O2": 0.1, "PAN": 0.1, "HCHO": 1.0,
    "MACR": 0.2, "MVK": 0.2, "CH3O2": 0.04, "ISOPBO2": 0.02,
    "ISOPDO2": 0.02, "ISOPBOOH": 0.1, "ISOPDOOH": 0.1, "IEPOXB": 0.05,
    "MC3ODBCO2H": 0.1,
}
TARGETS = {s: (s,) for s in ("O3", "NO", "NO2", "C5H8", "OH", "HO2")} | {
    "ISOPOOH": ("ISOP34OOH", "ISOPAOOH", "ISOPBOOH", "ISOPCOOH", "ISOPDOOH", "NISOPOOH"),
    "IEPOX": ("IEPOXA", "IEPOXB", "IEPOXC", "HIEPOXB"),
}
MONITORS = tuple(s for group in TARGETS.values() for s in group)


def zenith(seconds):
    """Solar zenith angle in radians at 35° N and zero declination."""
    t = seconds % DAY
    if not 21600 < t < 64800:
        return math.pi / 2
    return math.acos(math.cos(math.radians(35)) * math.cos(math.tau * (t / DAY - 0.5)))


def validate_checkpoints(checkpoints, start, end):
    if checkpoints and (checkpoints[0] <= start or checkpoints[-1] != end
                        or any(b <= a for a, b in zip(checkpoints, checkpoints[1:]))):
        raise ValueError("Expected increasing checkpoints after the start and ending at the run end")


def write_fortran_input(path, concentrations, start, end, step, rtol, atol, *, checkpoints=()):
    validate_checkpoints(checkpoints, start, end)
    if (end - start) % step:
        raise ValueError("The forcing interval must divide the run duration")
    times = range(start, end + 1, step)
    with path.open("w") as file:
        print(TEMPERATURE, AIR_CGS, WATER, OXYGEN, rtol, atol, file=file)
        print(start, end, step, 0 if checkpoints else OUTPUT_STEP, file=file)
        print(len(concentrations), file=file)
        for name, concentration in concentrations.items():
            print(name, concentration, file=file)
        print(len(MONITORS), file=file)
        for name in MONITORS:
            print(name, file=file)
        for time in times:
            print(time, zenith(time), file=file)
        if checkpoints:
            print(len(checkpoints), CONTINUOUS_MAX_STEP, file=file)
            for time in checkpoints:
                print(time, file=file)


def physical_settings():
    return dict(temperature_K=TEMPERATURE, pressure_Pa=PRESSURE, water_fraction=WATER,
                oxygen_fraction=OXYGEN, latitude_deg=35, declination_deg=0)
