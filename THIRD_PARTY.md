# Third-party material

The MIT License (LICENSE) covers the code written by the AtmoCantera authors.
The repository also contains material that comes from other sources. That
material keeps its own terms and is not covered by the MIT License.

| Material | Where | Source | Terms |
|---|---|---|---|
| Observations and chamber conditions of the FIXCIT experiment, fetched and converted locally for the chamber benchmark | `cantera_runner/examples/fixcit/data/d789025_wide.csv` | Model-input archive of Brune et al. (2024), Penn State Data Commons, https://doi.org/10.26208/1HV3-4S20 | The dataset is published without a licence text. The table is a direct export of one file of that archive; it is not redistributed but derived locally by `bash paper_v1.0/reproduce.sh input`. Cite the DOI and the paper (Brune et al., 2024, ACS Earth Space Chem., 8, 2256–2269) when you use the data. |
| Master Chemical Mechanism, MCM v3.3.1: KPP export, rate-constant module, and the Cantera YAML files converted from them | `origin_mechanisms/mcm_v3.3.1/`, `mechanisms/mcm_v3.3.1/`, `cantera_runner/examples/fixcit/mcm_isoprene_ch3ono_chamber.yaml` | MCM website, http://mcm.york.ac.uk/ (University of York) | The export files ask for a citation of the MCM website and of the mechanism construction papers in any publication that uses the information; no licence text is given. |
| GEOS-Chem KPP mechanisms, version 14.5.0 and 14.8.0 | `origin_mechanisms/geoschem_14.5.0/`, `origin_mechanisms/geoschem_14.8.0/` | https://github.com/geoschem/geos-chem, tags 14.5.0 and 14.8.0 | MIT License |
| WRF-Chem KPP mechanisms, version 4.8.0 | `origin_mechanisms/wrf_chem_v4.8.0/` | https://github.com/wrf-model/WRF, tag v4.8.0 | NCAR/UCAR license, `origin_mechanisms/wrf_chem_v4.8.0/LICENSE.txt` |

The provenance of every vendored file (upstream URL, tag or commit, copy
date, md5) is recorded in the `NOTES.md` of its directory and in
`origin_mechanisms/README.md`.
