# Third-party material

The [MIT License](LICENSE) covers the authors' original code. The materials
below are governed by their upstream terms.

## Upstream terms identified

| Material | Repository paths | Terms and notices |
|---|---|---|
| GEOS-Chem mechanisms and host code | `origin_mechanisms/geoschem_14.5.0/`, `origin_mechanisms/geoschem_14.8.0/`, corresponding YAML in `mechanisms/`, and GEOS-Chem code in `kpp_reference_box/{host_src,mech}/` | GEOS-Chem's own code is MIT. Keep its [upstream license and component notices](LICENSES/GEOS-Chem.txt) with copies and conversions. The full notice is identical at [the 14.5.0 tag](https://github.com/geoschem/geos-chem/blob/14.5.0/LICENSE.txt), [the 14.5.0 family snapshot](https://github.com/geoschem/geos-chem/blob/fa0c2354f1/LICENSE.txt) and [the 14.8.0 tag](https://github.com/geoschem/geos-chem/blob/14.8.0/LICENSE.txt). See the QFYAML and KPP rows for separate components. |
| QFYAML | `kpp_reference_box/host_src/Headers/qfyaml_mod.F90` | GPLv3, per the QFYAML section of the [GEOS-Chem notice](LICENSES/GEOS-Chem.txt). GEOS-Chem also lists Fast-J, Fast-JX and Cloud-J code separately under GPLv3. |
| KPP atom list | `atoms.kpp` in both GEOS-Chem source directories and in `kpp_reference_box/mech/` | All three copies match [KPP's `models/atoms.kpp` at `196256c84e`](https://github.com/KineticPreProcessor/KPP/blob/196256c84e/models/atoms.kpp). Retain the [KPP GPLv3 license](LICENSES/KPP.txt) with these copies. |
| WRF-Chem KPP mechanisms | `origin_mechanisms/wrf_chem_v4.8.0/` and derived YAML in `mechanisms/wrf_chem_v4.8.0/` | NCAR and UCAR consider [WRF v4.8.0](https://github.com/wrf-model/WRF/blob/v4.8.0/LICENSE.txt) to be in the public domain and ask users to retain their notice with copies. The [local notice](origin_mechanisms/wrf_chem_v4.8.0/LICENSE.txt) matches that release. |

See the [mechanism provenance index](origin_mechanisms/README.md) for
upstream paths, source versions and conversion commands. The host-source
[provenance notes](kpp_reference_box/host_src/NOTES.md) identify the Fortran
files used by the reference box. Review the terms for that component as a
whole before distributing a compiled reference-box executable.

## Upstream terms not specified

### FIXCIT chamber observations

The [Penn State Data Commons record](https://doi.org/10.26208/1HV3-4S20),
its DOI metadata, and the downloaded archive of Brune et al. (2024) were
checked. No explicit redistribution terms were found. Cite the dataset DOI
and Brune et al. (2024, *ACS Earth and Space Chemistry*, 8, 2256–2269).

Materials from this source include the exported observation table
(`d789025_wide.csv`), the experiment window table (`experiment_metadata.csv`),
and archived results that reproduce observations or extracted values
(`fig4_mcm_vs_fixcit.csv`, `Fig4.png`, and the FIXCIT `peak_ratios.csv`
tables). The [FIXCIT input guide](cantera_runner/examples/fixcit/data/README.md)
documents local regeneration from the upstream archive.

### Master Chemical Mechanism v3.3.1

The [MCM export](https://mcm.york.ac.uk/MCM/export) provides KPP files and
`constants_mcm.f90`. The [citation instructions](https://mcm.york.ac.uk/MCM/about/cite)
specify the MCM site and the relevant mechanism papers. The export headers
and the upstream pages reviewed did not give explicit redistribution terms.
The [GECKO-A Zenodo deposit](https://doi.org/10.5281/zenodo.23034925),
co-authored by MCM developers, lists CC BY 4.0 for a deposit that includes
MCM v3.3.1 in GECKO-A format. That record identifies a different distribution
of the mechanism.

The files used here are the isoprene KPP export and Fortran constants in
`origin_mechanisms/mcm_v3.3.1/`, plus the converted YAML in
`mechanisms/mcm_v3.3.1/` and
`cantera_runner/examples/fixcit/mechanism/mcm_isoprene_ch3ono_chamber.yaml`.
The YAML includes the variants used by Cantera and Julia. This repository
does not assign its MIT License to the upstream MCM material.
