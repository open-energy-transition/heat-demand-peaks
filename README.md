<!--
SPDX-FileCopyrightText:  Open Energy Transition gGmbH

SPDX-License-Identifier: AGPL-3.0-or-later
-->

# heat-demand-peaks


<img src="https://github.com/open-energy-transition/heat-demand-peaks/assets/53824825/d305974e-030f-46f9-8b7c-9d7d276a81a3" alt="Open Energy Transition Logo" width="260" height="100" align="right">
<img src="https://github.com/open-energy-transition/heat-demand-peaks/assets/53824825/4470a2e7-42eb-4f97-81e6-7d58de1042e5" alt="Eurima Logo" width="240" height="90">
<img src="https://github.com/open-energy-transition/heat-demand-peaks/assets/53824825/bcf1713b-39e7-463e-a4c5-99f7310e140a" alt="ECF Logo" width="200" height="100">
<img src="https://github.com/open-energy-transition/heat-demand-peaks/assets/53824825/b2a6782b-28db-4ae2-be26-22e97e058b14" alt="ECI Logo" width="260" height="85">
<br>
<br>

[![REUSE status](https://api.reuse.software/badge/github.com/open-energy-transition/heat-demand-peaks)](https://api.reuse.software/info/github.com/open-energy-transition/heat-demand-peaks)
[![REUSE Compliance Check](https://github.com/open-energy-transition/heat-demand-peaks/actions/workflows/reuse-compliance.yml/badge.svg?event=schedule)](https://github.com/open-energy-transition/heat-demand-peaks/actions/workflows/reuse-compliance.yml)

The project, commissioned by the EEE consortium  and supported by Open Energy Transition (OET), aims to assess the impact of various energy efficiency measures on the European energy system. This study focuses on energy affordability, social and household impacts, and industry considerations in the context of the EU's target of 90-95% emissions reduction by 2040. Utilizing the PyPSA-Eur integrated energy system planning tool, the project evaluates the effectiveness of different renovation scenarios, energy management measures, and demand-side flexibility measures in reducing energy generation needs, flattening the peak demand curve, and influencing energy prices. The results provide insights into the benefits of isolated and combined efficiency measures, contributing to data-driven decision-making in energy policy and planning. The project commenced in January 2024 and is expected to conclude by July 2024.

The study is developed as an extension to the PyPSA-Eur model in this repository.

# Repository Structure

- `submodules` contains the relevant submodules `PyPSA-Eur` and `technology-data`.
- `configs` contains all relevant configuration files. in `EEE_study`, there are all relevant config files for this study, while `Zeyen_etal` contains config files to reproduce [previously published](https://doi.org/10.1016/j.energy.2021.120784) results; `config.plot.yaml` contains network parameters for plotting and network modifications.
- `plots` contains some scripts to generate a few plots for model evaluation purposes
- `scripts` contains scripts that modify existing results in order to create new scenarios

# Differences compared to PDS-1

The PyPSA-Eur submodule (branch `heat-demand-peaks`) is based on a recent upstream version instead of the 2024 version used for PDS-1 (EEE-1). `configs/EEE_study/config.legacy_default.yaml` (`--legacy`) restores the old defaults where possible, but some differences remain on purpose:

- **Upstream updates**: current data sources and processing (e.g. Swiss energy balances, CO2 prices), the `tes` option is now `ttes` (pit storage `ptes` disabled), and custom power plants and costs are read from `data/`.
- **Solid biomass**: PDS-1 subtracted the industrial solid biomass demand from the potentials although industry was modelled, which counted it twice (bug). This is fixed, so more solid biomass is available. PDS-1 had no split into sustainable and unsustainable biomass: the full ENSPRESO potential was available in every year, and `scripts/run.py` increased all biomass potentials by 20% in 2050. `config.legacy_default.yaml` reproduces this with `biomass: share_unsustainable_use_retained: 0` and `share_sustainable_potential_available: 1` (1.2 in 2050) for all years. Without `--legacy`, the upstream defaults apply (unsustainable biomass phased out and sustainable biomass phased in until 2040). Municipal waste was counted as solid biomass in PDS-1; it is now a separate class and disabled (`sector: municipal_solid_waste: false`). Swiss potentials are not scaled. EU totals (rigid scenario):

  | Year | PDS-1 solid biomass [TWh] | Current solid biomass [TWh] |
  |------|---------------------------|-----------------------------|
  | 2030 | ~649                      | 1049                        |
  | 2040 | ~496                      | 1024                        |
  | 2050 | ~622                      | 1228                        |

  PDS-1 values are reconstructed (ENSPRESO potentials incl. municipal waste, x1.2 in 2050, minus industrial solid biomass demand), since the original files are not available.
- **WWHRS**: the investment cost is annualised correctly (`cost × annuity × households`), and WWHRS are sized on the thermal hot water demand (incl. heating efficiencies) instead of final energy, which reduces their potential by about 30%. Savings follow the hot water demand profile, which is flat in PyPSA-Eur, so this does not change results.

# Installation and Usage

## 1. Installation

Clone the repository including its submodules:

    git clone --recurse-submodules https://github.com/open-energy-transition/heat-demand-peaks

Install the dependencies of PyPSA-Eur. The preferred method is [pixi](https://pixi.sh/latest/): activate the environment from the submodule and return to the repository root:

    cd submodules/pypsa-eur
    pixi shell
    cd ../..

Alternatively, create a `conda` environment from the locked environment file for your platform (e.g. Linux):

    conda create -n pypsa-eur --file submodules/pypsa-eur/envs/default_linux-64.pin.txt
    conda activate pypsa-eur

See the [PyPSA-Eur installation guide](https://pypsa-eur.readthedocs.io/en/latest/installation.html) for details.

* **Note!** Unless stated otherwise, all commands below are run from the repository root (`heat-demand-peaks`) with the environment activated. In non-interactive jobs (e.g. SLURM), you can use `pixi run --manifest-path submodules/pypsa-eur/pixi.toml python scripts/run.py ...` instead of `pixi shell`.

## 2. Running scenarios

Before running the scenarios, it is important to know their short working names used in the code. The table below provides the mapping between official scenario names and correspoding short names utilized in the code. To run the scenarios, refer to the coding names.

|Scenario name                                |Coding name      |
|---------------------------------------------|-----------------|
|Optimal Retrofitting & Optimal Heating (OROH)|flexible         |
|Optimal Retrofitting & Green Heating (ORGH)  |retro_tes        |
|Limited Retrofitting & Optimal Heating (LROH)|flexible-moderate|
|No Retrofitting & Green Heating (NRGH)       |rigid            |
|Business as Usual (BAU)                      |BAU              |

**Note!** Running the scenarios requires a high-performance computing environment, as well as a [Gurobi license](https://www.gurobi.com/downloads/gurobi-software/).

### 2.1. Running scenarios using *automated workflow* (the easy way)

`scripts/run.py` is run from the repository root and runs the full pipeline for each scenario/horizon:

0. Copies the custom busmap (`data/busmaps/`) into the submodule (automatic, no manual step needed)
1. **Compose** the network (`resources/{run}/networks/composed_{horizon}.nc`)
2. Optionally transfer capacities / set moderate retrofitting / fix retrofitting for improved COP
3. **Solve** the network (`results/{run}/networks/solved_{horizon}.nc`)

To run all scenarios for all horizons, run:

    python scripts/run.py --legacy

To run the simulations for specific scenario for several horizons at once (e.g. *Optimal Renovation & Optimal Heating (OROH)* scenario), run:

    python scripts/run.py -s flexible -c 2040 --legacy

where `-s` is a mandatory flag used for the scenario selection. Use the coding name of corresponding scenario from the table to trigger the execution. `-c` flag (optional) speficies from which planning horizon the simulations should start. So if `-c 2040` is given, then 2040 and 2050 horizons will be simulated consequitively; if not specified, then 2030 is used as a starting year by default. `-c` flag is useful when simulation is interupted and it needs to be re-run from certain horizon. For *BAU* scenario, using only `-s BAU` without horizon definition is sufficient.

To simulate a single horizon for the scenario (e.g. *Limited Retrofitting & Optimal Heating* scenario for 2050), use `-y` flag as follows:

    python scripts/run.py -s flexible-moderate -y 2050 --legacy

* **Note!** To run *Limited Renovation & Optimal Heating* (`flexible-moderate`) scenario, the simulation results for *Optimal Renovation & Optimal Heating* (`flexible`) scenario must be present.

* **Note!** For EEE-study reproduction, pass `--legacy` so `configs/EEE_study/config.legacy_default.yaml` is applied before the scenario config (pinning old pypsa-eur defaults). Omit `--legacy` for future studies that should use current upstream defaults, optionally overridden only by your scenario YAML.

* **Note!** `--legacy` reproduces the PDS-1 (EEE-1) setup as closely as possible, but results are not identical. See [Differences compared to PDS-1](#differences-compared-to-pds-1).

The available flags and their details are presented in table below:

|Flag                  |Default   |Description        |Status    |
|----------------------|----------|-------------------|----------|
|`-s`, `--scenario`    |n/a       |Selects scenario   |required  |
|`-c`, `--continue`    |2030      |Selects horizon from which simulation starts (used in simulating multiple horizons). If 2030 is selected, then 2030, 2040, and 2050 is simulated consecutively. If 2040 is selected, then 2040 and 2050 is simulated.|optional  |
|`-y`, `--year`        |n/a       |Selects a single horizon to be simulated. If both `-c` and `-y` are prodived occasionally, then priority is given to `-y`.|optional  |
|`-i`, `--improved_cop`|true      |Enables/disables improved COP workflow. By default, improved COP for heat pumps is used.|optional  |
|`--legacy`            |off       |Includes `configs/EEE_study/config.legacy_default.yaml` before the scenario config (EEE reproduction). Without it, only the scenario config overlays upstream defaults.|optional  |

### 2.2. Running scenarios *manually* using `snakemake` (the hard way)

#### A. Compose and solve the network

First, copy the custom busmap into the submodule (done automatically by `scripts/run.py`):

    mkdir -p submodules/pypsa-eur/data/busmaps
    cp data/busmaps/simplified_48_entsoegridkit.csv submodules/pypsa-eur/data/busmaps/

To run a particular configuration (e.g. rigid 2030), navigate to the `pypsa-eur` directory:

    cd submodules/pypsa-eur

Compose the sector-coupled network (include the legacy overlay for EEE reproduction):

    snakemake -call resources/rigid/networks/composed_2030.nc --configfile ../../configs/EEE_study/config.legacy_default.yaml ../../configs/EEE_study/config.rigid-industry_2030.yaml

Solve the composed network:

    snakemake -call results/rigid/networks/solved_2030.nc --configfile ../../configs/EEE_study/config.legacy_default.yaml ../../configs/EEE_study/config.rigid-industry_2030.yaml

Omit `config.legacy_default.yaml` for future studies that should follow current upstream defaults. Please follow the documentation of PyPSA-Eur for more details.

#### B. Setting nominal capacities of retrofitting for *Limited Renovation & Optimal Heating (LROH)* scenario

The nominal capacities of retrofitting for *Limited Renovation & Optimal Heating (LROH)* (flexible-moderate) scenario is set by running:

    snakemake -call set_moderate_retrofitting

* **Note!** This and the following `snakemake` commands must be run in `heat-demand-peaks` base directory (not `pypsa-eur` submodule). The command needs to be run after composing the network, before solving it.

This command will set `p_nom` for moderate retrofitting network as a half of `p_nom_opt` of solved *Optimal Renovation and Heating* (flexible) scenario. The network parameters, such as `clusters` and `planning_horizon`, are defined in `moderate_retrofitting` section of `configs/config.plot.yaml`. 

As an alternative, the nominal capacities for moderate retrofitting scenario can be set by running the command with wildcards (e.g. scenario for 2030 with 48 clusters):

    snakemake -call scripts/logs/set_moderate_retrofitting_48_2030.txt --force

The resultant file in `scripts/logs/set_moderate_retrofitting_48_2030.txt` contains `Success` parameter which indicates the success status of executed rule. Here, `--force` flag is used to forcefully re-execute the rule.

#### C. Transfering optimal capacities to future horizons

After optimizing scenarios for one horizon, it is important to transfer optimal generation and store capacities into future horizons. To do so, configure `planning_horizon` in `set_capacities` section of `configs/config.plot.yaml` to horizon of interest. By default, `2040` is set as `planning_horizon` in `set_capacities`, which helps to transfer `p_nom_opt` values from solved networks of 2030 into `p_nom_min` of corresponding generators and stores of the composed (unsolved) network of 2040. The optimal capacities are transfered to corresponding scenarios. To set `p_nom_min` for all scenarios of 2040, run:

    snakemake -call set_capacities

* **Note!** The command needs to be run after composing the network, but before solving it.

To set minimum capacities for specific scenario (e.g. flexible scenario of 2050 with 48 clusters), you can run run:

    snakemake -call scripts/logs/set_capacities_48_2050_flexible.txt

The resultant file in `scripts/logs/set_capacities_48_2050_flexible.txt` contains `Success` parameter which indicates the success status of executed rule.

#### D. Utilizing improved COP for heat pumps in scenarios with building retrofitting

To use the workflow of improved COP, solve the network regularly and determine the heat saved ratio by building retrofitting from the solved network. Use the ratio to compute sink temperature:

    heat_pump_sink_T_individual_heating = (55 - 21) * (1 - heat_saved_ratio) + 21

Update the `heat_pump_sink_T_individual_heating` parameter in the corresponding configuration file. Then compose the network again and set capacities from the previous horizon. To set retrofitting capacities from the first run to the current run, execute:

    snakemake -call improve_cops_after_renovation

Finally, solve the updated composed network.

### 3. Plotting

To visualize the simulation results, the following list of `snakemake` rules can be used. 

|Rule name                    |Description        |
|-----------------------------|-------------------|
|`plot_total_costs`           |Plots total costs and optimal capacities of technologies and provides the results in a tabular form|
|`plot_electricity_bills`     |Plots electricity bills per household and energy price per MWh|
|`plot_electricity_for_heats` |Plots electricity and gas consumption profiles to cover heat demands|
|`plot_electricity_generations`|Plots electricity generation mix|
|`plot_curtailments`          |Plots total curtailment and provides detailed curtailment for renewables in a tabular form|
|`plot_hydrogen_productions`  |Plots hydrogen generation and electricity used for its production and provides the results in a tabular form|
|`plot_heat_tech_ratios`      |Plots optimal capacities (GW<sub>el</sub>) of heat generation technologies, such as gas boilers, heat pumps, and resistive heaters|
|`plot_COP`                   |Plots coefficient of performance (COP) for heat pumps|
|`plot_co2_levels`            |Plots CO<sub>2</sub> balances and provides the results in a tabular form|
|`plot_historic_generation`   |Plots historic electricity generation mix for 2022 from [1]|
|`plot_transmission_congestions`|Plots transmission lines congestion|
|`plot_all`                   |Plots all abovementioned figures|
|`get_heat_pumps`             |Provodes estimated heat pumps amount in a tabualr form|
|`get_infra_savings`          |Provides infrastructure savings interms of costs and capacities in a tabular form|

[1] How is EU electricity produced and sold? URL: https://www.consilium.europa.eu/en/infographics/how-is-eu-electricity-produced-and-sold/

To demonstrate how to use the plotting rules to visualize the total system cost for various planning horizons (e.g., 2030, 2040, and 2050) as specified in the `config.plot.yaml` file, run the following command:

    snakemake -call plot_total_costs

**Note!** The total costs will be plotted only for scenarios where the solved networks are present. `--forceall` flag can be used to regenerate and overwrite the already existing plots.

As another example, to estimate number of heat pumps and generate table for all horizons and clusters specified in `config.plot.yaml`, run:

    snakemake -call get_heat_pumps

To generate all aforementioned plots and tables at once, run:

    snakemake -call plot_all --forceall

**Note!** `--forceall` flag is used to force a rerun of rule.
