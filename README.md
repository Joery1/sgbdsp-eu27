# SGBDSP-EU27: an EU27 input–output planning model with basin–seasonal water limits

Code and input data for:

> Zha, L., Chen, H., Chen, S. (2026). Where should irrigation modernisation go? Basin–seasonal water accounts and the cost of reducing over-abstraction in the European Union. *Environmental Modelling & Software* (submitted).

An EU-level planner chooses final demand for EU production (within ±5% of a 2030 reference) and the adoption of water-saving technologies in the EU27 part of the EXIOBASE 3.11.2 multi-regional input–output table, maximising EU value added net of a penalty on over-abstraction. Linear programmes are solved with HiGHS. Water constraints are set for 412 sub-basin fragments and four quarters:

- a water-stress limit based on the EEA Water Exploitation Index plus (WEI+ ≤ θ, θ = 0.4);
- a vine-copula joint summer reliability constraint for Spain, France and Italy;
- four water-saving technologies (efficient irrigation, dry cooling, wind and solar power, industrial water recycling) and alternative water (desalination, reuse);
- a 2030 baseline calibrated to the EU Reference Scenario 2020;
- efficient irrigation placed either as a national programme (spread over fragments with fixed shares) or targeted by fragment or river-basin group.

Plans are compared across seven designs that differ in the resolution of the water accounts (national–annual, national–quarterly, sub-basin–quarterly) and the placement of efficient irrigation, and every plan is evaluated under the sub-basin–quarterly rule. A hierarchical (bi-level) version of the model, in which an EU-level leader and food, energy and ecosystem followers reach a fuzzy compromise, is reported in the Supplementary Material.

Repository: https://github.com/Joery1/sgbdsp-eu27 · Results archive: https://github.com/Joery1/sgbdsp-eu27/releases/tag/v1.1.0

**Changes in v1.1.0.** Single-level plan designs and basin-targeted efficient irrigation (`costeff_scale.py`, switches `TARGET`, `FRAGMULT`, `TGTGROUP`); diagnostics of the reliability rows, fragment-level evaluation and carbon controls; run scripts `run_awm.sh` and `outputs_awm.sh`. The summer reliability rows now protect the 2030 reference abstraction (`CHANCE_ND=2`) rather than the 2017 level, because under fixed-share mapping the 2030 reference can itself exceed a 2017-based row, and a binding row in one small fragment then caps the whole country's agricultural withdrawal; `CHANCE_ND=1` reproduces the v1.0.0 rule.

## Layout

| Path | Content |
|---|---|
| `eu27/` | Model, input preparation, run scripts and analyses (Python and bash) |
| `eu27/data/` | Shipped public inputs: Eurostat, EEA WEI+ and sub-basin geometry, EU Reference Scenario 2020 extract |
| `copula.py` | Marginal fitting, three-dimensional vine copula, joint violation probabilities |
| `technology.py` | Technology-choice machinery (alternative input columns for adopting nodes); the EU parameters and their sources are set in `model_eu.py` |
| `external/` | Place for EXIOBASE 3.11.2 (not redistributed, see below) |
| `environment.yml`, `requirements.txt` | Python environment |

Generated at run time: `eu27/cache/` (about 0.9 GB of EXIOBASE-derived arrays), `eu27/results/` and `eu27/figures_2030/`.

## Requirements

- **Software:** Python 3.12 with NumPy, pandas, SciPy (≥ 1.9; HiGHS is called through `scipy.optimize.linprog`), Matplotlib, openpyxl and pyarrow; bash for the run scripts. All are free and open source; no commercial solver is needed.
- **Hardware:** no special hardware; the results were produced on a laptop with an Apple M5 processor (10 cores), 32 GB RAM and macOS. Disk: about 0.7 GB for the unzipped EXIOBASE 2017 tables and 0.9 GB for the cache.
- **Run time** on that machine: input preparation a few minutes; the hierarchical runs and Supplementary tables (`run_all_2030.sh`, about 100 model configurations of 12 scenarios each, 4 scenario processes per configuration, two streams in parallel) about 40 minutes; the single-level plan designs (`run_awm.sh`, 111 configurations) about 40 minutes. The two scripts can run at the same time; run together, they finished in about 40 minutes.

Create the environment with conda (or `pip install -r requirements.txt`):

```bash
conda env create -f environment.yml
conda activate sgbdsp-eu27
```

## External data: EXIOBASE 3.11.2

EXIOBASE is released under a customised CC BY-NC-SA licence and is not redistributed here. Download `IOT_2017_ixi.zip` from the EXIOBASE 3.11.2 Zenodo record (https://zenodo.org/records/23039074) and unzip it into `external/IOT_2017_ixi/`, or point the environment variable `EXIOBASE_DIR` to the unzipped folder. The folder must contain `Z.txt`, `Y.txt`, `x.txt` and the satellite folders (`water/`, `air_emissions/`, `nutrients/`, `factor_inputs/`, `land/`).

## Reproducing the results

Run from `eu27/`:

```bash
python prepare_eu.py        # EXIOBASE 2017 -> cache/inputs.npz, results/meta.json, national water-resource series
python basins_eu.py         # 412 sub-basin fragments x 4 quarters (EEA WEI+ 2002-2014) -> results/basins/
python basin_groups.py      # river-basin groups for targeting by group -> results/basins/fragment_river_groups.csv
python copula_eu.py         # marginals, flow levels and the ES-FR-IT vine copula
python calib2030.py         # 2030 baseline (EU Reference Scenario 2020) -> cache/inputs_2030.npz
python validate_water.py    # EXIOBASE vs Eurostat water abstraction (Table S7)
bash run_all_2030.sh        # hierarchical runs, cross-scale evaluation, verification and Supplementary tables
bash run_awm.sh             # single-level plan designs, sensitivity runs, diagnostics and carbon controls
bash outputs_awm.sh         # tables, numbers and figures of the article (figures_awm/)
```

The run scripts call `python`; set `PY=/path/to/python` to use another interpreter. Logs go to `results/logs2030/` and `results/logs_awm/`.

The shipped inputs can be regenerated with the data scripts (the paper used the shipped versions; newer downloads may differ because the sources are revised):

```bash
python fetch_eurostat.py --download   # Eurostat env_wat_res, env_wat_abs, env_air_gge, nama_10_gdp
python fetch_wei.py                   # EEA WEI+ sub-basins 2002-2014, outlets and outlines (ArcGIS service)
python prepare_ref2020.py ref2020_energy-transport-ghg.xlsx   # EU Reference Scenario 2020 country results
```

### Running a single configuration

`costeff_scale.py` takes `KEY=value` arguments, solves the single-level and hierarchical plans of one design for the 12 scenarios and writes `results/crosseval/costeff_<tag>.csv` (by scenario and country; `costeff_frag_<tag>.csv` by fragment for targeted designs). The tag lists the switches in the order given. The central sub-basin–quarterly designs of the paper are

```bash
python costeff_scale.py YEAR=2030 EFLOW=1 DELTA=0.05 CAPBOUND=1 DESIGN=2 CO2CAP=1 PRDRY=0 BASIN=1 CO2CAP_POWER=0 JOBS=4            # BQ-U
python costeff_scale.py YEAR=2030 EFLOW=1 DELTA=0.05 CAPBOUND=1 DESIGN=2 CO2CAP=1 PRDRY=0 BASIN=1 CO2CAP_POWER=0 TARGET=2 JOBS=4   # BQ-T
```

`model_eu.py` takes the same arguments and writes `results/scenario_results_<tag>.csv` and `results/province_results_<tag>.csv` for the hierarchical version.

Main switches (defaults in the header of `model_eu.py`; the defaults there are those of the 2017 prototype, so always pass the values above):

| Switch | Meaning |
|---|---|
| `BASIN` | 1 = sub-basin × quarter water layer; 0 = national annual |
| `NATQ` | 1 (with `BASIN=0`) = national × quarter comparator |
| `CO2CAP_POWER` | power-sector CO₂ cap as share of baseline (0 = Reference policy; 0.8138 = Fit-for-55-derived cap) |
| `PRDRY` | 1 = drier hydrological regime (dry/normal/wet probabilities 0.4/0.5/0.1) |
| `THETA` | water-stress limit on WEI+ (0.4 central; 0.2 and 0.6 in sensitivity runs) |
| `TOL`, `LEADTOL` | leader tolerance (share of reference final demand); `LEADTOL=0` drops the leader band |
| `FIXNORM`, `LEADFIX` | save (1) or reuse (2) membership endpoints; fixed leader band |
| `PEN_MODE`, `PEN_SCALE` | shortage penalty basis and multiplier |
| `RHO_IRR` | share of irrigation savings that reduces net consumption (return-flow sensitivity) |
| `CHANCE`, `TECH` | 0 = drop the joint reliability rows / the technology options |
| `CHANCE_ND` | abstraction protected in the summer reliability rows: 2 = 2030 reference (default), 1 = 2017 (v1.0.0) |
| `TARGET`, `FRAGMULT`, `TGTGROUP` | `TARGET=2`: efficient irrigation targeted by fragment; `FRAGMULT=1.6667`: fragments may modernise 50% of irrigation; `TGTGROUP=1`: targeting by river-basin group |
| `CAPBOUND` | 1 = adoption limits as bounds on reference output; 0 = exact rows |
| `CO2PRICE`, `IRRGREEN` | carbon price on power-sector CO₂ (EUR/t) instead of the cap; zero-carbon inputs for efficient irrigation |
| `NATR` | national renewable water for Spain: 1 = sum over sea-outlet sub-basins; 2 = Spanish sub-basin WEI+ scaled to the Eurostat total |

`crosseval_scale.py` takes the same arguments and judges each plan by the national–annual, national–quarterly and sub-basin–quarterly rules (`results/crosseval/`).

## Where the figures and tables come from

Article (single-level planner):

| Item | Script | Output |
|---|---|---|
| Figs 1–5 | `figures_awm.py` | `figures_awm/fig1_accounts` … `fig5_robustness` (PNG and PDF) |
| Tables 3–4 and the numbers in the text | `summarise_targeting.py`, `summarise_costeff.py`, `summarise_review2.py`, `facts_awm.py` | `results/table_targeting*.csv`, `table_cost_effectiveness.csv`, `table_review2_*.csv`, `facts_awm.csv` |
| Carbon controls, robustness, national water baselines | `summarise_carbon.py`, `summarise_targeting_robust.py`, `summarise_natr.py`, `co2_shadow.py`, `diagnostics_awm.py`, `frag_eval.py` | `results/table_carbon_controls.csv`, `table_targeting_robustness.csv`, `table_natr_bridge.csv`, `results/diag/`, `results/frag_eval/` |
| Penalties, targeted fragments, Spanish fragments by water baseline | `helper_tables_awm.py` | `results/penalties_country.csv`, `table_targeting_fragments_P*.csv`, `natr_spain_fragments.csv` |

Supplementary Material, hierarchical version and verification:

| Item | Script | Output |
|---|---|---|
| Hierarchical version: main runs, technology effect, sensitivity, seasonal and reliability results | `analyze_2030.py`, `export_si.py` | `results/y2030/T*.csv`, `figures_2030/` |
| Leader tolerance, penalty tests, fixed normalisation | `fig_tolerance.py`, `analyze_penalty.py`, `analyze_fixednorm.py`, `analyze_leadfix.py` | `results/table_leader_tolerance.csv`, `results/y2030/T9–T11*.csv`, `table_fixednorm_leadfix.csv` |
| Detection by national accounts and 3 × 3 cross-evaluation (also used by Fig. 1 of the article) | `analyze_natq.py` | `results/table_natq_crosseval.csv`, `table_natq_decomposition.csv` |
| Verification: adoption-limit check, reliability compliance, return flows, EEA 2015–2023 release | `capcheck2030.py`, `reliability_check.py`, `reliability_fragments.py`, `analyze_returnflow.py`, `compare_eea_2023.py` | CSV and JSON files in `results/` |

## Data sources and licences

| Data | Source | Licence |
|---|---|---|
| EXIOBASE 3.11.2, 2017 ixi | Zenodo record 23039074 (Stadler et al., 2018) | customised CC BY-NC-SA 4.0; not redistributed |
| EU Reference Scenario 2020, country results | European Commission, DG ENER (`ref2020_energy-transport-ghg.xlsx`); extract in `data/eu_ref2020_long.parquet` | Commission reuse policy (CC BY 4.0) |
| Renewable freshwater resources, water abstraction, GHG emissions, GDP (env_wat_res, env_wat_abs, env_air_gge, nama_10_gdp) | Eurostat API, retrieved 21 October 2026 | Eurostat reuse policy (CC BY 4.0) |
| WEI+ by sub-basin and quarter 2002–2014, outlets, sub-basin and country outlines | EEA ArcGIS service `WaterExploitationIndex`, retrieved 21 October 2026 | EEA (CC BY 4.0) |
| WEI+ country and sub-unit scale 2000–2023 | EEA SDI, doi:10.2909/3c13b52b-36e5-44bc-a07f-8389d43dfd3b and doi:10.2909/b16bd284-f2ec-4164-90b7-674c1de399ba, retrieved 23 October 2026 | EEA (CC BY 4.0) |

All scenario results, summary tables and figures are attached to release v1.1.0 as `sgbdsp-eu27-results-1.1.0.zip` (CC BY 4.0), so tables and figures can be checked without rerunning the model. The results of v1.0.0 (2017-based reliability rows) remain attached to that release.

## Licence

Code: MIT licence (see `LICENSE`). Shipped data keep the licences of their sources listed above.

## Contact

Lei Zha (lei.zha@mailbox.unideb.hu), University of Debrecen; corresponding author of the article: Hantang Chen (chen.hantang@econ.unideb.hu), University of Debrecen. Please report problems through the repository's issue tracker.
