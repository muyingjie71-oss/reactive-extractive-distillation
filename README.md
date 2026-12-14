# Reactive extractive distillation: data and code

Data and code for the paper *Reactive extractive distillation needs near-perfect reagent selectivity and almost dry feeds*.

Version 1.0.0, the version that the paper describes, is archived at Zenodo: https://doi.org/10.5281/zenodo.24756556.

Reactive extractive distillation (RED) removes the water of a solvent mixture with a reagent that consumes it, in place of the recovery column of extractive distillation. The paper finds that RED can outperform extractive distillation only when the reagent reacts with water thousands of times faster than with the alcohol and when the feed is almost dry. The files compare two processes for feeds of ethanol/THF and acetone/methanol with water: extractive distillation with dimethyl sulfoxide (called the DMSO process below) and RED with 2-cyanopyridine as the reagent. This repository holds the numbers behind every figure and table, the scripts that draw the figures and the scripts that compute the derived numbers.

## Contents

| Folder | What it holds |
|---|---|
| `data/` | CSV files behind every figure and table, and the Aspen Plus results they come from. `data/README.md` describes each file. |
| `code/` | One script per figure and two shared modules for the figure style. |
| `code/calculations/` | Scripts that compute the derived numbers in `data/`: costs, selectivity bounds and minimum heats. |
| `code/screening/` | The screen of amides and conventional entrainers with two UNIFAC models. |
| `figures/` | The figures as drawn by the scripts, in PDF, SVG and PNG. |

## Draw the figures

You need Python 3 with NumPy and Matplotlib.

```
pip install -r requirements.txt
python make_figures.py          # all figures, into figures/
python make_figures.py fig4     # one figure
```

The figures in `figures/` were drawn with Python 3.13, NumPy 2.5 and Matplotlib 3.11. Text is set in Arial when it is installed and otherwise in Liberation Sans, which has the same letter widths.

## Repeat the calculations

```
python make_calculations.py
```

Each script in `code/calculations/` writes into `output/`, under the same folder and file name as the file it reproduces in `data/`, so the two can be compared directly. `dry_feed_phase_check.py` also needs SciPy and the thermo package (`pip install scipy thermo`) and is skipped without them.

| Script in `code/` | What it computes | Output |
|---|---|---|
| `calculations/selectivity_bound.py` | lower bound on the selectivity of 2-cyanopyridine, from the experiment of Honda et al. (2013) | printed |
| `calculations/industrial_reactions.py` | selectivities and break-even concentrations of the industrial examples (MTBE, acetylene, boiler feedwater, hydrogen sulfide) | `two_criteria/industrial_reactions.csv` |
| `calculations/acetylene_and_methanation.py` | acetylene in ethylene and the methanation of carbon oxides | `two_criteria/acetylene_and_methanation.csv` |
| `calculations/fig2_elements.py` | every element drawn in Fig. 2 | `two_criteria/fig2_elements.csv` |
| `calculations/total_annual_cost.py` | TAC from the Aspen results, and the TAC at 0.5 mol% water | `costs/tac_recomputed.csv` |
| `calculations/tac_dmso_5pct.py` | TAC of the DMSO process at 5 mol% water | `costs/tac_dmso_5pct.csv` |
| `calculations/dryer.py` | a molecular-sieve dryer ahead of a two-column DMSO process | `costs/dryer.csv` |
| `calculations/nitrile_loss.py` | cost of the nitrile that regeneration loses | `costs/nitrile_loss.csv` |
| `calculations/payback_period.py` | TAC with payback periods of 3, 5 and 10 years | `costs/payback_period.csv` |
| `calculations/regeneration_heat.py` | minimum heat of regeneration, break-even concentrations and regeneration by reactive distillation | `regeneration_heat/minimum_heat_and_break_even.csv`, `regeneration_heat/reactive_distillation_route.csv` |
| `calculations/dry_feed_phase_check.py` | whether feeds with 1-3 mol% water of three mixtures split into two liquid phases | `screening/dry_feed_phase_check.csv` |

| `screening/water_phase_groups.py` | water phase of the 40 mixtures of the screen, from compound classes and measured azeotropes | `screening/water_phase_groups.csv` |

TAC is the total annual cost. The other files in `data/` come from the Aspen Plus simulations, from the literature or from the screen below.

## Repeat the screen

```
pip install -r requirements-screening.txt
python make_screening.py
```

The screen scores the amides of 41 nitriles and 87 conventional entrainers as entrainers for the 40 mixtures, with two UNIFAC models: modified UNIFAC (Dortmund) with the 2016 parameters and modified UNIFAC 2.0, both as shipped with the thermo package. It writes into `output/screening/` and ends by comparing its two result tables, `amide_mixture_pairs.csv` and `mixtures.csv`, with those in `data/screening/`. It takes about 20 minutes. `code/screening/screen_amides.py` explains the rules and the steps. The earlier steps of the Methods, which chose the mixtures and the reactions that suit each one, enter as the data files `organic_pairs.csv` and `reaction_routes.csv`.

## Where the numbers of each figure are

| Figure | Script in `code/` | Data in `data/` |
|---|---|---|
| Fig. 1 | `fig1.py` | `published_designs/product_purity_vs_selectivity.csv`, `published_designs/alcohol_lost_vs_selectivity.csv`, `selectivity/selectivity_markers.csv`, `costs/reagent_costs.csv`, `costs/water_removal_heat_ethanol_thf.csv`, `costs/tac_ethanol_thf.csv` |
| Fig. 2 | `fig2.py` | `two_criteria/fig2_elements.csv`, `costs/water_removal_heat_ethanol_thf.csv` |
| Fig. 3 | `fig3.py` | `selectivity/selectivity_markers.csv`, `published_designs/alcohol_lost_vs_selectivity.csv`, `selectivity/reaction_classes.csv` |
| Fig. 4 | `fig4.py` | `costs/tac_ethanol_thf.csv`, `costs/tac_by_job_1pct.csv`, `costs/dryer.csv`, `two_criteria/fig2_elements.csv` |
| Fig. 5 | `fig5.py` | `screening/mixture_tests.csv`, `screening/water_miscible_two_by_two.csv`, `screening/mixtures.csv`, `screening/amide_mixture_pairs.csv`, `costs/tac_by_job_1pct.csv`, `costs/tac_ethanol_thf.csv`, `costs/tac_acetone_methanol.csv` |
| Fig. 6 | `fig6.py` | `regeneration_heat/break_even_windows.csv`, `regeneration_heat/minimum_heat_and_break_even.csv`, `regeneration_heat/recovery_column_heat.csv`, `regeneration_heat/recovery_column_fit.csv`, `regeneration_heat/recovery_column_at_published_feeds.csv`, `regeneration_heat/reference_lines.csv`, `published_designs/feed_water_published.csv` |
| Extended Data Fig. 1 | `extended_data_fig1.py` | `published_designs/reproduction.csv` |
| Extended Data Fig. 2 | `extended_data_fig2.py` | `costs/tac_sensitivity.csv`, `costs/tac_ethanol_thf.csv`, `costs/tac_acetone_methanol.csv` |
| Extended Data Fig. 3 | `extended_data_fig3.py` | `amide_side_reaction/` |
| Extended Data Fig. 4 | `extended_data_fig4.py` | `screening/screening_route.csv`, `screening/mixture_library.csv`, `screening/screened_mixtures.csv` |
| Extended Data Fig. 5 | `extended_data_fig5.py` | `screening/mixture_tests.csv`, `screening/water_miscible_two_by_two.csv`, `screening/mixtures.csv`, `screening/amide_mixture_pairs.csv` |
| Extended Data Fig. 6 | `extended_data_fig6.py` | `regeneration_heat/minimum_heat_vs_temperature.csv`, `regeneration_heat/minimum_heat_derivation.csv` |
| Extended Data Fig. 7 | `extended_data_fig7.py` | `costs/heat_by_job_ethanol_thf.csv`, `costs/heat_by_job_acetone_methanol.csv`, `costs/heat_after_integration.csv`, `regeneration_heat/break_even_windows.csv` |
| Supplementary Fig. 1 | `supplementary_fig1.py` | `published_designs/operation_changes.csv` |

| Table | Data in `data/` |
|---|---|
| Extended Data Table 1 | `costs/reagent_costs.csv` |
| Extended Data Table 2 | `selectivity/reaction_classes.csv` |
| Extended Data Table 3 | `two_criteria/industrial_reactions.csv`, `two_criteria/acetylene_and_methanation.csv`, `two_criteria/literature_values.csv` |
| Supplementary Table 1 | `published_designs/published_studies.csv` |
| Supplementary Table 2 | `published_designs/reproduction.csv`, `published_designs/selectivity_sweep.csv` |
| Supplementary Table 3 | `selectivity/ethylene_oxide_rate_ratios.csv` |
| Supplementary Table 4 | `screening/conventional_entrainers.csv` |
| Supplementary Data | `screening/mixture_library.csv`, `screening/screened_mixtures.csv`, `screening/amide_mixture_pairs.csv` |

## Aspen Plus results

The process simulations were run in Aspen Plus V14. `data/aspen/` holds their results as tables: reboiler and heater duties (`duties.csv`), stage temperatures, flows and compositions (`profiles.csv`), stream tables (`streams.csv`) and a summary of each design (`summary.json`).

| Folder | Simulation |
|---|---|
| `published_designs` | the three published RED designs (Zhang et al. 2021) with ethylene oxide also reacting with the alcohol, at selectivities from 10,000 to 0.43, and the changes of operation of Supplementary Fig. 1 |
| `acetonitrile_isopropanol_high_selectivity` | the acetonitrile/isopropanol design at selectivities of 10,000-15,000 |
| `dmso_ethanol_thf_1pct`, `dmso_ethanol_thf_0.5pct`, `dmso_ethanol_thf_5pct` | the DMSO process for ethanol/THF with 1, 0.5 and 5 mol% water |
| `dmso_acetone_methanol_1pct` | the DMSO process for acetone/methanol with 1 mol% water |
| `red_ethanol_thf_1pct`, `red_ethanol_thf_0.5pct` | RED with 2-cyanopyridine for ethanol/THF with 1 and 0.5 mol% water |

Rows are labelled by the stage of the design search that produced them. The cost scripts use the closed-loop designs: `PART 1b closed` (1 mol%), `FINAL` (0.5 mol%) and `FINAL closed` (5 mol%) for the DMSO process, and `part 2` (extractive and alcohol columns) with `part 3` (regeneration section) for RED. The names of units, components and summary entries are explained at the end of `data/README.md`.

The Aspen Plus model files are available from the corresponding author on request.

## Licence

The code is under the MIT licence (`LICENSE`). The data and figures are under the Creative Commons Attribution 4.0 licence (`LICENSE-DATA`).

## Citation

Please cite the paper. `CITATION.cff` gives the details.

To cite the data and code, cite version 1.0.0: Liu, C., Li, G. & Mu, Y. Reactive extractive distillation: data and code. Zenodo https://doi.org/10.5281/zenodo.24756556 (2026).
