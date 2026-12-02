# Data

All files are UTF-8 CSV with a header row, except the `summary.json` files in `aspen/`. Units are part of the column names: `_mol_pct` mol%, `_kW` kW, `_kUSD_per_yr` or `_kUSD` thousand US$ per year, `_kJ_per_mol` kJ per mole, `_C` degrees Celsius, `_K` kelvin.

A mixture is named by its two organic components: ethanol/THF stands for ethanol, tetrahydrofuran and water. The DMSO process is extractive distillation with dimethyl sulfoxide (an extractive, an alcohol and a recovery column). RED is reactive extractive distillation, with 2-cyanopyridine as the reagent unless the file says ethylene oxide (EO). TAC is the total annual cost, and the selectivity of a reagent is the ratio of its rate constants with water and with the alcohol.

Files marked *(calculated)* are written by the script of the same name in `code/calculations/` or `code/screening/`.

## published_designs/: the published RED designs with ethylene oxide

| File | Contents | Used in |
|---|---|---|
| `product_purity_vs_selectivity.csv` | purity of the three products of each published design against the selectivity of EO, with the purities as published and as reproduced without the side reaction | Fig. 1c-e |
| `alcohol_lost_vs_selectivity.csv` | alcohol lost and water converted in the 26 converged simulations | Figs. 1 and 3b |
| `selectivity_sweep.csv` | the same 26 simulations | Supplementary Table 2 |
| `reproduction.csv` | reboiler duties and product purities, published and reproduced | Extended Data Fig. 1, Supplementary Table 2 |
| `operation_changes.csv` | purity of the alcohol product after changes of operation at selectivities of 10 and 1 | Supplementary Fig. 1 |
| `published_studies.csv` | the 36 published RED studies: mixtures, reagents, water in the feed and the reactions they simulate | Supplementary Table 1 |
| `feed_water_published.csv` | water in the feeds of published designs | Figs. 2e and 6 |

## selectivity/: how selective a reagent must be, and how selective reagents are

| File | Contents | Used in |
|---|---|---|
| `selectivity_markers.csv` | measured selectivity of EO, lower bound for 2-cyanopyridine, and the selectivity at which each published design loses 0.1 % of its alcohol | Figs. 1 and 3 |
| `ethylene_oxide_rate_ratios.csv` | measured rates of EO with water, methanol and ethanol, and their ratios | Supplementary Table 3 |
| `cyanopyridine_bound.csv` | inputs of the lower bound on the selectivity of 2-cyanopyridine (Honda et al. 2013) | Methods |
| `column_and_one_stage.csv` | the split of the published designs and the column with reflux that makes it | Fig. 2a |
| `reaction_classes.csv` | the eight classes of industrial reaction that consume water | Fig. 3c, Extended Data Table 2 |

## two_criteria/: the two criteria for RED and for industrial reactions

| File | Contents | Used in |
|---|---|---|
| `fig2_elements.csv` | every element drawn in Fig. 2, one row each *(calculated)* | Figs. 2 and 4b |
| `industrial_reactions.csv` | MTBE, acetylene, oxygen in boiler feedwater and hydrogen sulfide scavengers: inputs and results, with the formula of each row *(calculated)* | Fig. 2, Extended Data Table 3 |
| `acetylene_and_methanation.csv` | selectivity needed and available for acetylene in ethylene, and the break-even of methanation *(calculated)* | Extended Data Table 3 |
| `literature_values.csv` | values read from patents, handbooks and papers, with their sources | Fig. 2, Extended Data Table 3 |

## costs/: costs and heat of the designs

| File | Contents | Used in |
|---|---|---|
| `reagent_costs.csv` | prices of reagents used once and their cost per kmol of water removed | Fig. 1f, Extended Data Table 1 |
| `tac_ethanol_thf.csv` | TAC of RED and of the DMSO process against the water in the feed for ethanol/THF, with the range of the sensitivity cases | Figs. 1f, 4b and 5c, Extended Data Fig. 2 |
| `tac_acetone_methanol.csv` | the same for acetone/methanol | Fig. 5c, Extended Data Fig. 2 |
| `tac_by_job_1pct.csv` | TAC at 1 mol% water by job (extractive column, alcohol column, water removal), split into equipment, heat and cooling, and catalyst | Figs. 4c and 5c |
| `tac_sensitivity.csv` | TAC of RED over that of the DMSO process in the sensitivity cases | Extended Data Fig. 2a |
| `tac_recomputed.csv` | TAC recomputed from the Aspen results and set against `tac_by_job_1pct.csv`, and the TAC at 0.5 mol% water *(calculated: total_annual_cost.py)* | Fig. 4b |
| `tac_dmso_5pct.csv` | TAC of the DMSO process with 5 mol% water *(calculated)* | Fig. 4b |
| `dryer.csv` | a molecular-sieve dryer ahead of a two-column DMSO process: inputs, sizes and costs *(calculated)* | Fig. 4b |
| `nitrile_loss.csv` | cost of the nitrile that regeneration loses *(calculated)* | Methods |
| `payback_period.csv` | TAC with payback periods of 3, 5 and 10 years *(calculated)* | Methods |
| `heat_and_cost_parts.csv` | heat by steam level and the parts of the TAC, ethanol/THF | input of `payback_period.py` |
| `heat_by_job_ethanol_thf.csv` | heat by job without heat integration, ethanol/THF | Extended Data Fig. 7a |
| `heat_by_job_acetone_methanol.csv` | the same for acetone/methanol with 2 mol% water | Extended Data Fig. 7a |
| `heat_after_integration.csv` | heat of the whole process after heat integration, minimum temperature difference 10 and 20 K | Extended Data Fig. 7b |
| `water_removal_heat_ethanol_thf.csv` | heat of the recovery column and of regeneration against the water in the feed | Figs. 1f and 2e |

## regeneration_heat/: the minimum heat a regenerated reagent needs

| File | Contents | Used in |
|---|---|---|
| `minimum_heat_vs_temperature.csv` | minimum heat to release a mole of water against the regeneration temperature | Extended Data Fig. 6a |
| `minimum_heat_derivation.csv` | the two bounds at chosen conditions, with how each is computed | Extended Data Fig. 6 |
| `minimum_heat_and_break_even.csv` | minimum heats and the water contents at which they break even with the recovery column *(calculated: regeneration_heat.py)* | Fig. 6 |
| `reactive_distillation_route.csv` | regeneration by reactive distillation (Ohno et al. 2021) *(calculated: regeneration_heat.py)* | Methods |
| `heat_sources.csv` | the steam levels and the regeneration of 2-cyanopyridine on the temperature axis | input of `fig2_elements.py` |
| `recovery_column_heat.csv` | reboiler duty of the recovery column against the water in the feed, both mixtures, with the fitted line | Fig. 6 |
| `recovery_column_per_mol.csv` | the same per mole of water | input of `fig2_elements.py` |
| `recovery_column_fit.csv` | parameters of the fitted lines | Figs. 2e and 6 |
| `recovery_column_at_published_feeds.csv` | heat of the recovery column per mole of water in feeds with 10-90 mol% water | Fig. 6a |
| `reference_lines.csv` | the minimum and the two heats of 2-cyanopyridine drawn in Fig. 6a | Fig. 6a |
| `break_even_windows.csv` | for each reagent heat, the largest water content at which it needs less heat than the recovery column | Fig. 6b,c, Extended Data Fig. 7b |

## amide_side_reaction/: picolinamide reacting with ethanol (Extended Data Fig. 3)

| File | Contents |
|---|---|
| `ethanol_lost.csv` | ethanol lost in the extractive column against the selectivity of the catalyst stages, feeds with 1, 2 and 3 mol% water |
| `measured_rate.csv` | the selectivity at which 0.1 % of the ethanol is lost, and the measured rate (low, central, high) |
| `more_catalyst.csv` | the same with twice and ten times the least amount of catalyst |

## screening/: the screen of other mixtures

| File | Contents | Used in |
|---|---|---|
| `mixture_library.csv` | 112 ternary mixtures with published separation studies, with DOIs | Extended Data Fig. 4, Supplementary Data |
| `screened_mixtures.csv` | the 39 mixtures and 6 borderline ones that pass the first two rules, with the reasons | Extended Data Fig. 4, Supplementary Data |
| `screening_route.csv` | number of mixtures after each step | Extended Data Fig. 4 |
| `mixture_tests.csv` | the 40 mixtures through the three tests of Fig. 5a | Fig. 5, Extended Data Fig. 5 |
| `mixtures.csv` | one row per mixture: best amide and best conventional entrainer *(written by screen_amides.py)* | Fig. 5, Extended Data Fig. 5 |
| `amide_mixture_pairs.csv` | one row per amide and mixture: entrainer needed with both UNIFAC models, miscibility and crystallization *(written by screen_amides.py)* | Fig. 5b, Extended Data Fig. 5, Supplementary Data |
| `water_phase_groups.csv` | water phase of the 40 mixtures (homogeneous, maybe decantable, decantable) and whether the best amide needs less entrainer *(calculated: water_phase_groups.py)* | Fig. 5a, Extended Data Fig. 5 |
| `organic_pairs.csv` | 134 pairs of organic components with SMILES, temperature and whether each component holds water. The screen uses 40 of them | input of the screen |
| `reaction_routes.csv` | reactions that could consume the water of each mixture: reagent, product, by-products and whether the route spares both organic components (`usable`) | input of the screen |
| `melting_points.csv`, `melting_points_extra.csv` | melting points and enthalpies of fusion of the amides. The second file holds eight values from supplier catalogues and a crystallographic paper | input of the screen |
| `water_miscible_two_by_two.csv` | water-miscible mixtures by alcohol-water azeotrope and by whether an amide needs less entrainer | Fig. 5a |
| `nitriles.csv` | the 41 nitriles: patents that use them and the amide they form | Methods |
| `conventional_entrainers.csv` | 87 conventional entrainers with SMILES and class | Supplementary Table 4 |
| `amides_with_a_market.csv` | amides of nitriles that have a market, against the best conventional entrainer of each mixture | Results |
| `model_check.csv` | the two UNIFAC models against measured activity coefficients at infinite dilution | Methods |
| `dry_feed_phase_check.csv` | whether feeds with 1-3 mol% water of three mixtures split into two liquid phases *(calculated)* | Methods |
| `water_consuming_templates.csv` | reaction templates from US patents that consume water | Supplementary Note 3 |
| `water_consuming_templates_extra.csv` | further templates of the same kind | Supplementary Note 3 |

## aspen/: Aspen Plus V14 results

See the main `README.md` for the list of simulations. In each folder `duties.csv` gives the duty of every reboiler, condenser, heater and cooler, `profiles.csv` the temperature, pressure, vapour and liquid flows and liquid composition on every stage, `streams.csv` the stream tables and `summary.json` a summary of the design. In `published_designs/`, `results.csv` has one row per simulation and `checks.csv` lists the binary parameters added to the original model and the component names checked in the databank.

## Names used in the files

**Components** (Aspen tables): THF tetrahydrofuran, DMSO dimethyl sulfoxide, ACN acetonitrile, IPA isopropanol, TBA tert-butanol, EO ethylene oxide, EG ethylene glycol, DEG diethylene glycol, EOXE 2-ethoxyethanol, IPOXE 2-isopropoxyethanol, CYPY 2-cyanopyridine, PICAM picolinamide, ETPIC ethyl picolinate, NH3 ammonia. A column name that starts with `x_` is a liquid mole fraction.

**Units** (Aspen tables)

| Name | Unit |
|---|---|
| EDC1, EDC2, ERC | DMSO process: extractive column, alcohol column, DMSO recovery column |
| COOLD | DMSO process: cooler of the lean DMSO |
| ERDC | reactive extractive column (with the catalyst stages in RED) |
| SRC | second column, which distils the alcohol (or the second organic component) from the entrainer |
| COOL | RED: cooler of the lean picolinamide |
| VAP, REACT, RCOOL | regeneration section: vaporizer, reactor at 310 °C, cooler of the reactor effluent |
| REGCOL, DEC, DRYCOL, WSTRIP | regeneration section: regeneration column, decanter, drying stripper, water stripper |
| DCOOL, DPRE, YCOND, WPRE, WCOND | regeneration section: coolers, preheaters and condensers between these units |

Streams named D and B are distillates and bottoms of the columns, FF is the fresh feed, E1 and E2 are the DMSO fed to the extractive and the alcohol column, S is the lean picolinamide returned to the extractive column of RED and RF is the feed of the reactor.

**summary.json**: `water` is the mole fraction of water in the feed. `design` gives the design variables: for the DMSO process, EF1 and EF2 are the DMSO flows to the extractive and the alcohol column (kmol/h) and NF1-NF3 the feed stages of the three columns. For RED, S is the flow of lean picolinamide (kmol/h), NF the feed stage, cat the catalyst stages and SRC feed the feed stage of the alcohol column. `QR_<unit>` is the reboiler duty of a column (kW), `RR1`-`RR3` are reflux ratios, `heat_in` and `heat_out` the heat put in and taken out (kW), `by_utility` the heat by steam level, `x_...` product purities as mole fractions and `kv` the rate constant times the holdup of the catalyst stages.

**Screening tables**: in `amide_mixture_pairs.csv` and `mixtures.csv`, B and C are the two organic components of a mixture and `_smi` columns hold SMILES. A suffix `_do2016` marks results of modified UNIFAC (Dortmund) with its 2016 parameters and `_mu2` results of modified UNIFAC 2.0. `x` is the mole fraction of entrainer needed to raise the relative volatility of the two organic components to 1.5, `amax` the highest relative volatility reached, `S` the selectivity at infinite dilution, `Tb` a normal boiling point (K), `Tm` and `Hfus` the melting point and the enthalpy of fusion of the amide, and `sle_margin` how far the amide stays from crystallizing.
