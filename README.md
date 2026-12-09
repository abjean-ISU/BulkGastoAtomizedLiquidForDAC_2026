This repository contains the data and code relevant to the manuscript "Techno-economic and life cycle assessment of a bulk gas-to-atomized liquid approach for physisorptive direct air capture: performance characterization and research pathways," submitted to Energy Advances.

## Folder structure

**DropletTower_Modeling:** MATLAB files used to predict mass transfer and liquid holdup in BGAL contactors. All absorber and desorber cases (IL screening, MCDA parametric study, and final models) are defined in `cases/BGAL_cases.xlsx`, which is built from the MCDA setpoints by `cases/buildCaseTable.py`, and run through `runAll.m` (`runAbsorber.m`, `runDesorber.m`). Sorbent and gas properties (density, Henry's constant, diffusivity, etc.) are defined in `props_water.m` and `props_IL.m`. The droplet tower model was updated from the 2026 paper submitted to AIChE Journal to process a flowing gas stream with changing composition instead of a quiescent gas phase. In this revision, the gas-phase balance was corrected to convert species mass transfer to a molar basis, and the gas-phase source term now uses class-specific liquid holdup with volume-weighted droplet size classes, closing the mass balance between the gas and liquid phases (see SI). `PD_gqmom_0_1.m` was shared by Alberto Passalacqua and should be cited: Fox, R. O., Laurent, F., & Passalacqua, A. (2023). The generalized quadrature method of moments. Journal of Aerosol Science, 167, 106096. https://doi.org/10.1016/j.jaerosci.2022.106096

**IL_Aspen:** Aspen Plus .bkp files for the IL system baseline, MCDA parametric study, and partially optimized (MCDA-informed) model, with model results, stream results, and .txt results for each simulation. Includes the Excel block files (`10atmAbsorptionIL.xls`, `10atmDesorptionIL.xls`) used to pass the droplet tower absorption and desorption efficiencies to Aspen Plus, and the absorption capacity sensitivity cases (`TEA SAs`).

**Water_Aspen:** Aspen Plus .bkp files for the water system baseline, MCDA parametric study, and partially optimized (MCDA-informed) model, with model results, stream results, and .txt results for each simulation. Includes the Excel block files (`10atmAbsorption.xls`, `10atmDesorption.xls`) and the liquid holdup sensitivity cases (`TEA SAs`).

Note: electricity demand is computed as the sum of the net work of all compressor, pump, and expander blocks (reported in the Model .xlsx files), not from the Aspen Plus utility summary, which applies a default energy source efficiency factor.

**CO2_FreezeOut_Check.xlsx:** spreadsheet used to verify that the CO2 purification setpoints remain above the CO2 freeze-out temperature, based on the melting pressure equation of Span and Wagner (1996), https://doi.org/10.1063/1.555991.

**MCDAFiles:** `BGAL Settings.xlsx` contains the setpoints used to define the Aspen Plus absorption and desorption Excel blocks for each process simulation. `MCDA_SA.xlsx` contains the MCDA computations and process simulation results. Python file used to generate the MCDA figures.

**TEA Files:** TEA worksheets used to compute CAPEX and OPEX for the water and IL systems (`WaterTEAWorksheet.xlsx`, `ILTEAWorksheet.xlsx`) and for the TEA sensitivity cases (liquid holdup for water; absorption capacity for IL). Also contains the results files for all TEA sensitivity analyses, the NOAK assessment, and the .py files used to generate the figures.

**LCA:** OpenLCA results from the project simulations, inventory assessments generated from Aspen Plus results, the OpenLCA JSON-LD archive for custom processes and flows (`Processes+Flows_OpenLCAExport.zip`), and the plotting .py files.

**ORCAFiles:** inputs, outputs, and molecular structure files used to generate COSMO-SAC property parameters for Aspen Plus, and the .py file used to process ORCA outputs into the Aspen Plus COSMO-SAC parameter format. More information on ORCA can be found at https://orcaforum.kofo.mpg.de/ and in Neese, F. "Software update: the ORCA program system, version 4.0." WIREs Comput Mol Sci 2017, e1327. doi: 10.1002/wcms.1327.

## Units

All results are reported per tonne of CO2 captured: LCCC in k$/t CO2, electricity in MWh/t CO2, and LCA impacts per tonne CO2 (functional unit: 1 tonne compressed, purified CO2 product).

