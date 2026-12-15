# InSilicoPulse ChemAnalyzer

**Multi-engine molecular descriptor analysis and cheminformatics exploration for Windows.**

ChemAnalyzer is designed as an offline-first Windows desktop application for batch molecular input, molecular structure inspection, descriptor selection, calculation monitoring and export.

## Current pre-release build · v0.1.0 (QSAR statistics, interpretation guide, equations and plots update)

This source package is an initial development build. Core supported pathways:

- SMILES pasted one per line, with optional IDs.
- CSV / TSV / XLSX with a `SMILES` (or recognised canonical-SMILES alias) column and optional ID/name field. Import preserves every original column for manual activity-endpoint selection, supports common UTF-8/BOM and Windows encodings plus comma/semicolon/tab/pipe delimiters, and provides an original-source-table preview. SDF public property fields are also retained as metadata.
- SDF / MOL / MOL2 import through RDKit parsers.
- Molecular validation and 2D structure gallery with molecule search, removal controls, context-menu copying and padded macrocycle rendering. Double-click opens the Molecular Studio with standardized 2D depiction and a side-by-side interactive 3D view (ETKDG conformer, MMFF/UFF optimization, mouse rotation, zoom/pan toolbar, display styles, atom labels and PNG export).
- Optional salt stripping, charge neutralisation and canonical tautomer standardisation applied to calculation copies (input records are preserved).
- Advanced RDKit descriptor selection with search, category filtering, individual selection, expanded presets, available RDKit definition details, custom descriptor-set save/load and catalogue CSV export; Morgan and MACCS fingerprints, plus conformer-dependent 3D shape descriptors.
- Mordred Community descriptor selection (2D; 3D when requested and a conformer can be generated).
- PaDEL command-line integration when the PaDEL distribution and Java runtime are available.
- Background calculation worker with genuine progress updates, cancellation request, incremental molecule-by-molecule results snapshots for RDKit/Mordred, and live table filling in the Results Workspace. The MLR/PLS workflow reports staged progress through grouped CV, latent-component selection, and Y-randomization. Other research operations use an honest busy indicator when the underlying engine does not expose a meaningful percentage. PaDEL is batch-oriented and reports engine progress until its output file is returned.
- Navigation switches pages before deferred table/gallery/plot rendering; results gallery and plots are prepared only when their tabs are opened, reducing repeated work during tab changes.
- CSV, XLSX, HTML, PDF and SDF-with-properties export.
- Save/load JSON sessions including molecules, engine selections, preprocessing settings and saved result matrices.
- Advanced Cheminformatics workspace: pairwise Morgan/Tanimoto similarity, Butina clustering, Murcko scaffold analysis, SALI activity-cliff screening and PCA projection.
- Reusable analysis utilities for canonical-SMILES deduplication, Morgan/MACCS/RDKit/Atom-Pair/Topological-Torsion fingerprints, descriptor cleaning/scaling, nearest-neighbour similarity screening and pActivity unit conversion.
- Results matrix with dark alternating rows, resizable/elided headers and full-name hover tooltips.
- Optional zero-variance / invalid-column filtering, Z-score and Min-Max normalization, property histograms and correlation heatmap.
- PaDEL JAR browsing in Diagnostics; the PaDEL engine remains unavailable until a JAR is configured.

## Important engine notes

### RDKit

RDKit is used for molecular parsing, canonical SMILES, 2D descriptors and fingerprints. Descriptor values depend on RDKit version and molecule preparation.

### Mordred Community

The application uses the community-maintained `mordredcommunity` distribution (import namespace `mordred`). The catalog is generated from the installed package rather than hard-coded. 3D descriptors require a successfully generated 3D conformer.

### PaDEL-Descriptor

PaDEL is an external Java engine. Place the complete PaDEL distribution in `tools/PaDEL/` and ensure `PaDEL-Descriptor.jar` (or the recognised OPERA JAR name) and all companion files are present. The app builds a per-job descriptor-type XML from the 2D, 3D and fingerprint module checklist, then runs the engine in headless mode. Each PaDEL module can generate several output columns; the XML interface selects modules, not necessarily individual generated columns.

The build script can create a small bundled Java runtime when a compatible JDK with `jlink` is available and the PaDEL JAR is present. Otherwise, Java must be installed on the target device. PaDEL and its bundled third-party libraries have their own notices and licences; preserve them. See `THIRD_PARTY_NOTICES.txt`.

## Input formats

| Format | Support | Notes |
|---|---|---|
| SMILES / SMI / TXT | Yes | One molecule per line; optional `ID<TAB>SMILES` or `SMILES<TAB>ID` |
| CSV / TSV | Yes | Requires a `SMILES`-named column; optional ID/Name |
| XLSX | Yes | Requires a `SMILES`-named column; optional ID/Name |
| SDF / MOL | Yes | RDKit parser |
| MOL2 | Yes | Split multi-record MOL2 files are supported on a best-effort basis |

## Build on Windows

1. Install 64-bit Python 3.12 or 3.13.
2. Run `build_windows.bat`.
3. Review the installation summary and confirm with Y.
4. The script creates a local `.venv`, installs dependencies, checks the engines and builds `dist\ChemAnalyzer\`.
5. Distribute the **entire** `dist\ChemAnalyzer` folder, not just the EXE.
6. The script creates `InSilicoPulse-ChemAnalyzer-Windows-v0.1.0.zip` from the complete portable folder. Test the ZIP on a clean Windows 10/11 64-bit machine before release.

`cleanup.bat` removes generated build/cache files and separately asks whether to remove `.venv`. It does not delete source files or user data.

## Current limitations requiring validation before a public release

- A progress bar reports stage and molecule-level progress for RDKit/Mordred. PaDEL progress is estimated by observing its output file; the engine itself does not provide a guaranteed percentage API. The progress strip is hidden while idle.
- The UI remains responsive by running calculations in a worker thread and using a lazy table model and lazy-loaded molecule gallery. A hard-kill-safe worker-process supervisor, per-molecule timeouts and persistent job recovery are still required before a production release. Descriptor category labels are heuristic groupings; authoritative cross-engine descriptor equivalence, definitions and units are not yet fully mapped. The 3D viewer shows one generated conformer, not an ensemble or validated global minimum.
- PaDEL selection is at descriptor-module level using descriptor-type XML. Individual output columns within a PaDEL module are not independently selectable before calculation. The PaDEL engine checkbox remains disabled until a JAR is configured from Diagnostics.
- PDF export is a compact report preview (first nine columns); use CSV or XLSX for the full matrix.
- 3D calculations are computationally more expensive and can fail for difficult structures. Failed conformer generation must be reviewed rather than interpreted as a zero descriptor.
- QSAR Results Studio now reports a comprehensive metric panel for both MLR and PLS across training resubstitution, training grouped-CV out-of-fold predictions, and the scaffold holdout test set. It includes R², RMSE, MAE, MSE, median/max absolute error, Pearson r, Spearman ρ, CCC, bias, residual SD, explained variance, RPD and range-normalized RMSE. A separate metric guide gives preferred directions and approximate context-dependent heuristics; it explicitly avoids treating them as universal publication cutoffs.
- The current source update has passed Python syntax compilation and 26 automated core/analysis tests in the development environment. The GUI has not been visually launched and tested on a Windows machine in this build environment, so Windows GUI rendering and live user interaction still require verification. The complete Windows portable build and GUI rendering still require testing on Windows; do not label it production-ready until those checks pass. See `docs/FEATURE_STATUS.md` for the implemented scope and remaining roadmap items.

## Scientific reproducibility

For publications and QSAR workflows, retain the exact software versions, engine version, descriptor selection, canonical input SMILES, molecule IDs, standardisation settings, 3D conformer settings and any failed-record log. Do not merge descriptor columns from different engines as though identically named descriptors necessarily have identical definitions.

## Citation

- PaDEL-Descriptor: Yap CW. *J Comput Chem.* 2011;32(7):1466–1474. DOI: 10.1002/jcc.21707.
- RDKit: cite the RDKit project and the version used.
- Mordred: Moriwaki H et al. *J Cheminform.* 2018;10:4. DOI: 10.1186/s13321-018-0258-y. Also cite the exact community-maintained package version used.

The build script can generate a Python dependency licence inventory using `pip-licenses` in the portable output. Review this inventory together with the exact upstream notices before redistributing the build.

## Research analysis additions in this pre-release source update

The Cheminformatics results workspace now exposes MCS search, MCS-based R-group decomposition, a basic single-cut matched-fragment pair screen, nearest-neighbour applicability-domain proxy, descriptor statistics and VIF screening. Existing fingerprint similarity, Butina clustering, Murcko scaffolds, SALI activity cliffs and PCA remain available. See `docs/FEATURE_STATUS.md` for exact implementation boundaries and scientific caveats.

The application includes a dedicated classical MLR/PLS QSAR workflow as described below. It does not claim a full MMPDB implementation, a universally validated applicability-domain boundary, automatic crash recovery from every failure mode, or zero-latency GUI behavior. Validate large analyses and the packaged Windows GUI on the target machine before research use.


### Research Studio additions

The current source includes scaffold-separated QSAR model comparison, calibrated nearest-neighbour applicability-domain assessment, t-SNE/UMAP, conformer ensemble analysis, PDF research summaries, periodic recovery snapshots, and double-click molecular viewing from SMILES/fragment result cells. CSV/TSV/XLSX metadata columns (including activity endpoints) are retained. See `docs/FEATURE_STATUS.md` for scientific limitations and features that are not yet equivalent to MMPDB or externally validated.


## Dedicated classical QSAR workflow

The QSAR workspace is intentionally focused on two classical descriptor-based approaches: **Multiple Linear Regression (MLR)** and **Partial Least Squares (PLS)**. It does not use a broad menu of unrelated machine-learning algorithms or silently substitute Morgan fingerprints for physicochemical descriptors.

1. Import a curated dataset containing compound identifiers, valid SMILES and experimental columns. The QSAR workbench displays **every original input-table column** in a dedicated `Input CSV columns` tab, including columns whose names or data types the automatic endpoint recognizer cannot classify.
2. Select the activity (Y) column manually from that complete list. Automatic pIC50/pEC50/IC50/EC50/Ki/Kd recognition is only a suggestion; it is never required to proceed. The preview shows numeric-convertible counts and sample values. Non-numeric or incomplete selections are rejected with a column-specific explanation; the software never silently substitutes another column.
3. Calculate molecular descriptors and select X variables separately in the `Calculated descriptors` tab. Input-table columns and calculated descriptors are deliberately kept in separate selection areas.
4. Review distinct MLR and PLS workflow tabs. MLR uses OLS with its own coefficient/inference and residual/influence diagnostics; PLS uses latent-variable regression with training-only component selection, VIP and score/loading analysis. They share the same curated endpoint, descriptor matrix, scaffold holdout and grouped folds for a fair like-for-like comparison, but their mathematical calculations and method-specific diagnostics are not conflated.
4. Review MLR coefficients, standard errors, t-statistics, p-values, confidence intervals, adjusted R², F-test, AIC/BIC, VIF, correlation and condition-number reports, residual diagnostics, leverage, studentized residuals and Cook's distance.
5. Review PLS component selection by training-only grouped CV, coefficients, VIP scores, score plots and loading plots.
6. Review 100 Y-randomization permutations by default (configurable in the GUI), CV predictions, internal holdout predictions and PNG/SVG diagnostic figures.

The results directory includes CSV tables for fitted training/test predictions and cross-validation predictions, model comparison metrics, descriptor quality, MLR coefficients/VIF/influence diagnostics, PLS component selection and VIP scores, Y-randomization, JSON metadata/equations, a fitted Joblib bundle, OLS summary text and high-resolution PNG/SVG figures. Coefficients are reported in standardized and original descriptor units (with the fitted preprocessing noted).

**Scientific safeguards:** Endpoint-name detection is heuristic and is not needed for manual selection. All original CSV columns are available even when recognition fails. Confirm target, assay, units, qualifiers, replicate handling and whether an endpoint is already logarithmic. Never mix raw IC50/EC50/Ki/Kd values with pIC50/pEC50/pKi/pKd values without explicit unit-aware conversion. MLR requires a manageable descriptor set; inspect collinearity and regression assumptions rather than relying on R² alone. PLS component selection is confined to the training partition. The scaffold holdout is internal validation, not a prospective independent external validation dataset. No dedicated Hansch or Free-Wilson workflow is claimed. See `docs/FEATURE_STATUS.md` and `docs/VALIDATION_CHECKLIST.md` for the detailed scope and required validation.
