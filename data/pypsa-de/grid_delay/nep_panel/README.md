# NEP panel data for the grid-delay scenario weights

Copy of the `nep_panel` outputs from [JulianGeis/nep-panel](https://github.com/JulianGeis/nep-panel) (private), v0.15.0, commit `1615fa8`. `panel.csv`, `lines.csv`, `delay_table.csv` and `cancellation.csv` are identical to that commit; the other files were regenerated from them with `notebooks/nep_panel_delay_explorer.ipynb`.
Definitions: `nep_panel/docs/data.md`. Analysis: `nep_panel/reports/2026-11-04_probability_inputs/report.md`.

| File | Written by | Content |
|---|---|---|
| `panel.csv` | nep_panel `build.py` | one row per line and report (NEP 2012-2025, implementation reports 2018-2022): status, target year |
| `lines.csv` | nep_panel `build.py` | one row per line: outcome, commissioning date and precision |
| `delay_table.csv`, `cancellation.csv` | nep_panel `analysis.py` | Tables 1 and 2, used by the explorer's self-check |
| `delay_pmf.csv` | `notebooks/nep_panel_delay_explorer.ipynb` | delay distribution per status: status, delay (years, `inf` = beyond all observed), probability |
| `delay_pmf_boot.csv` | same | bootstrap estimates of the delay distribution: status, rep, delay, probability |
| `cancel_rate.csv` | same | probability of cancellation before commissioning per status, with counts |
| `delay_correlation.csv` | same | delay correlation: level (period), rho, 90 % interval (lo, hi), groups |

`notebooks/build_probabilities_from_nep_panel.ipynb` reads the last four. `data/pypsa-de/` is allowlisted in `.gitignore`,
so these files can be versioned.
