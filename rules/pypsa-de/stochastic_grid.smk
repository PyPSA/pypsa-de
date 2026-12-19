# SPDX-FileCopyrightText: Contributors to PyPSA-DE <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: CC BY 4.0
#
# Stochastic optimization over uncertain grid-expansion (AC line / DC link)
# capacities, myopic sector-coupled pathway only. See
# notebooks/stochastic_grid_uncertainty.ipynb for the underlying methodology.
#
# This is an opt-in analysis (enabled via config["stochastic_grid_scenarios"]),
# not part of the default `rule all` - request `stochastic_grid_analysis` (or
# any of its intermediate outputs) explicitly.

import itertools
import re

from scripts._helpers import check_lt_st_relaxations, lt_replaces_st

_sgs = config.get("stochastic_grid_scenarios", {})
GRID_SCENARIO_NAMES = list(_sgs.get("scenarios", {}).keys())
# Evaluation-only grids: solved and evaluated like a grid scenario (own portfolio
# row and realized-grid column in the cost matrix, plots), but without a
# probability - not part of the stochastic solve, the eev blend or the metrics.
GRID_EVALUATE_ONLY = list(_sgs.get("evaluate_only") or [])
GRID_EVAL_NAMES = GRID_SCENARIO_NAMES + GRID_EVALUATE_ONLY
_PROJECT_REPORT = RESULTS + "transmission_project_audit/{report_resolution}/{report_start}_until_{report_end}/"


# Independent, opt-in physical-project audit. No optimization/clustering input.
# Request any PDF or summary.json for an arbitrary start_until_end interval.
rule report_transmission_projects_default:
    input:
        expand(
            RESULTS + "transmission_project_audit/{report_resolution}/{interval}/summary.json",
            run=config["run"]["name"],
            report_resolution=["nuts2", "nuts3", "grid"],
            interval=["2025_until_2030", "2030_until_2035"],
        ),


rule report_transmission_projects:
    input:
        base_network=resources("networks/base.nc"),
        new_lines=resources("transmission_projects/new_lines.csv"),
        new_links=resources("transmission_projects/new_links.csv"),
        adjust_lines=resources("transmission_projects/adjust_lines.csv"),
        adjust_links=resources("transmission_projects/adjust_links.csv"),
        new_buses=resources("transmission_projects/new_buses.csv"),
        regions=lambda w: rules.retrieve_eu_nuts_2021.output[
            "shapes_level_3" if w.report_resolution == "nuts3" else "shapes_level_2"
        ],
        source_dirs=lambda w: [
            "data/transmission_projects/" + name
            for name, include in config_provider("transmission_projects", "include")(w).items()
            if include
        ],
    output:
        ac_internal=_PROJECT_REPORT + "AC_internal_{report_start}_until_{report_end}.pdf",
        ac_interconnectors=_PROJECT_REPORT + "AC_interconnectors_{report_start}_until_{report_end}.pdf",
        dc_internal=_PROJECT_REPORT + "DC_internal_{report_start}_until_{report_end}.pdf",
        dc_interconnectors=_PROJECT_REPORT + "DC_interconnectors_{report_start}_until_{report_end}.pdf",
        ledger=_PROJECT_REPORT + "project_ledger.csv",
        corridors=_PROJECT_REPORT + "nuts2_corridors.csv",
        sources=_PROJECT_REPORT + "source_audit.csv",
        summary=_PROJECT_REPORT + "summary.json",
    wildcard_constraints:
        report_start=r"\d{4}",
        report_end=r"\d{4}",
        report_resolution="nuts2|nuts3|grid",
    resources:
        mem_mb=4000,
    threads: 1
    message:
        "Auditing physical exogenous transmission projects: {wildcards.report_start} until {wildcards.report_end}"
    script:
        scripts("report_transmission_projects.py")

# Freeze foreign (non-DE) non-grid capacities to a solved reference network so
# the stochastic DE-grid comparison is not confounded by foreign capacity
# re-optimisation. Value: False (off), "optimal" (the plain solved
# network at the analysis year), or a grid_scenario name (that solved
# deterministic topology variant, e.g. "2035_exogen"). Complementary to
# outside_de_grid: it freezes everything outside DE EXCEPT the AC lines / DC
# links outside_de_grid controls. Applied to every topology variant except the
# source scenario itself (left unfrozen to define the capacities) - so the
# stochastic solve waits for that deterministic solve to finish.
#
# A reference (freeze source or freeze_trade reference) may also be a
# "reference-only" grid scenario: a valid grid_scenario name that is NOT in
# stochastic_grid_scenarios.scenarios. Its topology variant is built and solved
# like any deterministic one, but it is not part of the stochastic set (no
# probability, no portfolio evaluation, metrics or comparison plots).
_GRID_REF_ONLY_PATTERN = r"\d{4}_(?:exogen|optimal)(?:_(?:AC|DC|NS|WE)){0,2}"


def _is_grid_ref(ref):
    """True if `ref` names a solvable reference network: 'optimal', a grid
    scenario, or a reference-only grid scenario name."""
    import re

    return (
        ref == "optimal"
        or ref in GRID_SCENARIO_NAMES
        or re.fullmatch(_GRID_REF_ONLY_PATTERN, str(ref)) is not None
    )


_overlap = set(GRID_EVALUATE_ONLY) & set(GRID_SCENARIO_NAMES)
assert not _overlap, (
    f"stochastic_grid_scenarios.evaluate_only {sorted(_overlap)} must not repeat a weighted scenario"
)
for _gs in GRID_EVALUATE_ONLY:
    assert re.fullmatch(_GRID_REF_ONLY_PATTERN, str(_gs)), (
        f"stochastic_grid_scenarios.evaluate_only: {_gs!r} is not a grid scenario name "
        "'<year>_<kind>[_<carrier>][_<direction>]'"
    )

_FREEZE_SOURCE = _sgs.get("freeze_outside_de_capacities", False)
assert (not _FREEZE_SOURCE) or _is_grid_ref(_FREEZE_SOURCE), (
    "stochastic_grid_scenarios.freeze_outside_de_capacities must be false, "
    f"'optimal', or a grid_scenario name, got {_FREEZE_SOURCE!r}"
)

# Cap DE gross imports per carrier at a reference level scaled by a margin.
# Value: False (off, default) or a {carrier: "<ref><±margin>"} mapping, e.g.
# {AC: optimal, H2: "optimal+10", gas: "optimal-10", oil: "2035_exogen+5"}.
# The reference (per carrier) is a solved network - "optimal" or a grid_scenario -
# at the analysis year; the cap is its DE import times the margin factor
# (optimal+10 -> 1.10x, optimal-10 -> 0.90x, 1.1optimal -> 1.10x). Applied in each
# grid-topology solve; a carrier whose reference is this variant is skipped, so
# the stochastic solve waits for the referenced deterministic/optimal solve.
_FREEZE_TRADE = _sgs.get("freeze_trade", False)


def _freeze_trade_ref(spec):
    """Reference network name from a freeze_trade spec (margin ignored); mirrors
    additional_functionality.parse_trade_spec."""
    import re

    s = str(spec).strip()
    m = re.fullmatch(r"[0-9]*\.?[0-9]+([A-Za-z].*)", s)
    if m:
        return m.group(1).strip()
    m = re.fullmatch(r"(.+?)\s*[+-]\s*[0-9]*\.?[0-9]+", s)
    if m:
        return m.group(1).strip()
    return s


if _FREEZE_TRADE:
    assert isinstance(_FREEZE_TRADE, dict), (
        "stochastic_grid_scenarios.freeze_trade must be false or a "
        f"{{carrier: '<ref><±margin>'}} mapping, got {_FREEZE_TRADE!r}"
    )
    for _c, _spec in _FREEZE_TRADE.items():
        _r = _freeze_trade_ref(_spec)
        assert _is_grid_ref(_r), (
            f"freeze_trade[{_c!r}]={_spec!r}: reference {_r!r} must be 'optimal' "
            "or a grid_scenario name"
        )

# Run scope - trade completeness for speed:
# - "full": LT topology variants (incl. the native stochastic solve), the ST
#   portfolio evaluations, the WS/SP/EEV/EVPI/ECIU metrics, and the LT + ST
#   scenario-comparison plots.
# - "lt_only": only the LT topology variants (deterministic, eev AND the
#   stochastic solve) with their system / LT-comparison plots. No ST portfolio
#   evaluations and no stochastic metrics (both need the ST re-dispatch runs).
# - "lt_deterministic": like lt_only but the native stochastic solve is skipped
#   too, so no PyPSA scenario dimension is built at all - only the deterministic
#   + eev single-scenario topologies. The fastest path to topology results (and
#   it needs no PyPSA #1951 / grid-master env, since nothing is scenario-indexed).
# - "opt_only": build and solve ONLY the endogenous all-free reference network at
#   the target year (forces solve_endogenous_optimal on); no grid-topology
#   variants, no stochastic solve, no ST runs, no metrics, no comparison plots.
#   Follows the pathway selection (scenario.planning_horizons, see below): a
#   single target year solves it directly from add_existing_baseyear, a multi-year
#   pathway solves the myopic chain and brownfields the target off the prior year.
_GRID_RUN_MODE = _sgs.get("run_mode", "full")
assert _GRID_RUN_MODE in {"full", "lt_only", "lt_deterministic", "opt_only"}, (
    "stochastic_grid_scenarios.run_mode must be one of "
    f"'full'/'lt_only'/'lt_deterministic'/'opt_only', got {_GRID_RUN_MODE!r}"
)
_GRID_OPT_ONLY = _GRID_RUN_MODE == "opt_only"
_GRID_INCLUDE_STOCHASTIC = _GRID_RUN_MODE not in {"lt_deterministic", "opt_only"}
_GRID_INCLUDE_ST = _GRID_RUN_MODE == "full"

# Scenario-comparison plot variants: both in "full", LT only in lt_*, none in
# opt_only (a single "optimal" network has nothing to compare against).
if _GRID_INCLUDE_ST:
    _GRID_COMPARISON_VARIANTS = ["LT", "ST"]
elif _GRID_OPT_ONLY:
    _GRID_COMPARISON_VARIANTS = []
else:
    _GRID_COMPARISON_VARIANTS = ["LT"]

GRID_SCENARIO_VALUES = (
    GRID_EVAL_NAMES + ["eev"] + (["stochastic"] if _GRID_INCLUDE_STOCHASTIC else [])
)

# Investigation (target) year the grid analysis is built and solved for. The
# pathway is scenario.planning_horizons (the single source of truth, with
# foresight: myopic): a single year [Y] is built standalone via
# add_existing_baseyear ("optimise Y directly"); a multi-year pathway [..., Y]
# solves the myopic chain and brownfields Y off the prior year. Either way the
# grid analysis targets only the final year, so _GRID_HORIZONS defaults to
# max(scenario.planning_horizons); an explicit
# stochastic_grid_scenarios.planning_horizons still overrides it with a subset.
_scen_horizons = config.get("scenario", {}).get("planning_horizons", [])
_GRID_HORIZONS = _sgs.get("planning_horizons") or (
    [max(_scen_horizons)] if _scen_horizons else []
)

# First myopic-pathway horizon - the pristine, never-solved prenetwork used as
# the "grid stays put" baseline when auto-generating `*_exogen` scenario CSVs.
_GRID_FIRST_HORIZON = (
    str(min(config["scenario"]["planning_horizons"]))
    if config.get("scenario", {}).get("planning_horizons")
    else None
)


# "topology-stochastic" itself is excluded: it's the actual two-stage
# stochastic solve, kept on PyPSA's native scenario dimension (MultiIndex
# over the grid_scenario branches) rather than resolved into a single
# network. The Ariadne-variable export (like `assign_all_duals`/
# `transmission_losses` elsewhere in this file, see `stochastic_grid_solving`
# above) doesn't support that dimension. Its branches are unstacked into
# plain single-scenario networks instead (see
# unstack_stochastic_grid_topology below) and exported as
# "topology-stochastic__{grid_scenario}". All ST portfolio evaluations -
# including the "stochastic" portfolio's capacities dispatched onto one
# canvas - and the other LT topology variants are already plain
# single-scenario networks and are exported directly.
GRID_EXPORT_NETWORK_IDS_LT_TOPOLOGY = (
    []
    if _GRID_OPT_ONLY
    else [f"topology-{gs}" for gs in GRID_EVAL_NAMES + ["eev"]]
    + (
        [f"topology-stochastic__{gs}" for gs in GRID_SCENARIO_NAMES]
        if _GRID_INCLUDE_STOCHASTIC
        else []
    )
)


def _grid_pathway_years(target_year):
    """Configured myopic-pathway years up to and including `target_year`,
    oldest first - e.g. [2025, 2030] for target_year=2030. Used to mix the
    plain (suffix-less) `base_s_..._{year}.nc` pathway networks into the LT
    comparison alongside the target year's grid-topology variants, so the
    buildout leading up to the stochastic-grid analysis year is visible.
    """
    return sorted(y for y in config["scenario"]["planning_horizons"] if y <= target_year)


# "optimal" aliases whichever year a given rule instance's own
# {planning_horizons} wildcard is bound to; "optimal_YYYY" is a fixed
# earlier pathway year mixed into that (otherwise single-year) instance.
# The two never overlap for one target year, but the wildcard-constraint
# regex below is a static superset across every stochastic_grid_scenarios
# target year (usually just one), so both forms are listed.
_GRID_PATHWAY_YEARS_ALL = sorted(
    {
        y
        for target in _GRID_HORIZONS
        for y in _grid_pathway_years(target)
        if y != target
    }
)

# The endogenous "optimal"/"optimal_YYYY" reference networks are only built,
# solved and compared when opted into (see solve_endogenous_optimal); otherwise
# the comparison is purely over the grid-topology variants. run_mode "opt_only"
# forces it on (it IS the optimal-only mode) and exports just the target-year
# "optimal" - the myopic pathway's earlier years are still solved as brownfield
# dependencies, but not separately exported/plotted.
_GRID_SOLVE_OPTIMAL = _GRID_OPT_ONLY or _sgs.get("solve_endogenous_optimal", False)
if not _GRID_SOLVE_OPTIMAL:
    _GRID_OPTIMAL_IDS = []
elif _GRID_OPT_ONLY:
    _GRID_OPTIMAL_IDS = ["optimal"]
else:
    _GRID_OPTIMAL_IDS = ["optimal"] + [f"optimal_{y}" for y in _GRID_PATHWAY_YEARS_ALL]
GRID_EXPORT_NETWORK_IDS_LT = GRID_EXPORT_NETWORK_IDS_LT_TOPOLOGY + _GRID_OPTIMAL_IDS
GRID_EXPORT_NETWORK_IDS_ST = (
    [
        f"portfolio-{p}_on-{gs}_st"
        for p in GRID_SCENARIO_VALUES
        for gs in GRID_EVAL_NAMES
    ]
    if _GRID_INCLUDE_ST
    else []
)
GRID_EXPORT_NETWORK_IDS = GRID_EXPORT_NETWORK_IDS_LT + GRID_EXPORT_NETWORK_IDS_ST


wildcard_constraints:
    grid_scenario="|".join(GRID_SCENARIO_VALUES + [_GRID_REF_ONLY_PATTERN]),
    portfolio="|".join(GRID_SCENARIO_VALUES) if GRID_SCENARIO_VALUES else "(?!)",
    network_id="|".join(GRID_EXPORT_NETWORK_IDS) if GRID_EXPORT_NETWORK_IDS else "(?!)",


def _year_for_network_id(network_id, fallback_year):
    """Actual data year for one network_id: "optimal_YYYY" pins its own
    year, everything else (including plain "optimal") uses the enclosing
    rule instance's own {planning_horizons} wildcard value."""
    if network_id.startswith("optimal_"):
        return network_id.removeprefix("optimal_")
    return fallback_year


def _grid_network_path(clusters, opts, sector_opts, network_id, fallback_year):
    """.nc path for one network_id - suffix-less for "optimal"/"optimal_YYYY"
    (the plain pathway-reference network), `_{network_id}` suffixed for the
    regular topology-*/portfolio-*_st grid-scenario variants."""
    year = _year_for_network_id(network_id, fallback_year)
    suffix = "" if network_id == "optimal" or network_id.startswith("optimal_") else f"_{network_id}"
    return RESULTS + f"networks/base_s_{clusters}_{opts}_{sector_opts}_{year}{suffix}.nc"


def _grid_prenetwork_path(clusters, opts, sector_opts, network_id, fallback_year):
    """Pre-solve counterpart of _grid_network_path's network_id, for the
    grid-topology comparison maps (system_plots.py's
    plot_grid_topology_maps) - the network as handed to the solver, with
    whatever grid CSV override (if any) is already applied but before
    capacity/dispatch optimization:
    - "optimal"/"optimal_YYYY": the plain prepared network (no override).
    - "topology-{gs}"/"topology-stochastic__{gs}": {gs}'s own
      build_grid_topology output (the joint stochastic solve's
      "topology-stochastic__{gs}" branch starts from the exact same grid
      CSV override as the deterministic "topology-{gs}" one).
    - "portfolio-{p}_on-{gs}_st": {gs}'s build_grid_topology output too -
      that's the frozen "canvas" grid topology being evaluated against.
    """
    year = _year_for_network_id(network_id, fallback_year)
    if network_id.startswith("topology-stochastic__"):
        gs = network_id.removeprefix("topology-stochastic__")
    elif network_id.startswith("topology-"):
        gs = network_id.removeprefix("topology-")
    elif network_id.startswith("portfolio-") and network_id.endswith("_st"):
        gs = network_id.rsplit("_on-", 1)[1].removesuffix("_st")
    else:
        gs = None
    suffix = f"_topology-{gs}" if gs is not None else "_final"
    template = resources(
        "networks/base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}" + suffix + ".nc"
    )
    return (
        template.replace("{clusters}", clusters)
        .replace("{opts}", opts)
        .replace("{sector_opts}", sector_opts)
        .replace("{planning_horizons}", year)
    )


def _grid_scenario_generated_csv(wildcards, name, key):
    """Per-run resources path of an auto-generated scenario CSV (see
    build_grid_scenario_csvs). Used whenever a scenario has no explicit CSV
    path in config, so overrides are re-derived from the current topology
    instead of a hand-maintained file that goes stale on reclustering."""
    template = resources(
        "grid_scenarios/base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}_"
        + f"{name}_{key}.csv"
    )
    path = (
        template.replace("{clusters}", wildcards.clusters)
        .replace("{opts}", wildcards.opts)
        .replace("{sector_opts}", wildcards.sector_opts)
        .replace("{planning_horizons}", wildcards.planning_horizons)
    )
    # resources() leaves the {run} scenario wildcard for snakemake to expand,
    # which it does for input strings but not inside the nested params dict this
    # feeds (params.scenario_csvs in build_grid_topology), so resolve it here.
    return path.replace("{run}", wildcards.run) if "{run}" in path else path


def _grid_scenario_csv_map(wildcards):
    """{scenario: {'links': path, 'lines': path}} for the scenarios this
    build_grid_topology instance needs. Explicit config paths win (manual
    override); otherwise the auto-generated per-run resources path is used."""
    names = (
        GRID_SCENARIO_NAMES
        if wildcards.grid_scenario in ("stochastic", "eev")
        else [wildcards.grid_scenario]
    )
    cfg = config_provider("stochastic_grid_scenarios", "scenarios", default={})(wildcards)
    result = {}
    for name in names:
        entry = {}
        for key in ("links", "lines"):
            explicit = cfg.get(name, {}).get(key)
            entry[key] = (
                explicit.format(clusters=wildcards.clusters)
                if explicit
                else _grid_scenario_generated_csv(wildcards, name, key)
            )
        result[name] = entry
    return result


def get_grid_scenario_csvs(wildcards):
    return [p for entry in _grid_scenario_csv_map(wildcards).values() for p in entry.values()]


def _check_grid_ref(ref, key, wildcards):
    """Fail fast if a per-run reference network name is not 'optimal' or a grid scenario."""
    assert _is_grid_ref(ref), (
        f"run {wildcards.run!r}: stochastic_grid_scenarios.{key} references {ref!r}, "
        "must be 'optimal' or a grid_scenario name '<year>_<kind>[_<carrier>][_<direction>]'"
    )


def _freeze_source_network(wildcards):
    """Solved reference network whose foreign non-grid capacities are frozen into
    this build_grid_topology instance (see freeze_outside_de_capacities). Empty
    when the freeze is off, or when this variant IS the source scenario (left
    unfrozen so it defines the foreign capacities). "optimal" -> the plain solved
    network; a scenario name -> that solved "topology-<scenario>" variant; both at
    the instance's own analysis year."""
    freeze_source = config_provider(
        "stochastic_grid_scenarios", "freeze_outside_de_capacities", default=False
    )(wildcards)
    if not freeze_source:
        return []
    _check_grid_ref(freeze_source, "freeze_outside_de_capacities", wildcards)
    if wildcards.grid_scenario == freeze_source:
        return []
    base = (
        RESULTS
        + f"networks/base_s_{wildcards.clusters}_{wildcards.opts}_{wildcards.sector_opts}_{wildcards.planning_horizons}"
    )
    return base + (".nc" if freeze_source == "optimal" else f"_topology-{freeze_source}.nc")


def _freeze_trade_ref_networks(wildcards):
    """Solved reference networks whose DE gross imports cap this solve's imports
    (freeze_trade). Empty when off; a carrier whose reference is this very variant
    is dropped (self-reference). "optimal" -> the plain solved network, a scenario
    -> its solved topology variant; both at the instance's analysis year."""
    freeze_trade = config_provider(
        "stochastic_grid_scenarios", "freeze_trade", default=False
    )(wildcards)
    if not freeze_trade:
        return []
    base = (
        RESULTS
        + f"networks/base_s_{wildcards.clusters}_{wildcards.opts}_{wildcards.sector_opts}_{wildcards.planning_horizons}"
    )
    refs = {_freeze_trade_ref(spec) for spec in freeze_trade.values()}
    for r in refs:
        _check_grid_ref(r, "freeze_trade", wildcards)
    refs.discard(wildcards.grid_scenario)
    return [base + (".nc" if r == "optimal" else f"_topology-{r}.nc") for r in sorted(refs)]


def _grid_scenario_csv_source_networks(wildcards):
    """Networks build_grid_scenario_csvs reads: the canvas (target-year
    prenetwork the CSV is applied to) plus either the pristine first-horizon
    prenetwork (kind 'exogen') or the solved postnetwork of the scenario's own
    year (kind 'optimal'). Name is '<year>_<kind>[_<carrier>][_<direction>]';
    only year and kind pick the source network, so trailing filters are ignored
    here (see build_grid_scenario_csvs.parse_grid_scenario)."""
    year, kind = wildcards.grid_scenario.split("_")[:2]
    ins = {
        "canvas": resources(
            "networks/base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}_final.nc"
        )
    }
    if kind == "optimal":
        ins["solved"] = (
            RESULTS
            + f"networks/base_s_{wildcards.clusters}_{wildcards.opts}_{wildcards.sector_opts}_{year}.nc"
        )
    else:
        ins["pristine"] = (
            resources(
                "networks/base_s_{clusters}_{opts}_{sector_opts}_"
                + f"{_GRID_FIRST_HORIZON}_final.nc"
            )
            .replace("{clusters}", wildcards.clusters)
            .replace("{opts}", wildcards.opts)
            .replace("{sector_opts}", wildcards.sector_opts)
        )
    return ins


def _deep_update(base, override):
    """Recursively merge ``override`` into ``base`` (in place) and return it."""
    for k, v in (override or {}).items():
        if isinstance(v, dict) and isinstance(base.get(k), dict):
            _deep_update(base[k], v)
        else:
            base[k] = v
    return base


def stochastic_grid_solving(wildcards):
    """`solving` config adjusted for PyPSA scenario-dimension gaps.

    Two PyPSA limitations with the `n.set_scenarios()` scenario dimension used
    by the "stochastic" grid_scenario:

    - `assign_all_duals`: dual-assignment for custom (non-native) constraints
      doesn't support the scenario dimension (raises inside
      `pypsa.optimization.optimize.assign_duals`). Nothing in this analysis
      (WS/SP/EEV/EVPI/ECIU metrics) reads those shadow prices, so it is forced
      off for the stochastic solve ONLY; the single-scenario variants
      (deterministic, eev, portfolio evaluations) keep the configured
      `solving.options.assign_all_duals` - it works fine without a scenario
      dimension and it does not change the optimum, only whether duals are
      stored.
    - `transmission_losses`: post-processing of piecewise-linear line losses
      doesn't support the scenario dimension either (raises inside
      `pypsa.optimization.optimize.post_processing`; reported upstream at
      https://github.com/PyPSA/PyPSA/issues, not yet fixed as of PyPSA
      master). Disabled here for *all* variants (unlike assign_all_duals): it
      changes the physics/optimum, so keeping it uniform across the comparison
      matters, and this analysis compares *differences* in cost across
      grid-topology scenarios rather than absolute system cost.

    With `stochastic_grid_scenarios.load_shedding: lt_st` the LT solves also
    get load shedding, with the carriers and costs of
    `evaluate_solving.options.load_shedding` (the ST settings), so LT and ST
    share one relaxation. Default `st`: only the ST solves shed (see
    `evaluate_grid_portfolio_solving`).
    """
    import copy

    solving = copy.deepcopy(config_provider("solving", default={})(wildcards))
    solving["options"]["transmission_losses"] = 0
    shedding = config_provider(
        "stochastic_grid_scenarios", "load_shedding", default="st"
    )(wildcards)
    assert shedding in ("st", "lt_st"), (
        "stochastic_grid_scenarios.load_shedding must be 'st' or 'lt_st', "
        f"got {shedding!r}"
    )
    if shedding == "lt_st":
        evaluate_options = config_provider(
            "stochastic_grid_scenarios", "evaluate_solving", "options", default={}
        )(wildcards)
        _deep_update(
            solving["options"]["load_shedding"],
            copy.deepcopy(evaluate_options.get("load_shedding", {})),
        )
        solving["options"]["load_shedding"]["enable"] = True
    if wildcards.grid_scenario == "stochastic":
        # `assign_all_duals` is forced off for the scenario-dimension solve
        # only (it raises there); single-scenario variants keep the configured
        # solving.options.assign_all_duals. Then apply any stochastic-only
        # `solving` overrides (e.g. solver_options, options.*), deep-merged for
        # this solve alone - free-form, so new solver settings need no rule
        # change (add them under `stochastic_grid_scenarios: stochastic_solving`).
        solving["options"]["assign_all_duals"] = False
        stochastic_solving = config_provider(
            "stochastic_grid_scenarios", "stochastic_solving", default={}
        )(wildcards)
        _deep_update(solving, copy.deepcopy(stochastic_solving) or {})
    return solving


def evaluate_grid_portfolio_solving(wildcards):
    """`stochastic_grid_solving` plus load-shedding, for evaluate_grid_portfolio only.

    A portfolio sized for one grid topology can genuinely have no feasible
    dispatch when frozen and re-solved on a worse one (e.g. 2035_exogen's own
    portfolio evaluated against 2025_exogen's grid: less transmission, same
    fixed capacities) - a real capacity-adequacy shortfall, not a bug.
    Load-shedding turns that into a large-but-finite cost instead of a hard
    solver failure, so one infeasible cell doesn't take down the whole
    compute_stochastic_metrics comparison. On a feasible grid ST also sheds
    wherever that is cheaper than serving the load, so it can undercut the
    LT dispatch of the same portfolio (see compute_stochastic_metrics).

    The LT solves (solve_grid_topology_network) shed only with
    `stochastic_grid_scenarios.load_shedding: lt_st`: their capacity expansion
    may then shed instead of building peak capacity, which changes the
    portfolios this analysis compares.

    Finally, any evaluation-only `solving` overrides from
    `stochastic_grid_scenarios: evaluate_solving` are deep-merged in (e.g.
    options.co2_cap_slack.enable, or the solve_fallback escalation ladder read
    by evaluate_grid_portfolio.solve_with_fallback). Scoped here rather than in
    the global solver_options so that tuning the ST re-dispatch solves does not
    trigger reruns of the finished LT solves via the `params` rerun-trigger.
    """
    import copy

    solving = copy.deepcopy(stochastic_grid_solving(wildcards))
    solving["options"]["load_shedding"]["enable"] = True
    evaluate_solving = config_provider(
        "stochastic_grid_scenarios", "evaluate_solving", default={}
    )(wildcards)
    _deep_update(solving, copy.deepcopy(evaluate_solving) or {})
    return solving


def _cell_wildcards(wildcards, **values):
    """Copy of `wildcards` with `values` set, to read the config of another rule's cell.

    Built from `type(wildcards)`: the Wildcards class moved between snakemake
    versions (snakemake.io in 9.16, snakemake.iocontainers in 9.27)."""
    return type(wildcards)(fromdict={**dict(wildcards.items()), **values})


def _lt_topology_path(wildcards, grid_scenario):
    return (
        RESULTS
        + f"networks/base_s_{wildcards.clusters}_{wildcards.opts}_{wildcards.sector_opts}_{wildcards.planning_horizons}_topology-{grid_scenario}.nc"
    )


def _st_evaluation_path(wildcards, portfolio, grid_scenario):
    return (
        RESULTS
        + f"networks/base_s_{wildcards.clusters}_{wildcards.opts}_{wildcards.sector_opts}_{wildcards.planning_horizons}_portfolio-{portfolio}_on-{grid_scenario}_st.nc"
    )


def lt_replaces_st_cell(wildcards, portfolio, grid_scenario):
    """Whether the ST cell `portfolio` on `grid_scenario` reads its LT network.

    Only with `stochastic_grid_scenarios.diagonal_lt_fallback.enable`, and only
    for a diagonal cell (a grid scenario's portfolio on its own grid) whose ST
    solve failed with every `solve_fallback` tier (see `lt_replaces_st`). This is
    decided when the DAG is built, so a failed cell switches to its LT network
    on the next snakemake invocation. Raises if LT and ST relax the dispatch
    differently (see `check_lt_st_relaxations`).
    """
    cfg = config_provider(
        "stochastic_grid_scenarios", "diagonal_lt_fallback", default={"enable": False}
    )(wildcards)
    diagonal = portfolio == grid_scenario and grid_scenario in GRID_EVAL_NAMES
    if not (cfg["enable"] and diagonal):
        return False
    cell = _cell_wildcards(wildcards, portfolio=portfolio, grid_scenario=grid_scenario)
    st_solving = evaluate_grid_portfolio_solving(cell)
    check_lt_st_relaxations(
        stochastic_grid_solving(cell)["options"],
        st_solving["options"],
        cfg["allow_load_shedding_mismatch"],
        cfg["allow_co2_slack_mismatch"],
    )
    st_path = expand(_st_evaluation_path(cell, portfolio, grid_scenario), **dict(cell.items()))[0]
    return lt_replaces_st(st_path, st_solving.get("solve_fallback", []))


def _st_network_ids(wildcards):
    """GRID_EXPORT_NETWORK_IDS_ST of one run, with each cell that reads its LT
    network (see lt_replaces_st_cell) shown as that LT network, `topology-<grid>`."""
    if not _GRID_INCLUDE_ST:
        return []
    return [
        f"topology-{gs}" if lt_replaces_st_cell(wildcards, p, gs) else f"portfolio-{p}_on-{gs}_st"
        for p in GRID_SCENARIO_VALUES
        for gs in GRID_EVAL_NAMES
    ]


def _pathway_grid_cutoff(wildcards):
    """DE build-year cutoff of the exogenous grid in the myopic year before the
    target (see modify_prenetwork.transmission_cutoff); None for a direct run."""
    target = int(wildcards.planning_horizons)
    horizons = config_provider("scenario", "planning_horizons")(wildcards)
    prior = [y for y in horizons if y < target]
    if not prior:
        return None
    cutoffs = config_provider("pypsa-de", "exogenous_grid_cutoff_DE", default={})(
        wildcards
    )
    return cutoffs.get(max(prior), max(prior))


rule build_grid_scenario_csvs:
    input:
        unpack(_grid_scenario_csv_source_networks),
    output:
        lines=resources(
            "grid_scenarios/base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}_{grid_scenario}_lines.csv"
        ),
        links=resources(
            "grid_scenarios/base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}_{grid_scenario}_links.csv"
        ),
    log:
        logs(
            "build_grid_scenario_csvs_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}_{grid_scenario}.log"
        ),
    threads: 1
    resources:
        mem_mb=4000,
    params:
        scope=config_provider(
            "stochastic_grid_scenarios", "scope", default="de_and_interconnectors"
        ),
        pathway_grid_cutoff=_pathway_grid_cutoff,
    message:
        "Generating grid-scenario CSVs for '{wildcards.grid_scenario}' at {wildcards.clusters} clusters, {wildcards.planning_horizons} planning horizon"
    script:
        scripts("pypsa-de/build_grid_scenario_csvs.py")


rule build_grid_topology:
    input:
        network=resources(
            "networks/base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}_final.nc"
        ),
        csvs=get_grid_scenario_csvs,
        # Solved reference network for freeze_outside_de_capacities (empty when off
        # or when this variant is the source) - makes the stochastic solve wait for
        # the chosen deterministic/optimal solve. See _freeze_source_network.
        freeze_source=_freeze_source_network,
    output:
        network=resources(
            "networks/base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}_topology-{grid_scenario}.nc"
        ),
    log:
        logs(
            "build_grid_topology_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}_{grid_scenario}.log"
        ),
    threads: 1
    resources:
        mem_mb=16000,
    params:
        # Only the `scenarios` sub-dict, NOT the whole stochastic_grid_scenarios
        # block: sibling keys (run_mode, solve_endogenous_optimal,
        # stochastic_solve_resources, ...) don't affect the built topology
        # network, so passing them here would needlessly rerun this rule (and
        # the expensive downstream solve) via snakemake's `params` rerun-trigger
        # whenever one is toggled - e.g. switching run_mode lt_only -> full.
        grid_scenarios=config_provider("stochastic_grid_scenarios", "scenarios"),
        outside_de_grid=config_provider(
            "stochastic_grid_scenarios", "outside_de_grid", default="endogenous"
        ),
        grid_scenario=lambda w: w.grid_scenario,
        scenario_csvs=_grid_scenario_csv_map,
    message:
        "Building grid-topology variant '{wildcards.grid_scenario}' for {wildcards.clusters} clusters, {wildcards.planning_horizons} planning horizon"
    script:
        scripts("pypsa-de/build_grid_topology.py")


def _stochastic_solve_resource(wildcards, key):
    """Per-run `stochastic_solve_resources: <key>` override, else None. Only the
    "stochastic" variant uses it; every other variant falls back to the caller's
    general resource."""
    if wildcards.grid_scenario != "stochastic":
        return None
    res = config_provider(
        "stochastic_grid_scenarios", "stochastic_solve_resources", default={}
    )(wildcards)
    return (res or {}).get(key)


def grid_topology_solve_mem_mb(wildcards):
    """Solver memory for solve_grid_topology_network.

    The "stochastic" variant carries PyPSA's native scenario dimension, so its LP is
    much larger - and scales super-linearly in the number of scenarios - than the
    single-scenario variants. Its memory is set explicitly via
    `stochastic_grid_scenarios: stochastic_solve_resources: mem_mb`; unset (or any
    other variant) falls back to the general `solving: mem_mb`.
    """
    override = _stochastic_solve_resource(wildcards, "mem_mb")
    if override is not None:
        return override
    return config_provider("solving", "mem_mb")(wildcards)


def grid_topology_solve_runtime(wildcards):
    """Runtime for solve_grid_topology_network, analogous to
    grid_topology_solve_mem_mb: the "stochastic" variant may set
    `stochastic_grid_scenarios: stochastic_solve_resources: runtime`, otherwise the
    general `solving: runtime` applies (as it does for every other variant).
    """
    override = _stochastic_solve_resource(wildcards, "runtime")
    if override is not None:
        return override
    return config_provider("solving", "runtime", default="6h")(wildcards)


def grid_topology_solve_threads(wildcards):
    """Thread count for solve_grid_topology_network, analogous to
    grid_topology_solve_mem_mb: the "stochastic" variant may set
    `stochastic_grid_scenarios: stochastic_solve_resources: threads`, otherwise
    the general `solver_threads` applies (as for every other variant)."""
    override = _stochastic_solve_resource(wildcards, "threads")
    if override is not None:
        return override
    return solver_threads(wildcards)


rule solve_grid_topology_network:
    input:
        network=resources(
            "networks/base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}_topology-{grid_scenario}.nc"
        ),
        co2_totals_name=resources("co2_totals.csv"),
        energy_totals=resources("energy_totals.csv"),
        # Solved reference networks for freeze_trade import caps (empty when off);
        # makes this solve wait for the referenced deterministic/optimal solve.
        freeze_trade_refs=_freeze_trade_ref_networks,
    output:
        network=RESULTS
        + "networks/base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}_topology-{grid_scenario}.nc",
        config=RESULTS
        + "configs/config.base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}_topology-{grid_scenario}.yaml",
        model=(
            RESULTS
            + "models/base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}_topology-{grid_scenario}.nc"
            if config["solving"]["options"]["store_model"]
            else []
        ),
    log:
        solver=RESULTS
        + "logs/base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}_topology-{grid_scenario}_solver.log",
        memory=RESULTS
        + "logs/base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}_topology-{grid_scenario}_memory.log",
        python=RESULTS
        + "logs/base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}_topology-{grid_scenario}_python.log",
    benchmark:
        (
            RESULTS
            + "benchmarks/solve_grid_topology_network/base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}_topology-{grid_scenario}"
        )
    shadow:
        shadow_config
    threads: grid_topology_solve_threads
    resources:
        mem_mb=grid_topology_solve_mem_mb,
        runtime=grid_topology_solve_runtime,
    params:
        solving=stochastic_grid_solving,
        foresight=config_provider("foresight"),
        co2_sequestration_potential=config_provider(
            "sector", "co2_sequestration_potential", default=200
        ),
        custom_extra_functionality=input_custom_extra_functionality,
        energy_year=config_provider("energy", "energy_totals_year"),
        freeze_trade=config_provider("stochastic_grid_scenarios", "freeze_trade", default=False),
    message:
        "Solving grid-topology variant '{wildcards.grid_scenario}' for {wildcards.clusters} clusters, "
        "{wildcards.planning_horizons} planning horizon "
        "(threads={threads}, mem_mb={resources.mem_mb}, runtime={resources.runtime} min)"
    script:
        scripts("solve_network.py")


rule evaluate_grid_portfolio:
    input:
        portfolio=RESULTS
        + "networks/base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}_topology-{portfolio}.nc",
        canvas=resources(
            "networks/base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}_topology-{grid_scenario}.nc"
        ),
        co2_totals_name=resources("co2_totals.csv"),
        energy_totals=resources("energy_totals.csv"),
        # Same freeze_trade import caps as the LT solve of this grid_scenario, so
        # the re-dispatch faces the identical trade constraints (empty when off).
        freeze_trade_refs=_freeze_trade_ref_networks,
    output:
        network=RESULTS
        + "networks/base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}_portfolio-{portfolio}_on-{grid_scenario}_st.nc",
    log:
        solver=RESULTS
        + "logs/base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}_portfolio-{portfolio}_on-{grid_scenario}_st_solver.log",
        python=RESULTS
        + "logs/base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}_portfolio-{portfolio}_on-{grid_scenario}_st_python.log",
    benchmark:
        (
            RESULTS
            + "benchmarks/evaluate_grid_portfolio/base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}_portfolio-{portfolio}_on-{grid_scenario}"
        )
    shadow:
        shadow_config
    threads: solver_threads
    resources:
        mem_mb=config_provider("solving", "mem_mb"),
        runtime=config_provider("solving", "runtime", default="6h"),
    params:
        options=config_provider("solving", "options"),
        solving=evaluate_grid_portfolio_solving,
        gap_check=config_provider("stochastic_grid_scenarios", "gap_check"),
        foresight=config_provider("foresight"),
        co2_sequestration_potential=config_provider(
            "sector", "co2_sequestration_potential", default=200
        ),
        custom_extra_functionality=input_custom_extra_functionality,
        energy_year=config_provider("energy", "energy_totals_year"),
        freeze_trade=config_provider("stochastic_grid_scenarios", "freeze_trade", default=False),
    message:
        "Evaluating portfolio '{wildcards.portfolio}' capacities dispatched on grid topology '{wildcards.grid_scenario}'"
    script:
        scripts("pypsa-de/evaluate_grid_portfolio.py")


rule unstack_stochastic_grid_topology:
    """Extract one branch of the joint two-stage stochastic solve.

    `topology-stochastic` keeps PyPSA's native scenario dimension across
    both grid_scenario branches at once; this pulls one branch out as a
    plain single-scenario network so it can go through the same
    Ariadne-variable export as everything else (see network_id
    "topology-stochastic__{grid_scenario}" above).
    """
    input:
        network=RESULTS
        + "networks/base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}_topology-stochastic.nc",
    output:
        network=RESULTS
        + "networks/base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}_topology-stochastic__{grid_scenario}.nc",
    log:
        logs(
            "unstack_stochastic_grid_topology_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}_{grid_scenario}.log"
        ),
    threads: 1
    resources:
        mem_mb=16000,
    message:
        "Unstacking scenario '{wildcards.grid_scenario}' from the joint stochastic grid-topology network"
    script:
        scripts("pypsa-de/unstack_stochastic_grid_topology.py")


rule export_ariadne_variables_grid_scenario:
    """Ariadne-variable export for one grid-topology/portfolio network variant.

    Reuses export_ariadne_variables.py with a single-network input (instead
    of the full myopic-pathway network list), since each stochastic-grid
    variant is a standalone one-year network. All variants share the same
    `run` wildcard/scenario name, so - unlike the main export rule - the
    output is distinguished by `network_id` (e.g. "topology-stochastic" or
    "portfolio-eev_on-2025_exogen_st") rather than by scenario.
    """
    input:
        template="data/template_ariadne_database.xlsx",
        industry_demands=lambda w: [
            resources(
                "industrial_energy_demand_base_s_{clusters}_{planning_horizons}.csv"
            )
            .replace("{clusters}", w.clusters)
            .replace("{planning_horizons}", _year_for_network_id(w.network_id, w.planning_horizons))
        ],
        networks=lambda w: [
            _grid_network_path(w.clusters, w.opts, w.sector_opts, w.network_id, w.planning_horizons)
        ],
        costs=lambda w: [
            resources("costs_{planning_horizons}_processed.csv").replace(
                "{planning_horizons}", _year_for_network_id(w.network_id, w.planning_horizons)
            )
        ],
        industrial_production_per_country_tomorrow=lambda w: [
            resources(
                "industrial_production_per_country_tomorrow_{planning_horizons}-modified.csv"
            ).replace(
                "{planning_horizons}", _year_for_network_id(w.network_id, w.planning_horizons)
            )
        ],
        industry_sector_ratios=lambda w: [
            resources("industry_sector_ratios_{planning_horizons}.csv").replace(
                "{planning_horizons}", _year_for_network_id(w.network_id, w.planning_horizons)
            )
        ],
        industrial_production=resources("industrial_production_per_country.csv"),
        energy_totals=resources("energy_totals.csv"),
    output:
        exported_variables=RESULTS
        + "ariadne/exported_variables_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}_{network_id}.xlsx",
        exported_variables_full=RESULTS
        + "ariadne/exported_variables_full_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}_{network_id}.xlsx",
    log:
        logs(
            "export_ariadne_variables_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}_{network_id}.log"
        ),
    resources:
        mem_mb=16000,
    params:
        planning_horizons=lambda w: [int(_year_for_network_id(w.network_id, w.planning_horizons))],
        config_industry=config_provider("industry"),
        energy_totals_year=config_provider("energy", "energy_totals_year"),
        post_discretization=config_provider("solving", "options", "post_discretization"),
        NEP_year=lambda w: config_provider("costs", "custom_cost_fn")(w)[-8:-4],
        NEP_transmission=config_provider("costs", "transmission"),
    message:
        "Exporting Ariadne variables for grid-topology network variant '{wildcards.network_id}'"
    script:
        scripts("pypsa-de/export_ariadne_variables.py")


rule system_plots_grid_scenario:
    """system_plots.py for one grid-topology/portfolio network variant.

    Single-network/single-year counterpart of `system_plots` (which covers
    the full myopic pathway for a `run`), analogous to how
    export_ariadne_variables_grid_scenario relates to export_ariadne_variables.
    One output folder per `network_id`, since - like the export rule - all
    variants share the same `run`/scenario name.
    """
    params:
        planning_horizons=lambda w: [int(_year_for_network_id(w.network_id, w.planning_horizons))],
        plotting=config_provider("plotting"),
        output_dir=RESULTS + "system/plots/{network_id}",
    input:
        networks=lambda w: [
            _grid_network_path(w.clusters, w.opts, w.sector_opts, w.network_id, w.planning_horizons)
        ],
        prenetworks=lambda w: [
            _grid_prenetwork_path(w.clusters, w.opts, w.sector_opts, w.network_id, w.planning_horizons)
        ],
        regions_onshore=expand(
            resources("regions_onshore_base_s_{clusters}.geojson"),
            allow_missing=True,
        ),
    output:
        flag=touch(
            RESULTS
            + "system/plots/{network_id}/.system_plots_complete_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}.flag"
        ),
    resources:
        mem_mb=40000,
    log:
        logs(
            "system_plots_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}_{network_id}.log"
        ),
    message:
        "Plotting system plots for grid-topology network variant '{wildcards.network_id}'"
    script:
        scripts("pypsa-de/system_plots.py")


def _lt_network_ids(wildcards):
    """LT comparison set for one rule instance: the grid-topology variants
    (all at the instance's own {planning_horizons} year), plus - only when
    solve_endogenous_optimal is on - one suffix-less endogenous pathway network
    per configured year up to and including that target year ("optimal" for the
    target year itself, "optimal_YYYY" for each earlier one)."""
    if not _GRID_SOLVE_OPTIMAL:
        return GRID_EXPORT_NETWORK_IDS_LT_TOPOLOGY
    target_year = int(wildcards.planning_horizons)
    pathway_ids = [
        "optimal" if y == target_year else f"optimal_{y}"
        for y in _grid_pathway_years(target_year)
    ]
    return GRID_EXPORT_NETWORK_IDS_LT_TOPOLOGY + pathway_ids


def _comparison_network_ids(wildcards):
    return _lt_network_ids(wildcards) if wildcards.variant == "LT" else _st_network_ids(wildcards)


rule plot_grid_scenario_comparison:
    """Compare LT topology or ST portfolio-evaluation network variants.

    All variants share the same `run`/Scenario name (see
    export_ariadne_variables_grid_scenario above), so the comparison is
    keyed by `network_id` instead - one directory of plots per `variant`
    (LT topology-* networks, or ST portfolio-*_on-*_st networks).
    """
    input:
        networks=lambda w: [
            _grid_network_path(w.clusters, w.opts, w.sector_opts, nid, w.planning_horizons)
            for nid in _comparison_network_ids(w)
        ],
        exported_variables=lambda w: [
            RESULTS
            + f"ariadne/exported_variables_full_base_s_{w.clusters}_{w.opts}_{w.sector_opts}_{w.planning_horizons}_{nid}.xlsx"
            for nid in _comparison_network_ids(w)
        ],
        regions_onshore=expand(
            resources("regions_onshore_base_s_{clusters}.geojson"),
            allow_missing=True,
        ),
    output:
        directory(
            RESULTS
            + "scenario_comparison/{variant}/base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}"
        ),
    log:
        logs(
            "plot_grid_scenario_comparison_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}_{variant}.log"
        ),
    threads: 1
    resources:
        mem_mb=80000,
        runtime=480,  
    params:
        network_ids=lambda w: _comparison_network_ids(w),
        plotting=config_provider("plotting"),
    wildcard_constraints:
        variant="LT|ST",
    message:
        "Plotting {wildcards.variant} grid-scenario comparison"
    script:
        scripts("pypsa-de/plot_grid_scenario_comparison.py")


def get_topology_networks(wildcards):
    return {
        f"topology_{grid_scenario}": _lt_topology_path(wildcards, grid_scenario)
        for grid_scenario in GRID_SCENARIO_VALUES
    }


def get_evaluation_networks(wildcards):
    return {
        f"eval_{portfolio}__{grid_scenario}": (
            _lt_topology_path(wildcards, grid_scenario)
            if lt_replaces_st_cell(wildcards, portfolio, grid_scenario)
            else _st_evaluation_path(wildcards, portfolio, grid_scenario)
        )
        for portfolio in GRID_SCENARIO_VALUES
        for grid_scenario in GRID_EVAL_NAMES
    }


def _lt_cells(wildcards):
    """[portfolio, grid] of each ST cell that reads its LT network."""
    return [[gs, gs] for gs in GRID_EVAL_NAMES if lt_replaces_st_cell(wildcards, gs, gs)]


def _grid_network_id_targets(template):
    """Input function: `template` for every run and network id, without the ST
    ids of cells that read their LT network (exported as `topology-<grid>`)."""
    names = config["run"]["name"]
    keys = dict(
        run=names if isinstance(names, list) else [names],
        clusters=config["scenario"]["clusters"],
        opts=config["scenario"]["opts"],
        sector_opts=config["scenario"]["sector_opts"],
        planning_horizons=_GRID_HORIZONS,
    )

    def targets(wildcards):
        files = []
        for combo in itertools.product(*keys.values()):
            w = _cell_wildcards(wildcards, **{k: str(v) for k, v in zip(keys, combo)})
            solved_st = [nid for nid in _st_network_ids(w) if nid in GRID_EXPORT_NETWORK_IDS_ST]
            files += expand(template, **dict(w.items()), network_id=GRID_EXPORT_NETWORK_IDS_LT + solved_st)
        return files

    return targets


rule compute_stochastic_metrics:
    input:
        # unpack() flattens each function's returned dict into named inputs
        # directly (snakemake.input.topology_2025_exogen,
        # snakemake.input.eval_2035_exogen__2025_exogen, ...) - matches the
        # existing `unpack(input_network_year)` pattern in solve_perfect.smk.
        unpack(get_topology_networks),
        unpack(get_evaluation_networks),
    output:
        capacities=RESULTS
        + "scenario_comparison/stochastic_metrics/capacities_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}.csv",
        cost_matrix=RESULTS
        + "scenario_comparison/stochastic_metrics/cost_matrix_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}.csv",
        cost_matrix_total=RESULTS
        + "scenario_comparison/stochastic_metrics/cost_matrix_total_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}.csv",
        cost_matrix_outside_de=RESULTS
        + "scenario_comparison/stochastic_metrics/cost_matrix_outside_de_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}.csv",
        metrics=RESULTS
        + "scenario_comparison/stochastic_metrics/metrics_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}.csv",
        capacities_de=RESULTS
        + "scenario_comparison/stochastic_metrics/capacities_de_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}.csv",
        cost_matrix_de=RESULTS
        + "scenario_comparison/stochastic_metrics/cost_matrix_de_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}.csv",
        cost_matrix_de_grid=RESULTS
        + "scenario_comparison/stochastic_metrics/cost_matrix_de_grid_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}.csv",
        metrics_de=RESULTS
        + "scenario_comparison/stochastic_metrics/metrics_de_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}.csv",
        shedding=RESULTS
        + "scenario_comparison/stochastic_metrics/shedding_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}.csv",
        lt_st_consistency=RESULTS
        + "scenario_comparison/stochastic_metrics/lt_st_consistency_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}.csv",
        wait_and_see=RESULTS
        + "scenario_comparison/stochastic_metrics/wait_and_see_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}.csv",
        solver_gaps=RESULTS
        + "scenario_comparison/stochastic_metrics/solver_gaps_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}.csv",
        capacities_png=RESULTS
        + "scenario_comparison/stochastic_metrics/capacities_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}.png",
        cost_matrix_png=RESULTS
        + "scenario_comparison/stochastic_metrics/cost_matrix_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}.png",
        cost_matrix_total_png=RESULTS
        + "scenario_comparison/stochastic_metrics/cost_matrix_total_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}.png",
        cost_matrix_outside_de_png=RESULTS
        + "scenario_comparison/stochastic_metrics/cost_matrix_outside_de_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}.png",
        metrics_png=RESULTS
        + "scenario_comparison/stochastic_metrics/metrics_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}.png",
        capacities_de_png=RESULTS
        + "scenario_comparison/stochastic_metrics/capacities_de_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}.png",
        cost_matrix_de_png=RESULTS
        + "scenario_comparison/stochastic_metrics/cost_matrix_de_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}.png",
        cost_matrix_de_grid_png=RESULTS
        + "scenario_comparison/stochastic_metrics/cost_matrix_de_grid_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}.png",
        metrics_de_png=RESULTS
        + "scenario_comparison/stochastic_metrics/metrics_de_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}.png",
    log:
        logs(
            "compute_stochastic_metrics_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}.log"
        ),
    threads: 1
    resources:
        mem_mb=120000,
    params:
        grid_scenario_names=GRID_SCENARIO_NAMES,
        grid_scenario_values=GRID_SCENARIO_VALUES,
        evaluate_only=GRID_EVALUATE_ONLY,
        scenarios=config_provider("stochastic_grid_scenarios", "scenarios"),
        freeze_outside_de_capacities=config_provider(
            "stochastic_grid_scenarios", "freeze_outside_de_capacities", default=False
        ),
        gap_check=config_provider("stochastic_grid_scenarios", "gap_check"),
        lt_cells=_lt_cells,
    message:
        "Computing WS/SP/EEV/EVPI/ECIU stochastic-grid metrics for {wildcards.clusters} clusters, {wildcards.planning_horizons} planning horizon"
    script:
        scripts("pypsa-de/compute_stochastic_metrics.py")


rule stochastic_grid_analysis:
    input:
        # WS/SP/EEV/EVPI/ECIU metrics - only in the "full" run_mode (they need
        # the ST portfolio-evaluation re-dispatch runs).
        (
            expand(
                RESULTS
                + "scenario_comparison/stochastic_metrics/metrics_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}.csv",
                run=config["run"]["name"],
                clusters=config["scenario"]["clusters"],
                opts=config["scenario"]["opts"],
                sector_opts=config["scenario"]["sector_opts"],
                planning_horizons=_GRID_HORIZONS,
            )
            if _GRID_INCLUDE_ST
            else []
        ),
        # Endogenous "optimal" reference network (no grid_scenario override, so
        # grid Lines/DC-Links stay freely extendable rather than fixed to a
        # reduced-capacity CSV) - "no delay, grid can expand to its own optimum".
        # Opt-in via `stochastic_grid_scenarios: solve_endogenous_optimal` (and
        # always on in run_mode "opt_only"); not part of the WS/SP/EEV/EVPI/ECIU
        # comparison (grid buildout cost is endogenous here but
        # excluded-as-exogenous everywhere else), just produced alongside it for
        # manual inspection.
        (
            expand(
                RESULTS
                + "networks/base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}.nc",
                run=config["run"]["name"],
                clusters=config["scenario"]["clusters"],
                opts=config["scenario"]["opts"],
                sector_opts=config["scenario"]["sector_opts"],
                planning_horizons=_GRID_HORIZONS,
            )
            if _GRID_SOLVE_OPTIMAL
            else []
        ),
        # Ariadne-variable export (LT topology + ST portfolio-evaluation
        # networks), one xlsx per network variant since they all share the
        # same `run`/scenario name.
        _grid_network_id_targets(
            RESULTS
            + "ariadne/exported_variables_full_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}_{network_id}.xlsx"
        ),
        # Scenario-comparison plots - LT + ST in "full", LT only in lt_*, none in
        # opt_only (nothing to compare a single "optimal" network against).
        expand(
            RESULTS
            + "scenario_comparison/{variant}/base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}",
            run=config["run"]["name"],
            clusters=config["scenario"]["clusters"],
            opts=config["scenario"]["opts"],
            sector_opts=config["scenario"]["sector_opts"],
            planning_horizons=_GRID_HORIZONS,
            variant=_GRID_COMPARISON_VARIANTS,
        ),
        # Per-network-variant system plots (storage/capacity maps, energy
        # balances, capacity comparison) - one folder per network variant.
        _grid_network_id_targets(
            RESULTS
            + "system/plots/{network_id}/.system_plots_complete_base_s_{clusters}_{opts}_{sector_opts}_{planning_horizons}.flag"
        ),
    message:
        "Collected all stochastic-grid-scenario analysis outputs."
