# PyPSA 1.4 upgrade: retire the `grid-master` env (pending validation)

Status 2026-11-18: investigated, **not applied**. Env files are unchanged.

## Why

- The `grid-master` (and `kvl`) pixi features install PyPSA from git at
  [`51986084`](https://github.com/PyPSA/PyPSA/commit/51986084bfb68d38e5b64021649cb339448112cb)
  (2026-10-06, pip version `1.3.0.post1.dev41+g51986084b`). Reason
  ([pixi.toml](../pixi.toml), comment above `[feature.grid-master.dependencies]`):
  the per-scenario KVL (`add_scenario_kvl`) needs PyPSA #1951, unreleased in 1.3.0.
- The `default` env resolves the released PyPSA 1.3.0. There,
  `test/test_build_grid_topology.py::test_stochastic_revives_retired_line_if_any_scenario_needs_it`
  fails: `n.remove` drops names from the first index level (scenario) of a
  stochastic network and raises `KeyError`. Fixed upstream in #1962.

## Upstream facts (checked in a local PyPSA clone)

| What | PR | Commit | Date |
|---|---|---|---|
| Scenario-indexed static data in model builders (needed by per-scenario KVL) | [#1951](https://github.com/PyPSA/PyPSA/pull/1951) | [`858e62d5`](https://github.com/PyPSA/PyPSA/commit/858e62d57d30708228d33e3778a496d9c184506f) | 2026-10-03 |
| `remove` from all scenarios in stochastic networks | [#1962](https://github.com/PyPSA/PyPSA/pull/1962) | [`ae2ce7f7`](https://github.com/PyPSA/PyPSA/commit/ae2ce7f73dea3c86502f64155af7859c213f9bf5) | 2026-10-02 |
| Inactive branches excluded from the cycle basis | [#2005](https://github.com/PyPSA/PyPSA/pull/2005) | [`ccc87d2a`](https://github.com/PyPSA/PyPSA/commit/ccc87d2a07ecffde7ef7793c67e7fcfd39c9a411) | 2026-10-08 |
| `grid-master` pin | - | [`51986084`](https://github.com/PyPSA/PyPSA/commit/51986084bfb68d38e5b64021649cb339448112cb) | 2026-10-06 |

- [v1.4.0](https://github.com/PyPSA/PyPSA/releases/tag/v1.4.0) (2026-10-09)
  contains all of the above: `git merge-base --is-ancestor 51986084 v1.4.0`
  succeeds, i.e. v1.4.0 = the `grid-master` pin + 12 newer commits
  ([compare](https://github.com/PyPSA/PyPSA/compare/51986084bfb68d38e5b64021649cb339448112cb...v1.4.0)).
- `pypsa 1.4.0` is on conda-forge (`pixi search pypsa`).
- PR links are derived from the PR numbers in the commit titles, not opened.

## Trial run (reverted)

1. `pixi.toml`: `pypsa = ">=1.4"`, then `pixi update pypsa`.
   - Main envs: only `pypsa` 1.3.0 -> 1.4.0.
   - `doc` env: bigger jump, pypsa 1.0.3 -> 1.4.0, linopy 0.5.7 -> 0.10.1,
     several google-cloud packages dropped from the lock.
2. `default` env with pypsa 1.4.0, linopy 0.9.1: `pytest test/` gave
   **170 passed, 2 skipped, 1 failed**.
   - The retired-line test above passes.
   - New failure: `test/test_inactive_lines.py::test_inactive_line_creates_phantom_cycle_without_detach`.
     It asserts the old PyPSA bug (an inactive line creates a phantom KVL
     cycle). #2005 fixed it, so the test must go. `detach_inactive_lines`
     (`scripts/solve_network.py`) becomes redundant but stays harmless.
   - A later rerun hung in `test/test_build_shapes.py::test_simplify_polys[10.0-...]`
     (downloads Natural Earth data). The first run passed it, so this is
     likely network-related, not PyPSA. Unverified.

## To do when applying

1. `pixi.toml`: `pypsa = ">=1.4"` and `linopy = ">=0.9"` in `[dependencies]`
   (today `>=0.8`; it only happens to resolve 0.9.1).
2. Remove the `grid-master` and `kvl` features and environments from `pixi.toml`;
   `pixi update pypsa linopy`.
3. Delete `test_inactive_line_creates_phantom_cycle_without_detach`; update the
   docstrings in `test/test_inactive_lines.py` and `detach_inactive_lines`
   ("PyPSA < 1.4 built the cycle basis from all lines ... fixed in #2005").
   Optionally drop `detach_inactive_lines`/`reattach_lines` afterwards.
4. Release note under "Bugfixes (stochastic grid)".
5. Cluster: switch job scripts / Snakemake profile from `grid-master` to `default`.

## Transmission losses with scenarios

- `stochastic_grid_solving` (`rules/pypsa-de/stochastic_grid.smk`) forces
  `transmission_losses: 0` for all grid variants, because PyPSA 1.3.0 raised in
  loss post-processing on stochastic networks.
- Fixed upstream in [#1892](https://github.com/PyPSA/PyPSA/pull/1892)
  ([`65bd7ab6`](https://github.com/PyPSA/PyPSA/commit/65bd7ab66239e11862990e030d1280fe8ce535bd)).
  Already in the `grid-master` pin `51986084` and in v1.4.0, not in 1.3.0.
- Toy check (triangle, load at C, `transmission_losses=8`, two equal scenarios at 0.5):

  | Env | Scenarios | Result |
  |---|---|---|
  | `grid-master` | no | optimal, objective 18592.4, losses 59.2 MWh |
  | `grid-master` | yes | optimal, objective 18592.4, losses 118.5 MWh (2 x 59.2) |
  | `default` (1.3.0) | yes | `ValueError: Cannot convert arrays with 3 dimensions` |

Open points before enabling losses:

1. Untested with the custom `add_scenario_kvl` and per-scenario line capacities.
2. Enabling changes the physics of every variant and reruns all LT solves.
3. Extendable lines need a finite `s_nom_max`, otherwise PyPSA raises
   "Loss approximation requires finite 's_nom_max'".
4. Post-1.4.0 PyPSA [#2104](https://github.com/PyPSA/PyPSA/pull/2104)
   (`5f06062a`, 2026-11-04, unreleased): "require scenario-invariant branch
   impedances in stochastic networks". The per-scenario topology scales
   `num_parallel` and hence `x` per scenario, so a PyPSA upgrade beyond 1.4.0
   may break the stochastic build. Judged from the commit title only; PR not read.

## Validation before applying

- Run one small stochastic case (`run_mode: full`) from `default` on PyPSA 1.4.0
  and compare objective, LT capacities and the cost matrix with the same case
  on `grid-master`. Expected: identical up to solver noise, because
  `detach_inactive_lines` already did what #2005 now does. The other new commits
  (unit commitment in rolling horizon, netCDF import speed, linopy warnings)
  look irrelevant here, judged by their titles only.
