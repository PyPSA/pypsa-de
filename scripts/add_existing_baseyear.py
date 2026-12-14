# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT
"""
Add existing power and heating capacities to the network for the first
planning horizon.

Conventional power plants from the powerplantmatching database and historic
renewable capacities from IRENA statistics are binned into installation-year
groups and added as non-extendable assets with build year and remaining
lifetime, so that they retire over the planning horizons. Biomass and biogas
power-only plants use CHP electrical parameters without a heat output. Biogas
CHP and power-only plants share a fuel-limited minimum dispatch. Renewable
capacities per country are distributed across generators in proportion to
their technical potential, and a share of solar capacity can be assigned to
rooftop PV. For heating, the existing capacities of heat pumps, resistive
heaters and gas, oil and biomass boilers per region are spread over the
grouping years assuming a constant installation rate in the past and added
as links with the efficiencies of the respective heat system. Capacities
below a threshold are dropped and new assets receive the base year as build
year. Used under myopic and perfect foresight.
"""

import logging
import re
from types import SimpleNamespace

import numpy as np
import pandas as pd
import powerplantmatching as pm
import pypsa
import xarray as xr

from scripts.build_energy_totals import cartesian
from scripts.definitions.heat_system import HeatSystem
from scripts.prepare_sector_network import (
    cement_kiln_parameters,
    define_spatial,
)

logger = logging.getLogger(__name__)

CHP_CARRIERS = {
    "Hard Coal": "coal",
    "Lignite": "lignite",
    "Natural Gas": "gas",
    "Bioenergy": "solid biomass",
    "Solid Biomass": "solid biomass",
    "Biogas": "biogas",
    "Waste": "waste",
}
CHP_COST_KEYS = {
    "Hard Coal": "central coal CHP",
    "Lignite": "central coal CHP",
    "Natural Gas": "central gas CHP",
    "Bioenergy": "central solid biomass CHP",
    "Solid Biomass": "central solid biomass CHP",
    "Biogas": "biogas CHP",
    "Waste": "waste CHP",
}
# Spatial fuel key of power plants without heat output
PP_FUELS = {
    "coal": "coal",
    "lignite": "lignite",
    "oil": "oil",
    "OCGT": "gas",
    "CCGT": "gas",
    "nuclear": "uranium",
    "biomass": "biomass",
    "biogas": "biogas",
}


def add_build_year_to_new_assets(n: pypsa.Network, baseyear: int) -> None:
    """
    Add build year to new assets in the network.

    Parameters
    ----------
    n : pypsa.Network
        Network to modify
    baseyear : int
        Year in which optimized assets are built
    """
    # Give assets with lifetimes and no build year the build year baseyear
    for c in n.components[["Link", "Generator", "Store"]]:
        if c.static.empty:
            continue
        assets = c.static.index[
            (c.static.lifetime != np.inf) & (c.static.build_year == 0)
        ]
        c.static.loc[assets, "build_year"] = baseyear

        # add -baseyear to name
        rename = pd.Series(c.static.index, c.static.index)
        rename[assets] += f"-{str(baseyear)}"
        c.static.rename(index=rename, inplace=True)

        # rename time-dependent
        selection = n.component_attrs[c.name].type.str.contains(
            "series"
        ) & n.component_attrs[c.name].status.str.contains("Input")
        for attr in n.component_attrs[c.name].index[selection]:
            c.dynamic[attr] = c.dynamic[attr].rename(columns=rename)


def add_existing_renewables(
    n: pypsa.Network,
    costs: pd.DataFrame,
    df_agg: pd.DataFrame,
    countries: list[str],
    renewable_carriers: list[str],
) -> None:
    """
    Add existing renewable capacities to conventional power plant data.

    Parameters
    ----------
    df_agg : pd.DataFrame
        DataFrame containing conventional power plant data
    costs : pd.DataFrame
        Technology cost data with 'lifetime' column indexed by technology
    n : pypsa.Network
        Network containing topology and generator data
    countries : list
        List of country codes to consider
    renewable_carriers: list
        List of renewable carriers in the network

    Returns
    -------
    None
        Modifies df_agg in-place
    """
    tech_map = {"solar": "PV", "onwind": "Onshore", "offwind-ac": "Offshore"}

    irena = pm.data.IRENASTAT().powerplant.convert_country_to_alpha2()
    irena = irena.query("Country in @countries")
    irena = irena.groupby(["Technology", "Country", "Year"]).Capacity.sum()

    irena = irena.unstack().reset_index()

    for carrier, tech in tech_map.items():
        if carrier not in renewable_carriers:
            continue
        df = (
            irena[irena.Technology.str.contains(tech)]
            .drop(columns=["Technology"])
            .set_index("Country")
        )
        df.columns = df.columns.astype(int)

        # calculate yearly differences
        df.insert(loc=0, value=0.0, column="1999")
        df = df.diff(axis=1).drop("1999", axis=1).clip(lower=0)

        # distribute capacities among generators potential (p_nom_max)
        gen_i = n.generators.query("carrier == @carrier").index
        carrier_gens = n.generators.loc[gen_i]
        res_capacities = []
        for country, group in carrier_gens.groupby(
            carrier_gens.bus.map(n.buses.country)
        ):
            if country not in df.index:
                logger.warning(
                    f"No IRENA capacity data for {country}; skipping existing {carrier}."
                )
                continue
            fraction = group.p_nom_max / group.p_nom_max.sum()
            res_capacities.append(cartesian(df.loc[country], fraction))
        if not res_capacities:
            continue
        res_capacities = pd.concat(res_capacities, axis=1).T

        for year in res_capacities.columns:
            for gen in res_capacities.index:
                bus_bin = re.sub(f" {carrier}.*", "", gen)
                bus, bin_id = bus_bin.rsplit(" ", maxsplit=1)
                name = f"{bus_bin} {carrier}-{year}"
                capacity = res_capacities.loc[gen, year]
                if capacity > 0.0:
                    cost_key = carrier.split("-", maxsplit=1)[0]
                    df_agg.at[name, "Fueltype"] = carrier
                    df_agg.at[name, "Capacity"] = capacity
                    df_agg.at[name, "DateIn"] = year
                    df_agg.at[name, "lifetime"] = costs.at[cost_key, "lifetime"]
                    df_agg.at[name, "DateOut"] = (
                        year + costs.at[cost_key, "lifetime"] - 1
                    )
                    df_agg.at[name, "bus"] = bus
                    df_agg.at[name, "resource_class"] = bin_id

    df_agg["resource_class"] = df_agg["resource_class"].fillna(0)


def get_spatial_fuel_bus(spatial_fuel: SimpleNamespace, location: str) -> str:
    if "EU" in spatial_fuel.locations:
        return spatial_fuel.nodes[0]
    if hasattr(spatial_fuel, "df"):
        return spatial_fuel.df.loc[location, "nodes"]
    return spatial_fuel.nodes[pd.Index(spatial_fuel.locations).get_loc(location)]


def add_link(n: pypsa.Network, bus: str, suffix: str, params: dict) -> None:
    """Add a link; if it already exists (extendable), set p_nom and p_nom_min to the existing capacity."""
    name = f"{bus}{suffix}"
    if name in n.links.index:
        n.links.loc[name, ["p_nom", "p_nom_min"]] = params["p_nom"]
        return
    if params["carrier"] not in n.carriers.index:
        n.add("Carrier", params["carrier"])
    n.add("Link", bus, suffix=suffix, **params)


def add_chps(
    n: pypsa.Network,
    costs: pd.DataFrame,
    chps: pd.DataFrame,
    capacity_threshold: float,
    spatial: SimpleNamespace,
) -> None:
    """Add prepared PPM CHP plants using technology-cost efficiencies."""
    chps = chps.assign(carrier=chps["Fueltype"].map(CHP_CARRIERS))

    # Heat efficiency is direct where available, otherwise derived from c_b.
    heat_efficiencies = costs["efficiency-heat"].combine_first(
        costs["efficiency"].div(costs["c_b"])
    )
    chps["efficiency_power"] = chps["cost_key"].map(costs["efficiency"])
    chps["efficiency_heat"] = chps["cost_key"].map(heat_efficiencies)
    invalid_efficiencies = chps.loc[
        chps["efficiency_power"].isna()
        | chps["efficiency_power"].le(0)
        | chps["efficiency_heat"].isna()
        | chps["efficiency_heat"].le(0),
        "cost_key",
    ].unique()
    if len(invalid_efficiencies):
        raise ValueError(
            "Missing positive CHP efficiencies in technology costs for "
            f"{sorted(invalid_efficiencies)}"
        )

    grouped_chps = (
        chps.groupby(["grouping_year", "carrier", "bus", "cost_key"])
        .agg(Capacity=("Capacity", "sum"), lifetime=("lifetime", "mean"))
        .reset_index()
    )
    grouped_chps["efficiency_power"] = grouped_chps["cost_key"].map(costs["efficiency"])
    grouped_chps["efficiency_heat"] = grouped_chps["cost_key"].map(heat_efficiencies)
    grouped_chps["p_nom"] = grouped_chps["Capacity"] / grouped_chps["efficiency_power"]

    for row in grouped_chps.itertuples(index=False):
        if row.p_nom <= capacity_threshold:
            continue

        fuel_carrier = "biomass" if row.carrier == "solid biomass" else row.carrier
        spatial_fuel = vars(spatial)[fuel_carrier]
        bus0 = get_spatial_fuel_bus(spatial_fuel, row.bus)
        heat_bus_options = (
            [f"{row.bus} rural heat", f"{row.bus} urban central heat"]
            if row.carrier == "biogas"
            else [f"{row.bus} urban central heat", f"{row.bus} rural heat"]
        )
        heat_bus = next((bus for bus in heat_bus_options if bus in n.buses.index), "")
        link_carrier = (
            "biogas CHP"
            if row.carrier == "biogas"
            else f"urban central {row.carrier} CHP"
        )
        suffix = f" {link_carrier}-{row.grouping_year}"
        link_params = {
            "bus0": bus0,
            "bus1": row.bus,
            "bus2": heat_bus,
            "carrier": link_carrier,
            "p_nom": row.p_nom,
            "efficiency": row.efficiency_power,
            "efficiency2": row.efficiency_heat,
            "capital_cost": costs.at[row.cost_key, "capital_cost"]
            * row.efficiency_power,
            "onight_cost": costs.at[row.cost_key, "investment"] * row.efficiency_power,
            "marginal_cost": costs.at[row.cost_key, "VOM"] * row.efficiency_power,
            "build_year": row.grouping_year,
            "lifetime": row.lifetime,
        }
        if row.carrier not in {"biogas", "solid biomass"}:
            link_params["bus3"] = "co2 atmosphere"
            link_params["efficiency3"] = costs.at[row.carrier, "CO2 intensity"]
        add_link(n, row.bus, suffix, link_params)


def set_biogas_must_run(n: pypsa.Network, min_part_load: float) -> None:
    """Set a common minimum dispatch for biogas CHP and EOP within fuel limits."""
    plants = n.links.loc[
        n.links.carrier.isin(["biogas CHP", "biogas EOP"]) & n.links.p_nom.gt(0)
    ]
    for bus, group in plants.groupby("bus0"):
        potential = n.generators.loc[n.generators.bus == bus, "e_sum_max"].sum()
        # Leave 0.1% of the fuel potential as numerical slack.
        limit = (
            0.999
            * potential
            / (group.p_nom.sum() * n.snapshot_weightings.generators.sum())
        )
        n.links.loc[group.index, "p_min_pu"] = max(0, min(min_part_load, limit))


def add_power_capacities_installed_before_baseyear(
    n: pypsa.Network,
    costs: pd.DataFrame,
    grouping_years: list[int],
    baseyear: int,
    powerplants_file: str,
    countries: list[str],
    capacity_threshold: float,
    renewable_carriers: list[str],
    spatial: SimpleNamespace,
    min_part_load_biogas_chp: float,
    solar_rooftop_ratio: float = 0.5,
) -> None:
    """
    Add power generation capacities installed before base year.

    Parameters
    ----------
    n : pypsa.Network
        Network to modify
    costs : pd.DataFrame
        Technology costs
    grouping_years : list
        Intervals to group existing capacities
    baseyear : int
        Base year for analysis
    powerplants_file : str
        Path to powerplants CSV file
    countries : list
        List of countries to consider
    capacity_threshold : float
        Minimum capacity threshold
    renewable_carriers: list[str]
        List of renewable carriers in the network
    spatial: SimpleNamespace
        Container of spatial data
    min_part_load_biogas_chp : float
        Minimum biogas CHP and EOP dispatch as a fraction of fuel-input capacity
    solar_rooftop_ratio: float
        Ratio of solar capacity to assign to rooftop vs utility-scale (between 0 and 1)
    """
    logger.debug(f"Adding power capacities installed before {baseyear}")

    df_agg = pd.read_csv(powerplants_file, index_col=0)

    # CHPs are PPM plants of Set CHP; biogas plants without a Set are treated as CHP
    is_chp = (df_agg["Set"].eq("CHP") & df_agg["Fueltype"].isin(CHP_COST_KEYS)) | (
        df_agg["Fueltype"].eq("Biogas") & df_agg["Set"].isna()
    )

    # Replace Fueltype "Natural Gas" of PPs with the technology (OCGT or CCGT)
    natural_gas = ~is_chp & df_agg["Fueltype"].eq("Natural Gas")
    df_agg.loc[natural_gas, "Fueltype"] = df_agg.loc[natural_gas, "Technology"]

    # drop unused fueltypes and technologies of PPs
    unused = df_agg["Fueltype"].isin(
        [
            "Hydro",
            "Wind",
            "Solar",
            "Geothermal",
            "Waste",
            "Other",
            "CCGT, Thermal",
            "Battery",
            "Heat Storage",
        ]
    ) | df_agg["Technology"].isin(["Pv", "Storage Technologies"])
    df_agg = df_agg.loc[is_chp | ~unused].copy()
    is_chp = is_chp.loc[df_agg.index]

    rename_fuel = {
        "Hard Coal": "coal",
        "Lignite": "lignite",
        "Nuclear": "nuclear",
        "Oil": "oil",
        "OCGT": "OCGT",
        "CCGT": "CCGT",
        "Bioenergy": "biomass",
        "Solid Biomass": "biomass",
        "Biogas": "biogas",
    }
    df_agg.loc[~is_chp, "Fueltype"] = df_agg.loc[~is_chp, "Fueltype"].map(rename_fuel)

    # Biomass power-only plants use the electrical parameters of their CHP counterparts.
    df_agg["cost_key"] = df_agg["Fueltype"].replace(
        {"biogas": "biogas CHP", "biomass": "central solid biomass CHP"}
    )
    df_agg.loc[is_chp, "cost_key"] = df_agg.loc[is_chp, "Fueltype"].map(CHP_COST_KEYS)
    df_agg["is_chp"] = is_chp

    add_existing_renewables(
        df_agg=df_agg,
        costs=costs,
        n=n,
        countries=countries,
        renewable_carriers=renewable_carriers,
    )
    # drop empty plants and fill missing dates; the lifetime default is 30 years
    df_agg = df_agg.assign(
        **{
            c: pd.to_numeric(df_agg[c], errors="coerce")
            for c in ["Capacity", "DateIn", "DateOut"]
        }
    ).query("Capacity > 0")
    df_agg["DateIn"] = df_agg.groupby("Fueltype")["DateIn"].transform(
        lambda x: x.fillna(x.mean() // 1)
    )
    missing = df_agg["DateIn"].isna() | df_agg["bus"].isna()
    if missing.any():
        logger.info(
            f"Dropping {missing.sum()} power plants with missing DateIn or bus."
        )
        df_agg = df_agg.loc[~missing]
    lifetime = df_agg["cost_key"].map(costs["lifetime"]).fillna(30)
    df_agg["DateOut"] = df_agg["DateOut"].combine_first(df_agg["DateIn"] + lifetime)

    # drop retired plants and those outside the grouping years
    too_new = df_agg["DateIn"] > max(grouping_years)
    if too_new.any():
        logger.warning(
            f"There are {too_new.sum()} assets with build year "
            f"after last power grouping year {max(grouping_years)}. "
            "These assets are dropped and not considered."
            "Consider to redefine the grouping years to keep them."
        )
    df_agg = df_agg.loc[
        (df_agg["DateOut"] >= baseyear)
        & ~too_new
        & (df_agg["DateIn"] >= min(grouping_years))
    ].copy()
    df_agg["grouping_year"] = pd.cut(
        df_agg["DateIn"],
        bins=grouping_years,
        labels=grouping_years[1:],
        right=True,
        include_lowest=True,
    ).astype(int)
    # +1 because assuming phase out date at the end of the year
    df_agg["lifetime"] = df_agg["DateOut"] - df_agg["grouping_year"] + 1

    is_chp = df_agg["is_chp"].eq(True)
    is_pp = df_agg["Fueltype"].isin(PP_FUELS)
    add_chps(n, costs, df_agg[is_chp], capacity_threshold, spatial)
    add_pp(n, costs, df_agg[~is_chp & is_pp], capacity_threshold, spatial)
    set_biogas_must_run(n, min_part_load_biogas_chp)
    add_renewables(
        n,
        costs,
        df_agg[~is_chp & ~is_pp],
        baseyear,
        capacity_threshold,
        solar_rooftop_ratio,
    )


def add_pp(
    n: pypsa.Network,
    costs: pd.DataFrame,
    pps: pd.DataFrame,
    capacity_threshold: float,
    spatial: SimpleNamespace,
) -> None:
    """Add prepared PPM power plants without heat output as fuel-to-power links."""
    grouped_pps = (
        pps.groupby(["grouping_year", "Fueltype", "bus", "cost_key"])
        .agg(Capacity=("Capacity", "sum"), lifetime=("lifetime", "mean"))
        .reset_index()
    )
    for row in grouped_pps.itertuples(index=False):
        if row.Capacity <= capacity_threshold:
            continue

        fuel = PP_FUELS[row.Fueltype]
        spatial_fuel = vars(spatial)[fuel]
        bus0 = get_spatial_fuel_bus(spatial_fuel, row.bus)
        if bus0 not in n.buses.index:
            logger.info(f"add bus {bus0}")
            locations = pd.Series(
                list(spatial_fuel.locations), index=list(spatial_fuel.nodes)
            )
            n.add(
                "Bus",
                bus0,
                carrier=row.Fueltype,
                location=locations[bus0],
                unit="MWh_el",
            )

        eff = costs.at[row.cost_key, "efficiency"]
        carrier = {
            "biomass": "solid biomass EOP",
            "biogas": "biogas EOP",
        }.get(row.Fueltype, row.Fueltype)
        link_params = {
            "bus0": bus0,
            "bus1": row.bus,
            "carrier": carrier,
            "p_nom": row.Capacity / eff,
            "efficiency": eff,
            # NB: VOM, fixed cost and investment are per MWel
            "marginal_cost": eff * costs.at[row.cost_key, "VOM"],
            "capital_cost": eff * costs.at[row.cost_key, "capital_cost"],
            "onight_cost": eff * costs.at[row.cost_key, "investment"],
            "build_year": row.grouping_year,
            "lifetime": row.lifetime,
        }
        if row.Fueltype in {"biomass", "biogas"}:
            link_params["efficiency2"] = 0.0
        else:
            link_params["bus2"] = "co2 atmosphere"
            link_params["efficiency2"] = costs.at[fuel, "CO2 intensity"]
        add_link(n, row.bus, f" {carrier}-{row.grouping_year}", link_params)


def add_renewables(
    n: pypsa.Network,
    costs: pd.DataFrame,
    res: pd.DataFrame,
    baseyear: int,
    capacity_threshold: float,
    solar_rooftop_ratio: float = 0.5,
) -> None:
    """Add prepared existing renewable capacities as generators."""
    if solar_rooftop_ratio != 0 and (n.generators.carrier == "solar rooftop").any():
        solar = res["Fueltype"] == "solar"
        rooftop = res.loc[solar].assign(
            Fueltype="solar rooftop",
            Capacity=res.loc[solar, "Capacity"] * solar_rooftop_ratio,
        )
        res = res.assign(
            Capacity=res["Capacity"].where(
                ~solar, res["Capacity"] * (1 - solar_rooftop_ratio)
            )
        )
        res = pd.concat([res, rooftop])

    cost_keys = {
        "solar": "solar",
        "solar rooftop": "solar-rooftop",
        "onwind": "onwind",
        "offwind-ac": "offwind",
    }
    grouped = (
        res.groupby(["grouping_year", "Fueltype", "resource_class", "bus"])["Capacity"]
        .sum()
        .reset_index()
    )
    for row in grouped.itertuples(index=False):
        if row.Capacity <= capacity_threshold:
            continue

        name = f"{row.bus} {row.resource_class} {row.Fueltype}-{row.grouping_year}"
        if name in n.generators.index:
            n.generators.loc[name, ["p_nom", "p_nom_min"]] = row.Capacity
            continue

        # costs are taken from the existing network (grid connection, rooftop split)
        carrier_gens = n.generators.query("carrier == @row.Fueltype")
        base_year_name = f"{row.bus} {row.resource_class} {row.Fueltype}-{baseyear}"
        cost_key = cost_keys[row.Fueltype]
        n.add(
            "Generator",
            name,
            bus=n.generators.at[base_year_name, "bus"],
            carrier=row.Fueltype,
            p_nom=row.Capacity,
            marginal_cost=carrier_gens["marginal_cost"].mean(),
            capital_cost=carrier_gens["capital_cost"].mean(),
            onight_cost=carrier_gens["onight_cost"].mean(),
            efficiency=costs.at[cost_key, "efficiency"],
            p_max_pu=n.generators_t.p_max_pu[base_year_name],
            build_year=row.grouping_year,
            lifetime=costs.at[cost_key, "lifetime"],
        )

    # check if existing capacities are larger than technical potential
    existing_large = n.generators.query("p_nom_min > p_nom_max").index
    if len(existing_large):
        logger.warning(
            f"Existing capacities larger than technical potential for {existing_large},"
            " adjust technical potential to existing capacities"
        )
        n.generators.loc[existing_large, "p_nom_max"] = n.generators.loc[
            existing_large, "p_nom_min"
        ]


def get_efficiency(
    heat_system: HeatSystem,
    carrier: str,
    nodes: pd.Index,
    efficiencies: dict[str, float],
    costs: pd.DataFrame,
) -> pd.Series | float:
    """
    Computes the heating system efficiency based on the sector and carrier
    type.

    Parameters
    ----------
    heat_system : object
    carrier : str
        The type of fuel or energy carrier (e.g., 'gas', 'oil').
    nodes : pandas.Series
        A pandas Series containing node information used to match the heating efficiency data.
    efficiencies : dict
        A dictionary containing efficiency values for different carriers and sectors.
    costs : pandas.DataFrame
        A DataFrame containing boiler cost and efficiency data for different heating systems.

    Returns
    -------
    efficiency : pandas.Series or float
        A pandas Series mapping the efficiencies based on nodes for residential and services sectors, or a single
        efficiency value for other heating systems (e.g., urban central).

    Notes
    -----
    - For residential and services sectors, efficiency is mapped based on the nodes.
    - For other sectors, the default boiler efficiency is retrieved from the `costs` database.
    """

    if heat_system.value == "urban central":
        boiler_costs_name = getattr(heat_system, f"{carrier}_boiler_costs_name")
        efficiency = costs.at[boiler_costs_name, "efficiency"]
    elif heat_system.sector.value == "residential":
        key = f"{carrier} residential space efficiency"
        efficiency = nodes.str[:2].map(efficiencies[key])
    elif heat_system.sector.value == "services":
        key = f"{carrier} services space efficiency"
        efficiency = nodes.str[:2].map(efficiencies[key])
    else:
        raise ValueError(f"Heat system {heat_system} not defined.")

    return efficiency


def add_heating_capacities_installed_before_baseyear(
    n: pypsa.Network,
    costs: pd.DataFrame,
    baseyear: int,
    grouping_years: list[int],
    existing_capacities: pd.DataFrame,
    heat_pump_cop: xr.DataArray,
    heat_pump_source_types: dict[str, list[str]],
    efficiency_file: str,
    use_time_dependent_cop: bool,
    default_lifetime: int,
    energy_totals_year: int,
    capacity_threshold: float,
    use_electricity_distribution_grid: bool,
    spatial: SimpleNamespace,
) -> None:
    """
    Add heating capacities installed before base year.

    Parameters
    ----------
    n : pypsa.Network
        Network to modify
    costs : pd.DataFrame
        Technology costs
    baseyear : int
        Base year for analysis
    grouping_years : list
        Intervals to group capacities
    heat_pump_cop : xr.DataArray
        Heat pump coefficients of performance
    use_time_dependent_cop : bool
        Use time-dependent COPs
    default_lifetime : int
        Default lifetime for heating systems.
    existing_capacities : pd.DataFrame
        Existing heating capacity distribution
    heat_pump_source_types : dict
        Heat pump sources by system type
    efficiency_file : str
        Path to heating efficiencies file
    energy_totals_year : int
        Year for energy totals
    capacity_threshold : float
        Minimum capacity threshold
    use_electricity_distribution_grid : bool
        Whether to use electricity distribution grid
    spatial : SimpleNamespace
        Container of spatial data
    """
    logger.debug(f"Adding heating capacities installed before {baseyear}")

    # Load heating efficiencies
    heating_efficiencies = pd.read_csv(efficiency_file, index_col=[1, 0]).loc[
        energy_totals_year
    ]

    ratios = []
    valid_grouping_years = []

    for heat_system in existing_capacities.columns.get_level_values(0).unique():
        heat_system = HeatSystem(heat_system)

        nodes = pd.Index(
            n.buses.location[n.buses.index.str.contains(f"{heat_system} heat")]
        )

        if (
            not heat_system == HeatSystem.URBAN_CENTRAL
        ) and use_electricity_distribution_grid:
            nodes_elec = nodes + " low voltage"
        else:
            nodes_elec = nodes.str.split().str[:2].str.join(" ")
            too_large_grouping_years = [
                gy for gy in grouping_years if gy >= int(baseyear)
            ]
            if too_large_grouping_years:
                logger.warning(
                    f"Grouping years >= baseyear are ignored. Dropping {too_large_grouping_years}."
                )
            valid_grouping_years = pd.Series(
                [
                    int(grouping_year)
                    for grouping_year in grouping_years
                    if int(grouping_year) + default_lifetime > int(baseyear)
                    and int(grouping_year) < int(baseyear)
                ]
            )

            assert valid_grouping_years.is_monotonic_increasing

            if len(valid_grouping_years) == 0:
                logger.warning(
                    f"No valid grouping years found for {heat_system}. "
                    "No existing capacities will be added."
                )
                ratios = []
            else:
                # get number of years of each interval
                _years = valid_grouping_years.diff()
                # Fill NA from .diff() with value for the first interval
                if valid_grouping_years.size > 1:
                    _years[0] = valid_grouping_years[0] - baseyear + default_lifetime
                # Installation is assumed to be linear for the past
                ratios = _years / _years.sum()

        for ratio, grouping_year in zip(ratios, valid_grouping_years, strict=True):
            # Add heat pumps
            for heat_source in heat_pump_source_types[heat_system.system_type.value]:
                costs_name = heat_system.heat_pump_costs_name(heat_source)
                efficiency = (
                    heat_pump_cop.sel(
                        heat_system=heat_system.system_type.value,
                        heat_source=heat_source,
                        name=nodes,
                    )
                    .to_pandas()
                    .reindex(index=n.snapshots)
                    if use_time_dependent_cop
                    else costs.at[costs_name, "efficiency"]
                )

                n.add(
                    "Link",
                    nodes,
                    suffix=f" {heat_system} {heat_source} heat pump-{grouping_year}",
                    bus0=nodes + " " + heat_system.value + " heat",
                    bus1=nodes_elec,
                    carrier=f"{heat_system} {heat_source} heat pump",
                    efficiency=1 / efficiency.clip(lower=0.001),
                    capital_cost=costs.at[costs_name, "capital_cost"],
                    onight_cost=costs.at[costs_name, "investment"],
                    p_nom=existing_capacities.loc[
                        nodes, (heat_system.value, f"{heat_source} heat pump")
                    ]
                    * ratio,
                    p_max_pu=0,
                    p_min_pu=-1 * efficiency / efficiency.clip(lower=0.001),
                    build_year=int(grouping_year),
                    lifetime=costs.at[costs_name, "lifetime"],
                )

            # add resistive heater, gas boilers and oil boilers
            n.add(
                "Link",
                nodes,
                suffix=f" {heat_system} resistive heater-{grouping_year}",
                bus0=nodes_elec,
                bus1=nodes + " " + heat_system.value + " heat",
                carrier=heat_system.value + " resistive heater",
                efficiency=costs.at[
                    heat_system.resistive_heater_costs_name, "efficiency"
                ],
                capital_cost=(
                    costs.at[heat_system.resistive_heater_costs_name, "efficiency"]
                    * costs.at[heat_system.resistive_heater_costs_name, "capital_cost"]
                ),
                onight_cost=(
                    costs.at[heat_system.resistive_heater_costs_name, "efficiency"]
                    * costs.at[heat_system.resistive_heater_costs_name, "investment"]
                ),
                p_nom=(
                    existing_capacities.loc[
                        nodes, (heat_system.value, "resistive heater")
                    ]
                    * ratio
                    / costs.at[heat_system.resistive_heater_costs_name, "efficiency"]
                ),
                build_year=int(grouping_year),
                lifetime=costs.at[heat_system.resistive_heater_costs_name, "lifetime"],
            )

            efficiency = get_efficiency(
                heat_system, "gas", nodes, heating_efficiencies, costs
            )

            n.add(
                "Link",
                nodes,
                suffix=f" {heat_system} gas boiler-{grouping_year}",
                bus0="EU gas" if "EU gas" in spatial.gas.nodes else nodes + " gas",
                bus1=nodes + " " + heat_system.value + " heat",
                bus2="co2 atmosphere",
                carrier=heat_system.value + " gas boiler",
                efficiency=efficiency,
                efficiency2=costs.at["gas", "CO2 intensity"],
                capital_cost=(
                    costs.at[heat_system.gas_boiler_costs_name, "efficiency"]
                    * costs.at[heat_system.gas_boiler_costs_name, "capital_cost"]
                ),
                onight_cost=(
                    costs.at[heat_system.gas_boiler_costs_name, "efficiency"]
                    * costs.at[heat_system.gas_boiler_costs_name, "investment"]
                ),
                p_nom=(
                    existing_capacities.loc[nodes, (heat_system.value, "gas boiler")]
                    * ratio
                    / costs.at[heat_system.gas_boiler_costs_name, "efficiency"]
                ),
                build_year=int(grouping_year),
                lifetime=costs.at[heat_system.gas_boiler_costs_name, "lifetime"],
            )

            efficiency = get_efficiency(
                heat_system, "oil", nodes, heating_efficiencies, costs
            )

            n.add(
                "Link",
                nodes,
                suffix=f" {heat_system} oil boiler-{grouping_year}",
                bus0=spatial.oil.nodes,
                bus1=nodes + " " + heat_system.value + " heat",
                bus2="co2 atmosphere",
                carrier=heat_system.value + " oil boiler",
                efficiency=efficiency,
                efficiency2=costs.at["oil", "CO2 intensity"],
                capital_cost=costs.at[heat_system.oil_boiler_costs_name, "efficiency"]
                * costs.at[heat_system.oil_boiler_costs_name, "capital_cost"],
                onight_cost=costs.at[heat_system.oil_boiler_costs_name, "efficiency"]
                * costs.at[heat_system.oil_boiler_costs_name, "investment"],
                p_nom=(
                    existing_capacities.loc[nodes, (heat_system.value, "oil boiler")]
                    * ratio
                    / costs.at[heat_system.oil_boiler_costs_name, "efficiency"]
                ),
                build_year=int(grouping_year),
                lifetime=costs.at[
                    f"{heat_system.central_or_decentral} gas boiler", "lifetime"
                ],
            )

            efficiency = get_efficiency(
                heat_system, "biomass", nodes, heating_efficiencies, costs
            )

            # prevents redundant addition of urban central biomass boiler which tends to crash
            if (
                existing_capacities.loc[
                    nodes, (heat_system.value, "biomass boiler")
                ].sum()
                > 0
            ):
                n.add(
                    "Link",
                    nodes,
                    suffix=f" {heat_system} biomass boiler-{grouping_year}",
                    bus0=spatial.biomass.nodes,
                    bus1=nodes + " " + heat_system.value + " heat",
                    carrier=heat_system.value + " biomass boiler",
                    efficiency=efficiency,
                    capital_cost=efficiency
                    * costs.at["biomass boiler", "capital_cost"],
                    onight_cost=efficiency * costs.at["biomass boiler", "investment"],
                    p_nom=(
                        existing_capacities.loc[
                            nodes, (heat_system.value, "biomass boiler")
                        ]
                        * ratio
                        / efficiency
                    ),
                    build_year=int(grouping_year),
                    lifetime=costs.at["biomass boiler", "lifetime"],
                )

            # delete links with p_nom=nan corresponding to extra nodes in country
            n.remove(
                "Link",
                [
                    index
                    for index in n.links.index.to_list()
                    if str(grouping_year) in index and np.isnan(n.links.p_nom[index])
                ],
            )

            # delete links with capacities below threshold
            n.remove(
                "Link",
                [
                    index
                    for index in n.links.index.to_list()
                    if str(grouping_year) in index
                    and n.links.p_nom[index] < capacity_threshold
                ],
            )


def assign_industry_grouping_years(
    plants: pd.DataFrame,
    grouping_years: list[int],
    lifetimes: dict[str, float],
    baseyear: int,
) -> pd.DataFrame:
    """
    Assign existing industry plants to grouping years.

    Plants older than their technical lifetime still operate. They are assumed
    to be reinvested at the end of each lifetime. Plants of unknown age are
    assumed to be at half of their lifetime.

    Parameters
    ----------
    plants : pd.DataFrame
        Existing plants with columns carrier and build_year
    grouping_years : list[int]
        Intervals to group capacities
    lifetimes : dict[str, float]
        Technical lifetime per carrier
    baseyear : int
        Base year for analysis

    Returns
    -------
    pd.DataFrame
        Plants with column grouping_year
    """
    plants = plants[~(plants.build_year >= baseyear)]
    lifetime = plants.carrier.map(lifetimes)
    age = ((baseyear - plants.build_year) % lifetime).fillna(lifetime / 2)

    years = np.array([year for year in grouping_years if year < baseyear])
    i = np.searchsorted(years, baseyear - age, side="right")
    return plants.assign(grouping_year=years[i.clip(max=len(years) - 1)])


def add_existing_industry(
    n: pypsa.Network,
    options: dict,
    cf_industry: dict,
    plant_fn: str,
    sector_ratios_fn: str,
    grouping_years: list,
    baseyear: int,
    costs: pd.DataFrame,
    announced_retirement: bool,
) -> None:
    """
    Add existing industry plants depending on the industry options.

    Parameters
    ----------
    n : pypsa.Network
        Network to modify
    options: dict
        Sector config
    cf_industry: dict
        Industry config
    plant_fn: str
        Path to file for existing industry plants
    sector_ratios_fn: str
        Path to file with industry sector ratios, for endogenous cement
    grouping_years_industry: list
        Intervals to group capacities
    baseyear : int
        Base year for analysis
    costs : pd.DataFrame
        Technology costs
    announced_retirement : bool
        Retire blast furnaces in their announced retirement year
    """
    logger.info("Add existing industry plants.")

    plant_data = pd.read_csv(plant_fn)
    plant_data["Out"] = plant_data["Out"].fillna(0) if announced_retirement else 0
    lifetimes = {
        "cement": costs.at["cement dry clinker", "lifetime"],
        "Haber-Bosch": costs.at["Haber-Bosch", "lifetime"],
        "grey methanol": costs.at["SMR", "lifetime"],
        "gas DRI": costs.at["hydrogen direct iron reduction furnace", "lifetime"],
        "BOF": costs.at["blast furnace-basic oxygen furnace", "lifetime"],
    }
    plant_data = assign_industry_grouping_years(
        plant_data, grouping_years, lifetimes, baseyear
    )

    plant_data = plant_data.groupby(
        ["bus", "country", "carrier", "grouping_year", "Out"], as_index=False
    )["p_set"].sum()

    if "cement" in options["endogenous_sectors"]:
        # add cement
        cement = plant_data[plant_data.carrier == "cement"]
        cement.index = (
            cement["bus"] + " cement kiln-" + cement["grouping_year"].astype(str)
        )
        # get rid of capacities without demand
        cement_buses = n.loads[n.loads.carrier == "cement"].bus.to_list()
        cement_buses = [x.replace(" cement", "") for x in cement_buses]
        cement = cement[cement.bus.isin(cement_buses)]

        logger.info(f"Adding {len(cement)} existing cement links.")

        # cement production with the specific demands of the exogenous case
        kiln = cement_kiln_parameters(costs, sector_ratios_fn, pd.Index(cement.bus))

        n.add(
            "Link",
            cement.index,
            bus0=[bus + " cement heat" for bus in cement.bus],
            bus1=[bus + " cement" for bus in cement.bus],
            bus2=cement.bus,
            bus3=[bus + " cement emission" for bus in cement.bus],
            carrier="cement kiln",
            p_nom_extendable=False,
            p_nom=cement["p_set"] / 8760 / kiln["efficiency"],
            build_year=cement.grouping_year,
            **kiln,
        )

    if options["ammonia"]:
        ammonia = plant_data[plant_data.carrier == "Haber-Bosch"]
        index = [
            f"{bus} Haber-Bosch-{year}"
            for bus, year in zip(ammonia["bus"], ammonia["grouping_year"])
        ]
        ammonia.index = index
        logger.info(f"Adding {len(ammonia)} existing Haber-Bosch links.")
        # implementing via H2
        n.add(
            "Link",
            ammonia.index,
            bus0=list(ammonia.bus),
            bus1=[bus + " NH3" for bus in ammonia.bus]
            if options["ammonia"] == "regional"
            else "EU NH3",
            bus2=[bus + " H2" for bus in ammonia.bus],
            p_nom=ammonia["p_set"]
            .mul(cf_industry["MWh_NH3_per_tNH3"])
            .mul(costs.at["Haber-Bosch", "electricity-input"])
            .div(8760),
            p_nom_extendable=False,
            carrier="Haber-Bosch",
            efficiency=1 / costs.at["Haber-Bosch", "electricity-input"],
            efficiency2=-costs.at["Haber-Bosch", "hydrogen-input"]
            / costs.at["Haber-Bosch", "electricity-input"],
            capital_cost=costs.at["Haber-Bosch", "capital_cost"]
            / costs.at["Haber-Bosch", "electricity-input"],
            marginal_cost=costs.at["Haber-Bosch", "VOM"]
            / costs.at["Haber-Bosch", "electricity-input"],
            build_year=ammonia["grouping_year"],
            lifetime=costs.at["Haber-Bosch", "lifetime"],
        )

    # methanol
    meoh = plant_data[plant_data.carrier == "grey methanol"]
    index = [
        f"{bus} grey methanol-{year}"
        for bus, year in zip(meoh["bus"], meoh["grouping_year"])
    ]
    meoh.index = index
    logger.info(f"Adding {len(meoh)} existing methanolisation links.")
    # grey methanol
    capital_cost = (
        costs.at["SMR", "capital_cost"]
        + costs.at["methanolisation", "capital_cost"]
        * costs.at["grey methanol synthesis", "efficiency"]
    )
    co2_emissions = (
        costs.at["gas", "CO2 intensity"]
        - costs.at["grey methanol synthesis", "efficiency"]
        * costs.at["methanol", "CO2 intensity"]
    )
    n.add(
        "Link",
        meoh.index,
        bus0=[bus + " gas" for bus in meoh.bus] if options["gas_network"] else "EU gas",
        bus1="EU methanol",
        bus2="co2 atmosphere",
        p_nom_extendable=False,
        p_nom=meoh["p_set"]
        .mul(cf_industry["MWh_MeOH_per_tMeOH"])
        .div(costs.at["grey methanol synthesis", "efficiency"])
        .div(8760),
        carrier="grey methanol",
        efficiency=costs.at["grey methanol synthesis", "efficiency"],
        efficiency2=co2_emissions,
        capital_cost=capital_cost,
        build_year=meoh.grouping_year,
        lifetime=costs.at["SMR", "lifetime"],
    )

    if "steel" in options["endogenous_sectors"]:
        # natural gas DRI
        ng_dri = plant_data[plant_data.carrier == "gas DRI"]
        logger.info(f"Adding {len(ng_dri)} existing gas DRI links.")
        index = [
            f"{bus} gas DRI-{year}"
            for bus, year in zip(ng_dri["bus"], ng_dri["grouping_year"])
        ]
        ng_dri.index = index
        electricity_input = costs.at[
            "hydrogen direct iron reduction furnace", "electricity-input"
        ]
        marginal_cost = (
            costs.at["iron ore DRI-ready", "commodity"]
            * costs.at["hydrogen direct iron reduction furnace", "ore-input"]
            / electricity_input
        )

        n.add(
            "Link",
            ng_dri.index,
            bus0=list(ng_dri.bus),
            bus1=[bus + " hbi" for bus in ng_dri.bus]
            if not options["hbi_relocation"]
            else "EU hbi",
            bus2=[bus + " DRI reduction" for bus in ng_dri.bus],
            p_nom=ng_dri["p_set"].mul(electricity_input).div(8760),
            p_nom_extendable=False,
            carrier="DRI",
            efficiency=1 / electricity_input,
            efficiency2=-1 / electricity_input,
            capital_cost=costs.at[
                "hydrogen direct iron reduction furnace", "capital_cost"
            ]
            / electricity_input,
            marginal_cost=marginal_cost,
            build_year=ng_dri["grouping_year"],
            lifetime=costs.at["hydrogen direct iron reduction furnace", "lifetime"],
        )
        # BF-BOF
        bof = plant_data[plant_data.carrier == "BOF"]

        lifetime = bof["Out"] - bof["grouping_year"]
        lifetime[lifetime < 0] = costs.at[
            "blast furnace-basic oxygen furnace", "lifetime"
        ]

        index = [
            f"{bus} BOF-{year}-{out}"
            for bus, year, out in zip(bof["bus"], bof["grouping_year"], bof["Out"])
        ]
        bof.index = index
        logger.info(f"Adding {len(bof)} existing BOF links.")

        coal_input = costs.at["blast furnace-basic oxygen furnace", "coal-input"]
        marginal_cost = (
            costs.at["iron ore DRI-ready", "commodity"]
            * costs.at["blast furnace-basic oxygen furnace", "ore-input"]
            / coal_input
        )

        n.add(
            "Link",
            bof.index,
            bus0="EU coal",
            bus1=[bus + " steel" for bus in bof.bus],
            bus2=[bus + " BOF emission" for bus in bof.bus],
            p_nom=bof["p_set"].mul(coal_input).div(8760),
            p_nom_extendable=False,
            carrier="BOF",
            efficiency=1 / coal_input,
            efficiency2=costs.at["coal", "CO2 intensity"],
            marginal_cost=marginal_cost,
            capital_cost=costs.at["blast furnace-basic oxygen furnace", "capital_cost"]
            / coal_input,
            build_year=bof["grouping_year"],
            lifetime=lifetime.to_list(),
        )


def main(
    n: pypsa.Network,
    inputs,
    params,
    costs: pd.DataFrame,
) -> None:
    logger.info("Adding existing capacities")
    baseyear = params.horizons[0]
    renewable_carriers = set(params.electricity["renewable_carriers"])

    options = params.sector

    # define spatial resolution of carriers
    spatial = define_spatial(n.buses[n.buses.carrier == "AC"].index, options)
    add_build_year_to_new_assets(n, baseyear)

    grouping_years_power = params.existing_capacities["grouping_years_power"]
    grouping_years_heat = params.existing_capacities["grouping_years_heat"]
    min_part_load_biogas_chp = params.existing_capacities.get(
        "min_part_load_biogas_chp", 0.0
    )

    add_power_capacities_installed_before_baseyear(
        n=n,
        costs=costs,
        grouping_years=grouping_years_power,
        baseyear=baseyear,
        powerplants_file=inputs.powerplants,
        countries=params.countries,
        capacity_threshold=params.existing_capacities["threshold_capacity"],
        renewable_carriers=renewable_carriers,
        spatial=spatial,
        min_part_load_biogas_chp=min_part_load_biogas_chp,
        solar_rooftop_ratio=params.existing_capacities["solar_rooftop_ratio"],
    )

    if options["heating"]:
        add_heating_capacities_installed_before_baseyear(
            n=n,
            costs=costs,
            baseyear=baseyear,
            grouping_years=grouping_years_heat,
            heat_pump_cop=xr.open_dataarray(inputs.cop_profiles),
            use_time_dependent_cop=options["time_dep_hp_cop"],
            default_lifetime=params.existing_capacities["default_heating_lifetime"],
            existing_capacities=pd.read_csv(
                inputs.existing_heating_distribution,
                header=[0, 1],
                index_col=0,
            ),
            heat_pump_source_types=options["heat_pump_sources"],
            efficiency_file=inputs.heating_efficiencies,
            energy_totals_year=params["energy_totals_year"],
            capacity_threshold=params.existing_capacities["threshold_capacity"],
            use_electricity_distribution_grid=options["electricity_distribution_grid"],
            spatial=spatial,
        )

    if params.existing_capacities["industry_plants"]:
        add_existing_industry(
            n=n,
            options=options,
            cf_industry=params.industry,
            plant_fn=inputs.industry_plants,
            sector_ratios_fn=inputs.industry_sector_ratios,
            grouping_years=params.existing_capacities["grouping_years_industry"],
            baseyear=baseyear,
            costs=costs,
            announced_retirement=params.existing_capacities[
                "blast_furnace_announced_retirement"
            ],
        )
