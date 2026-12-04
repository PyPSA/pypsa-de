# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT
"""
Add existing power and heating capacities to the network for the first
planning horizon.

Conventional power plants from the powerplantmatching database and historic
renewable capacities from IRENA statistics are binned into installation-year
groups and added as non-extendable assets with build year and remaining
lifetime, so that they retire over the planning horizons. Renewable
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
            fraction = group.p_nom_max / group.p_nom_max.sum()
            res_capacities.append(cartesian(df.loc[country], fraction))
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


def add_power_capacities_installed_before_baseyear(
    n: pypsa.Network,
    costs: pd.DataFrame,
    grouping_years: list[int],
    baseyear: int,
    powerplants_file: str,
    german_chps_file: str,
    countries: list[str],
    capacity_threshold: float,
    lifetime_values: dict[str, float],
    lifetime_gas_chp: int,
    renewable_carriers: list[str],
    spatial: SimpleNamespace,
    options: dict,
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
    german_chps_file : str
        Path to custom powerplants CSV file
    countries : list
        List of countries to consider
    capacity_threshold : float
        Minimum capacity threshold
    lifetime_values : dict
        Default values for missing data
    lifetime_gas_chp: int,
        Lifetime for gas CHPs if missing
    renewable_carriers: list[str]
        List of renewable carriers in the network
    spatial: SimpleNamespace
        Container of spatial data
    options: dict,
    solar_rooftop_ratio: float
        Ratio of solar capacity to assign to rooftop vs utility-scale (between 0 and 1)
    """
    logger.debug(f"Adding power capacities installed before {baseyear}")

    df_agg = pd.read_csv(powerplants_file, index_col=0)
    if "DE" in df_agg.query("Set == 'CHP'").Country:
        msg = "PyPSA-DE reads in German CHPs from MaStR, not from powerplantmatching database. Please use `powerplants_filter` to remove DE CHPs from the powerplants.csv file."
        logger.error(msg)
        raise ValueError(msg)

    rename_fuel = {
        "Hard Coal": "coal",
        "Lignite": "lignite",
        "Nuclear": "nuclear",
        "Oil": "oil",
        "OCGT": "OCGT",
        "CCGT": "CCGT",
        "Bioenergy": "urban central solid biomass CHP",
    }

    # Replace Fueltype "Natural Gas" with the respective technology (OCGT or CCGT)
    natural_gas_mask = df_agg["Fueltype"] == "Natural Gas"
    df_agg.loc[natural_gas_mask, "Fueltype"] = df_agg.loc[
        natural_gas_mask, "Technology"
    ]

    fueltype_to_drop = [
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

    technology_to_drop = ["Pv", "Storage Technologies"]

    # drop unused fueltypes and technologies
    df_agg = df_agg[~df_agg["Fueltype"].isin(fueltype_to_drop)]
    df_agg = df_agg[~df_agg["Technology"].isin(technology_to_drop)]
    df_agg["Fueltype"] = df_agg["Fueltype"].map(rename_fuel)

    # Fill missing DateIn
    df_agg["DateIn"] = df_agg.groupby("Fueltype")["DateIn"].transform(
        lambda x: x.fillna(x.mean() // 1)
    )

    missing_datein = df_agg.index[df_agg["DateIn"].isna()]
    if not missing_datein.empty:
        logger.info(f"Dropping {len(missing_datein)} power plants with missing DateIn.")
        if len(missing_datein) <= 100:  # log individual plants if not too many
            logger.info(
                f"Power plants dropped due to missing DateIn: {missing_datein.to_list()}"
            )

    df_agg.dropna(subset="DateIn", inplace=True)

    # Estimate missing DateOut
    df_agg["DateOut"] = df_agg.DateOut.combine_first(
        df_agg.DateIn + df_agg.Fueltype.map(costs.lifetime).fillna(30)
    )

    # include renewables in df_agg
    add_existing_renewables(
        df_agg=df_agg,
        costs=costs,
        n=n,
        countries=countries,
        renewable_carriers=renewable_carriers,
    )

    add_german_chp_plants(
        n,
        grouping_years,
        costs,
        baseyear,
        german_chps_file,
        lifetime_values,
        lifetime_gas_chp,
        capacity_threshold,
        spatial,
        options,
    )

    # drop assets which are already phased out / decommissioned
    phased_out = df_agg[df_agg["DateOut"] < baseyear].index
    df_agg.drop(phased_out, inplace=True)

    newer_assets = (df_agg.DateIn > max(grouping_years)).sum()
    if newer_assets:
        logger.warning(
            f"There are {newer_assets} assets with build year "
            f"after last power grouping year {max(grouping_years)}. "
            "These assets are dropped and not considered."
            "Consider to redefine the grouping years to keep them."
        )
        to_drop = df_agg[df_agg.DateIn > max(grouping_years)].index
        df_agg.drop(to_drop, inplace=True)

    df_agg["grouping_year"] = pd.cut(
        df_agg.DateIn,
        bins=grouping_years,
        labels=grouping_years[1:],
        right=True,
        include_lowest=True,
    ).astype(int)

    # calculate (adjusted) remaining lifetime before phase-out (+1 because assuming
    # phase out date at the end of the year)
    df_agg["lifetime"] = df_agg.DateOut - df_agg["grouping_year"] + 1

    df = df_agg.pivot_table(
        index=["grouping_year", "Fueltype", "resource_class"],
        columns="bus",
        values="Capacity",
        aggfunc="sum",
    )

    has_solar_rooftop = (n.generators.carrier == "solar rooftop").any()
    if solar_rooftop_ratio != 0 and has_solar_rooftop:
        mask = df.index.get_level_values("Fueltype") == "solar"
        solar = df.loc[mask] * (1 - solar_rooftop_ratio)
        solar_rooftop = df.loc[mask] * solar_rooftop_ratio
        rest = df.loc[~mask]

        # Rename column of MultiIndex to add "solar rooftop" as Fueltype
        pos = solar_rooftop.index.names.index("Fueltype")
        arrays = [
            solar_rooftop.index.get_level_values(n) for n in solar_rooftop.index.names
        ]
        arrays[pos] = ["solar rooftop"] * len(solar_rooftop)
        solar_rooftop.index = pd.MultiIndex.from_arrays(
            arrays, names=solar_rooftop.index.names
        )

        df = pd.concat([rest, solar, solar_rooftop]).sort_index()

    lifetime = df_agg.pivot_table(
        index=["grouping_year", "Fueltype", "resource_class"],
        columns="bus",
        values="lifetime",
        aggfunc="mean",  # currently taken mean for clustering lifetimes
    )
    # A dictionary that translates carriers into keys for the spatial data structure
    carrier = {
        "OCGT": "gas",
        "CCGT": "gas",
        "coal": "coal",
        "oil": "oil",
        "lignite": "lignite",
        "nuclear": "uranium",
        "urban central solid biomass CHP": "biomass",
    }

    cost_key_dict = {
        "solar": "solar",
        "solar rooftop": "solar-rooftop",
        "onwind": "onwind",
        "offwind-ac": "offwind",
    }

    cost_key_dict = {
        "solar": "solar",
        "solar rooftop": "solar-rooftop",
        "onwind": "onwind",
        "offwind-ac": "offwind",
    }

    for grouping_year, generator, resource_class in df.index:
        # capacity is the capacity in MW at each node for this
        capacity = df.loc[grouping_year, generator, resource_class]
        capacity = capacity[~capacity.isna()]
        capacity = capacity[capacity > capacity_threshold]
        suffix = "-ac" if generator == "offwind" else ""
        name_suffix = f" {generator}{suffix}-{grouping_year}"
        asset_i = capacity.index + name_suffix
        if generator in ["solar", "solar rooftop", "onwind", "offwind-ac"]:
            asset_i = capacity.index + " " + resource_class + name_suffix
            name_suffix = " " + resource_class + name_suffix
            cost_key = cost_key_dict[generator]
            # to consider electricity grid connection costs or a split between
            # solar utility and rooftop as well, rather take cost assumptions
            # from existing network than from the cost database
            capital_cost = n.generators.loc[
                n.generators.carrier == generator + suffix, "capital_cost"
            ].mean()
            onight_cost = n.generators.loc[
                n.generators.carrier == generator + suffix, "onight_cost"
            ].mean()
            marginal_cost = n.generators.loc[
                n.generators.carrier == generator + suffix, "marginal_cost"
            ].mean()
            # check if assets are already in network (e.g. for 2020)
            already_build = n.generators.index.intersection(asset_i)
            new_build = asset_i.difference(n.generators.index)

            # this is for the year 2020
            if not already_build.empty:
                n.generators.loc[already_build, "p_nom"] = n.generators.loc[
                    already_build, "p_nom_min"
                ] = capacity.loc[already_build.str.replace(name_suffix, "")].values
            new_capacity = capacity.loc[new_build.str.replace(name_suffix, "")]

            name_suffix_by = f" {resource_class} {generator}{suffix}-{baseyear}"
            p_max_pu = n.generators_t.p_max_pu[capacity.index + name_suffix_by]

            if not new_build.empty:
                n.add(
                    "Generator",
                    new_capacity.index,
                    suffix=name_suffix,
                    bus=n.generators.bus[p_max_pu.columns].values,
                    carrier=generator,
                    p_nom=new_capacity,
                    marginal_cost=marginal_cost,
                    capital_cost=capital_cost,
                    onight_cost=onight_cost,
                    efficiency=costs.at[cost_key, "efficiency"],
                    p_max_pu=p_max_pu.values,
                    build_year=grouping_year,
                    lifetime=costs.at[cost_key, "lifetime"],
                )

        else:
            bus0 = vars(spatial)[carrier[generator]].nodes
            if "EU" not in vars(spatial)[carrier[generator]].locations:
                bus0 = bus0.intersection(capacity.index + " " + carrier[generator])

            # check for missing bus
            missing_bus = pd.Index(bus0).difference(n.buses.index)
            if not missing_bus.empty:
                logger.info(f"add buses {missing_bus}")
                spatial_carrier = vars(spatial)[carrier[generator]]
                locations = pd.Series(
                    list(spatial_carrier.locations), index=list(spatial_carrier.nodes)
                )
                n.add(
                    "Bus",
                    missing_bus,
                    carrier=generator,
                    location=locations[missing_bus].values,
                    unit="MWh_el",
                )

            already_build = n.links.index.intersection(asset_i)
            new_build = asset_i.difference(n.links.index)
            if (grouping_year, generator) in lifetime.index:
                lifetime_assets = lifetime.loc[
                    grouping_year, generator, resource_class
                ].dropna()
            else:
                lifetime_assets = costs.at[generator, "lifetime"]

            # this is for the year 2020
            if not already_build.empty:
                n.links.loc[already_build, "p_nom_min"] = (
                    capacity.loc[already_build.str.replace(name_suffix, "")].values
                    / n.links.loc[already_build, "efficiency"]
                )

            if not new_build.empty:
                new_capacity = capacity.loc[new_build.str.replace(name_suffix, "")]

                if generator != "urban central solid biomass CHP":
                    n.add(
                        "Link",
                        new_capacity.index,
                        suffix=name_suffix,
                        bus0=bus0,
                        bus1=new_capacity.index,
                        bus2="co2 atmosphere",
                        carrier=generator,
                        marginal_cost=costs.at[generator, "efficiency"]
                        * costs.at[generator, "VOM"],  # NB: VOM is per MWel
                        capital_cost=costs.at[generator, "efficiency"]
                        * costs.at[
                            generator, "capital_cost"
                        ],  # NB: fixed cost is per MWel
                        onight_cost=costs.at[generator, "efficiency"]
                        * costs.at[
                            generator, "investment"
                        ],  # NB: investment is per MWel
                        p_nom=new_capacity / costs.at[generator, "efficiency"],
                        efficiency=costs.at[generator, "efficiency"],
                        efficiency2=costs.at[carrier[generator], "CO2 intensity"],
                        build_year=grouping_year,
                        lifetime=lifetime_assets.loc[new_capacity.index],
                    )
                else:
                    key = "central solid biomass CHP"
                    central_heat = n.buses.query(
                        "carrier == 'urban central heat'"
                    ).location.unique()
                    heat_buses = new_capacity.index.map(
                        lambda i: i + " urban central heat" if i in central_heat else ""
                    )
                    n.add(
                        "Link",
                        new_capacity.index,
                        suffix=name_suffix,
                        bus0=spatial.biomass.df.loc[new_capacity.index]["nodes"].values,
                        bus1=new_capacity.index,
                        bus2=heat_buses,
                        carrier=generator,
                        p_nom=new_capacity / costs.at[key, "efficiency"],
                        capital_cost=costs.at[key, "capital_cost"]
                        * costs.at[key, "efficiency"],
                        onight_cost=costs.at[key, "investment"]
                        * costs.at[key, "efficiency"],
                        marginal_cost=costs.at[key, "efficiency"]
                        * costs.at[key, "VOM"],  # NB: VOM is per MWel
                        efficiency=costs.at[key, "efficiency"],
                        efficiency2=costs.at[key, "efficiency-heat"],
                        build_year=grouping_year,
                        lifetime=lifetime_assets.loc[new_capacity.index],
                    )
        # check if existing capacities are larger than technical potential
        existing_large = n.generators[
            n.generators["p_nom_min"] > n.generators["p_nom_max"]
        ].index
        if len(existing_large):
            logger.warning(
                f"Existing capacities larger than technical potential for {existing_large},\
                           adjust technical potential to existing capacities"
            )
            n.generators.loc[existing_large, "p_nom_max"] = n.generators.loc[
                existing_large, "p_nom_min"
            ]


def add_german_chp_plants(
    n,
    grouping_years,
    costs,
    baseyear,
    german_chps_file,
    lifetime_values,
    lifetime_gas_chp,
    capacity_threshold,
    spatial,
    options,
):
    # rename fuel of CHPs - lignite not in DEA database
    rename_fuel = {
        "Hard Coal": "coal",
        "Coal": "coal",
        "Lignite": "lignite",
        "Natural Gas": "gas",
        "Biomasse": "solid biomass",
        "Biogas": "biogas",
        "Oil": "oil",
    }

    ppl = pd.read_csv(german_chps_file, dtype={"bus": "str"})

    # drop assets which are already phased out / decommissioned
    # drop hydro, waste and oil fueltypes for CHP
    limit = np.max(grouping_years)  # noqa
    drop_fueltypes = ["Hydro", "Other", "Waste", "nicht biogener Abfall"]  # noqa
    chp = ppl.query(
        "Set == 'CHP' and (DateOut >= @baseyear or DateOut != DateOut) and (DateIn <= @limit or DateIn != DateIn) and Fueltype not in @drop_fueltypes"
    ).copy()

    chp.Fueltype = chp.Fueltype.map(rename_fuel)
    if "biogas" in chp.Fueltype:
        n.add("Carrier", "biogas CHP")
    # Fill missing DateIn, drop the remaining missing values afterwards
    chp["DateIn"] = chp.groupby("Fueltype")["DateIn"].transform(
        lambda x: x.fillna(x.mean() // 1)
    )
    missing_datein = chp.index[chp["DateIn"].isna()]
    if not missing_datein.empty:
        logger.info(f"Dropping {len(missing_datein)} CHP plants with missing DateIn.")
        if len(missing_datein) <= 20:  # log individual plants if not too many
            logger.info(
                f"CHPs dropped due to missing DateIn: {missing_datein.to_list()}"
            )

    chp.dropna(subset="DateIn", inplace=True)

    chp["grouping_year"] = pd.cut(
        chp.DateIn,
        bins=grouping_years,
        labels=grouping_years[1:],
        right=True,
        include_lowest=True,
    ).astype(int)

    # calculate remaining lifetime before phase-out (+1 because assuming
    # phase out date at the end of the year)
    chp["lifetime"] = (chp.DateOut - chp["grouping_year"] + 1).fillna(
        lifetime_values["lifetime"]
    )
    chp.loc[chp.Fueltype == "gas", "lifetime"] = (
        chp.DateOut - chp["grouping_year"] + 1
    ).fillna(lifetime_gas_chp)

    chp = chp.loc[
        chp.grouping_year + chp.lifetime > baseyear
    ]  # in add_brownfield this is build_year + lifetime <= baseyear

    # check if the CHPs were read in from MaStR for Germany
    assert "Capacity_thermal" in chp.columns, (
        "Column 'Capacity_thermal' is missing from the CHP dataframe. Make sure the data for this function is read from MaStR and correctly preprocessed."
    )

    if not options["industry"]:
        chp.query("Industry == False", inplace=True)

    assert ~chp.Capacity_thermal.isna().any(), (
        "Column 'Capacity_thermal' contains NaN values. Make sure the data for this function is read from MaStR and correctly preprocessed."
    )

    # exclude small CHPs below 500 kW except for biogas CHPs, which are often small-scale
    mastr_chp = chp.query(
        "(Capacity > 0.5) or (Capacity_thermal > 0.5) or (Fueltype == 'biogas')"
    )

    # separate CHPs with substantial power output from those with little power output
    # ratio chosen for reasonable backpressure coefficients c_b
    mastr_chp_power = mastr_chp.query("Capacity > 0.5 * Capacity_thermal").copy()
    mastr_chp_heat = mastr_chp.query("Capacity <= 0.5 * Capacity_thermal").copy()

    mastr_chp_power["p_nom"] = mastr_chp_power.eval("Capacity / Efficiency")
    mastr_chp_power["c_b"] = mastr_chp_power.eval("Capacity / Capacity_thermal")
    mastr_chp_power["c_b"] = mastr_chp_power["c_b"].clip(
        upper=costs.at["CCGT", "c_b"]
    )  # exclude outliers
    mastr_chp_power["efficiency-heat"] = mastr_chp_power.eval("Efficiency / c_b")

    # these CHPs are mainly biomass CHPs
    mastr_chp_heat["efficiency-heat"] = costs.at[
        "central solid biomass CHP", "efficiency-heat"
    ]
    mastr_chp_heat["p_nom"] = (
        mastr_chp_heat.Capacity_thermal / mastr_chp_heat["efficiency-heat"]
    )
    mastr_chp_heat["Efficiency"] = mastr_chp_heat.eval("Capacity / p_nom")
    eff_total_max = costs.loc[
        "central solid biomass CHP", ["efficiency-heat", "efficiency"]
    ].sum()
    eff_heat = mastr_chp_heat["efficiency-heat"]
    mastr_chp_heat["Efficiency"] = mastr_chp_heat["Efficiency"].clip(
        upper=eff_total_max - eff_heat
    )

    mastr_chp = pd.concat([mastr_chp_power, mastr_chp_heat])

    mastr_chp_efficiency_power = mastr_chp.pivot_table(
        index=["grouping_year", "Fueltype"],
        columns="bus",
        values="Efficiency",
        aggfunc=lambda x: np.average(x, weights=mastr_chp.loc[x.index, "p_nom"]),
    )

    mastr_chp_efficiency_heat = mastr_chp.pivot_table(
        index=["grouping_year", "Fueltype"],
        columns="bus",
        values="efficiency-heat",
        aggfunc=lambda x: np.average(x, weights=mastr_chp.loc[x.index, "p_nom"]),
    )

    mastr_chp_lifetime = mastr_chp.pivot_table(
        index=["grouping_year", "Fueltype"],
        columns="bus",
        values="lifetime",
        aggfunc=lambda x: np.average(x, weights=mastr_chp.loc[x.index, "p_nom"]),
    )
    mastr_chp_p_nom = mastr_chp.pivot_table(
        index=["grouping_year", "Fueltype"],
        columns="bus",
        values="p_nom",
        aggfunc="sum",
    )

    keys = {
        "coal": "central coal CHP",
        "gas": "central gas CHP",
        "waste": "waste CHP",
        "oil": "central gas CHP",
        "lignite": "central coal CHP",
    }
    # add everything as Link
    for grouping_year, generator in mastr_chp_p_nom.index:
        # capacity is the capacity in MW at each node for this
        p_nom = mastr_chp_p_nom.loc[grouping_year, generator]
        threshold = capacity_threshold
        p_nom = p_nom[p_nom > threshold]

        efficiency_power = mastr_chp_efficiency_power.loc[grouping_year, generator]
        efficiency_heat = mastr_chp_efficiency_heat.loc[grouping_year, generator]
        lifetime = mastr_chp_lifetime.loc[grouping_year, generator]

        for bus in p_nom.index:
            # check if link already exists and set p_nom_min and efficiency
            suffix = f" urban central {generator} CHP-{grouping_year}"
            if generator == "biogas":
                suffix = f" {generator} CHP-{grouping_year}"

            if bus + suffix in n.links.index:
                # only change p_nom_min and efficiency
                n.links.loc[bus + suffix, "p_nom_min"] = p_nom.loc[bus]
                n.links.loc[bus + suffix, "p_nom"] = p_nom.loc[bus]
                n.links.loc[bus + suffix, "efficiency"] = efficiency_power.loc[bus]
                n.links.loc[bus + suffix, "efficiency2"] = efficiency_heat.loc[bus]
                continue

            # bus1 represents electricity transmission node
            bus1 = " ".join(bus.split()[:2])
            if generator not in ["biogas", "solid biomass"]:
                # lignite CHPs are not in DEA database - use coal CHP parameters
                key = keys[generator]
                if "EU" in vars(spatial)[generator].locations:
                    bus0 = vars(spatial)[generator].nodes[0]
                else:
                    bus0 = vars(spatial)[generator].df.loc[bus, "nodes"]

                n.add(
                    "Link",
                    bus,
                    suffix=f" urban central {generator} CHP-{grouping_year}",
                    bus0=bus0,
                    bus1=bus1,
                    bus2=bus + " urban central heat",
                    bus3="co2 atmosphere",
                    carrier=f"urban central {generator} CHP",
                    p_nom=p_nom[bus],
                    capital_cost=costs.at[key, "capital_cost"]
                    * costs.at[key, "efficiency"],
                    onight_cost=costs.at[key, "investment"]
                    * costs.at[key, "efficiency"],
                    marginal_cost=costs.at[key, "VOM"],
                    efficiency=efficiency_power.loc[bus],
                    efficiency2=efficiency_heat.loc[bus],
                    efficiency3=costs.at[generator, "CO2 intensity"],
                    build_year=grouping_year,
                    lifetime=lifetime.loc[bus],
                )
            elif generator == "solid biomass":
                key = "central solid biomass CHP"
                n.add(
                    "Link",
                    bus,
                    suffix=f" urban {key}-{grouping_year}",
                    bus0=spatial.biomass.df.loc[bus1]["nodes"],
                    bus1=bus1,
                    bus2=bus + " urban central heat",
                    carrier=generator,
                    p_nom=p_nom[bus],
                    capital_cost=costs.at[key, "capital_cost"]
                    * costs.at[key, "efficiency"],
                    onight_cost=costs.at[key, "investment"]
                    * costs.at[key, "efficiency"],
                    marginal_cost=costs.at[key, "VOM"],
                    efficiency=efficiency_power.loc[bus],
                    efficiency2=efficiency_heat.loc[bus],
                    build_year=grouping_year,
                    lifetime=lifetime.loc[bus],
                )
            elif generator == "biogas":
                # uses the technological parameters of the central solid biomass CHP for biogas CHPs
                key = "central solid biomass CHP"
                # assuming biogas CHPs are relatively inflexible
                p_min_pu = 0.5
                # correcting for maximally available biogas potential at a given node
                potential = (
                    n.generators.query(
                        "carrier.str.contains('biogas') and bus.str.startswith(@bus)"
                    ).e_sum_max.sum()
                    * 3
                )
                p_min_pu = min(p_min_pu, potential / p_nom[bus] * 8760)
                # avoid numerical infeasibilities
                p_min_pu -= 0.001
                n.add(
                    "Link",
                    bus,
                    suffix=f" {generator} CHP-{grouping_year}",
                    bus0=spatial.biogas.df.loc[bus1]["nodes"],
                    bus1=bus1,
                    bus2=bus + " rural heat",
                    carrier=f"{generator} CHP",
                    p_nom=p_nom[bus],
                    capital_cost=costs.at[key, "capital_cost"]
                    * costs.at[key, "efficiency"],
                    onight_cost=costs.at[key, "investment"]
                    * costs.at[key, "efficiency"],
                    marginal_cost=costs.at[key, "VOM"],
                    efficiency=efficiency_power.loc[bus],
                    efficiency2=efficiency_heat.loc[bus]
                    * 0.5,  # assuming 50% of the produced heat is used for heat loads outside the biogas CHP plant, roughly based on https://www.unendlich-viel-energie.de/erneuerbare/bioenergie/fachverband-biogas-praesentiert-aktuelle-branchenzahlen
                    build_year=grouping_year,
                    lifetime=lifetime.loc[bus],
                )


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
    add_power_capacities_installed_before_baseyear(
        n=n,
        costs=costs,
        grouping_years=grouping_years_power,
        baseyear=baseyear,
        powerplants_file=inputs.powerplants,
        german_chps_file=inputs.get("german_chps", ""),
        countries=params.countries,
        capacity_threshold=params.existing_capacities["threshold_capacity"],
        lifetime_values=params.costs["fill_values"],
        lifetime_gas_chp=params.existing_capacities["fill_value_gas_chp_lifetime"],
        renewable_carriers=renewable_carriers,
        spatial=spatial,
        options=options,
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
