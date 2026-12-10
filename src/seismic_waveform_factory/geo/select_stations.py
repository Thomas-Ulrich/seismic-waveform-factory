#!/usr/bin/env python3
import logging
import os
import random
from copy import deepcopy

import geopandas as gpd
import numpy as np
import pandas as pd
from geopy.distance import geodesic
from obspy import UTCDateTime, read_inventory
from obspy.core.inventory import Inventory
from pyproj import Transformer
from scipy import spatial

from seismic_waveform_factory.config.loader import ConfigLoader
from seismic_waveform_factory.config.schema import CONFIG_SCHEMA
from seismic_waveform_factory.config.utils import (
    categorize_waveform_kind_by_scale,
    determine_config_scale,
    extract_instaseis_db,
    extract_regional_durations,
    yaml_dump,
)
from seismic_waveform_factory.fault.fault_processing import (
    compute_shapely_polygon,
    get_fault_slip_coords,
)
from seismic_waveform_factory.figure.plot_station_map import generate_station_map
from seismic_waveform_factory.geo.utils import add_distance_backazimuth_to_df
from seismic_waveform_factory.waveform.retrieve import (
    filter_channels_by_availability,
    get_station_data,
    initialize_client,
    print_station_summary,
    retrieval_progress,
    retrieve_waveforms,
)

logger = logging.getLogger(__name__)

np.random.seed(42)
random.seed(42)


def generate_station_df(inv0):
    data = [
        {
            "network": net.code,
            "station": sta.code,
            "longitude": sta.longitude,
            "latitude": sta.latitude,
        }
        for net in inv0
        for sta in net
    ]
    return pd.DataFrame(data)


def compute_dict_network_station(df):
    networks = set(df["network"])
    network_station = {}
    for net in networks:
        network_station[net] = []
    for index, row in df.iterrows():
        network_station[row["network"]].append(row["station"])
    return network_station


def haversine_distance(lat1, lon1, lat2, lon2):
    """Return the geodesic distance (km) between two latitude-longitude points."""
    return geodesic((lat1, lon1), (lat2, lon2)).km


def remove_synthetics_from_inventory(original_inv):
    """Return a copy of the inventory without synthetic stations."""
    new_inv = Inventory()
    for net in original_inv:
        stations = [
            sta
            for sta in net
            if not sta.site.name or "synthetic" not in sta.site.name.lower()
        ]
        if stations:
            new_net = net.copy()
            new_net.stations = stations
            new_inv.networks.append(new_net)
    return new_inv


def generate_geopanda_dataframe(df_stations, event, fault_info=None, projection=None):
    """Return a GeoDataFrame of stations with distances (km) to fault or hypocenter."""
    records = []
    transformer = (
        Transformer.from_crs("epsg:4326", projection, always_xy=True)
        if projection
        else None
    )

    # Setup distance reference (fault or hypocenter)
    if projection and fault_info:
        tree = spatial.KDTree(fault_info["fault_slip_coords"] / 1e3)
    elif projection:
        logger.debug("Using hypocenter to compute distance in km")
        x1, y1 = transformer.transform(event["lon"], event["lat"])
        hypo_coords = np.array([x1, y1, -event["hypo_depth_in_km"]]) / 1e3
    else:
        tree = hypo_coords = None

    # Compute distances
    for _, row in df_stations.iterrows():
        if not projection:
            dist = -1.0
        else:
            x, y = transformer.transform(row.longitude, row.latitude)
            xyz = np.array([x, y, 0]) / 1e3
            dist = (
                tree.query(xyz)[0] if fault_info else np.linalg.norm(xyz - hypo_coords)
            )

        records.append(
            {
                "network": row.network,
                "station": row.station,
                "longitude": row.longitude,
                "latitude": row.latitude,
                "distance_km": dist,
            }
        )

    df = pd.DataFrame(records)
    df["code"] = df["network"] + "." + df["station"]
    df.sort_values("distance_km", inplace=True, ignore_index=True)

    return gpd.GeoDataFrame(
        df,
        crs="epsg:4326",
        geometry=gpd.points_from_xy(df.longitude, df.latitude),
    )


def select_closest_stations(available_stations, selected_stations, nstations):
    """Return updated DataFrames of selected and remaining stations."""
    new_stations = available_stations.head(nstations)
    available_stations = available_stations.iloc[nstations:]
    selected_stations = pd.concat([selected_stations, new_stations])

    return selected_stations.sort_index(), available_stations.sort_index()


def select_stations_maximizing_distance(
    available_stations, selected_stations, nstations
):
    """Select stations maximizing distance diversity until reaching nstations."""
    if selected_stations.empty:
        logger.debug("selected_stations is empty; selecting one station at random.")
        selected_stations = available_stations.sample(1)
        available_stations = available_stations.drop(selected_stations.index)

    while len(selected_stations) < nstations and not available_stations.empty:
        # Compute minimum distance of each available station to any selected ones
        distances = available_stations.apply(
            lambda row: min(
                haversine_distance(row.latitude, row.longitude, s.latitude, s.longitude)
                for s in selected_stations.itertuples(index=False)
            ),
            axis=1,
        )

        # Pick the farthest station and update sets
        furthest_idx = distances.idxmax()
        selected_stations = pd.concat(
            [selected_stations, available_stations.loc[[furthest_idx]]]
        )
        available_stations = available_stations.drop(furthest_idx)

    if available_stations.empty and len(selected_stations) < nstations:
        logger.debug("GeoDataFrame is empty;")
        logger.debug(f"{nstations - len(selected_stations)} stations missing.")

    return selected_stations.sort_index(), available_stations.sort_index()


def select_teleseismic_stations_aiming_for_azimuthal_coverage(
    available_stations, selected_stations_at_start, nstations_to_select
):
    """
    Select teleseismic stations aiming for even azimuthal and distance coverage.

    Parameters
    ----------
    available_stations : pd.DataFrame
        Stations with 'backazimuth' and 'distance' columns.
    selected_stations_at_start : pd.DataFrame
        Already selected stations to include.
    nstations_to_select : int
        Total number of stations to select.

    Returns
    -------
    pd.DataFrame, pd.DataFrame
        Selected stations, remaining stations.
    """
    nstations = nstations_to_select - len(selected_stations_at_start)
    if nstations <= 0:
        return selected_stations_at_start.copy(), available_stations.copy()

    df = available_stations.copy()

    # Define panels
    n_baz_panels = 8
    n_dist_panels = 4

    # Assign panels
    df["backazimuth_panel"] = (df["backazimuth"] // (360 / n_baz_panels)).astype(int)
    df["distance_panel"] = ((df["distance"] - 30) // (60 / n_dist_panels)).astype(int)

    panel_groups = df.groupby(["backazimuth_panel", "distance_panel"])
    panel_keys = list(panel_groups.groups.keys())

    selected_stations_list = []

    if len(panel_keys) >= nstations:
        chosen_panels = random.sample(panel_keys, k=nstations)
        for panel in chosen_panels:
            selected_stations_list.append(panel_groups.get_group(panel).sample(n=1))
    else:
        # Select one station per panel
        for _, group in panel_groups:
            selected_stations_list.append(group.sample(n=1))

        selected_ids = pd.concat(selected_stations_list)["code"]
        remaining_needed = nstations - len(selected_ids)

        if remaining_needed > 0:
            remaining_stations = df[~df["code"].isin(selected_ids)]
            selected_stations_list.append(
                remaining_stations.sample(n=remaining_needed, replace=False)
            )

    selected_stations_df = pd.concat(selected_stations_list)
    df_selected = pd.merge(
        selected_stations_at_start, selected_stations_df, how="outer"
    )
    df_remaining = df[~df["code"].isin(df_selected["code"])]

    return df_selected.reset_index(drop=True), df_remaining.reset_index(drop=True)


def normalize_bounds(spatial_range, r1):
    """Expand spatial bounds and normalize lat/lon within valid Earth ranges."""

    def clamp_lon(lon):
        """Clamp longitude to [-180, 180]."""
        return max(-180, min(180, lon))

    def clamp_lat(lat):
        """Clamp latitude to [-90, 90]."""
        return max(-90, min(90, lat))

    lon_min = clamp_lon(spatial_range["source_lon_range"][0] - r1)
    lon_max = clamp_lon(spatial_range["source_lon_range"][1] + r1)
    lat_min = clamp_lat(spatial_range["source_lat_range"][0] - r1)
    lat_max = clamp_lat(spatial_range["source_lat_range"][1] + r1)

    kargs = {
        "minlongitude": lon_min,
        "maxlongitude": lon_max,
        "minlatitude": lat_min,
        "maxlatitude": lat_max,
    }

    return kargs


def load_or_create_inventory(
    client,
    client_name,
    event,
    path_observations,
    spatial_range,
    t_before,
    t_after,
    channel,
):
    fn_inventory = f"{path_observations}/inv_{client_name}.xml"
    if os.path.exists(fn_inventory):
        inventory = read_inventory(fn_inventory)
    else:
        if channel != "*":
            logger.debug(f"filtering channels, channel = {channel}")
        starttime = event["onset"] - t_before
        endtime = event["onset"] + t_after
        kargs = {}
        r0, r1 = spatial_range["radius"]
        if "source_lon_range" in spatial_range.keys() and r1 < 30:
            kargs = normalize_bounds(spatial_range, r1)
        else:
            kargs["minradius"] = r0
            kargs["maxradius"] = r1
            kargs["latitude"] = event["lat"]
            kargs["longitude"] = event["lon"]
            if r1 >= 30:
                kargs["network"] = "IU,II,GE,G"
                logger.debug(
                    f"Warning: using only networks {kargs['network']} for teleseismic"
                )

        if client_name in ["NCEDC"]:
            level = "station"
            logger.debug(
                f"{client_name} won't return channel information for multiple station\
            using level = {level}"
            )
        else:
            level = "channel"
            kargs["includerestricted"] = False
        kargs["starttime"] = starttime
        kargs["endtime"] = endtime
        kargs["level"] = level
        kargs["channel"] = channel
        if "includeavailability" in getattr(client, "services", {}).get("station", {}):
            kargs["includeavailability"] = True

        logger.debug("running client.get_stations with:")
        logger.debug(kargs)
        inventory = client.get_stations(
            **kargs,
        )
        logger.debug("done running client.get_stations")

        if level == "channel":
            inventory = filter_channels_by_availability(inventory, starttime, endtime)
        inventory.write(fn_inventory, format="STATIONXML")

    inventory = inventory.select(channel=channel)
    return inventory


def compute_min_max_coords(fault_info):
    transformer = Transformer.from_crs(
        fault_info["projection"], "epsg:4326", always_xy=True
    )
    xs, ys = [], []

    for poly in fault_info["polygons"]:
        x, y = transformer.transform(*poly.exterior.xy)
        xs.extend(x)
        ys.extend(y)

    return (min(xs), max(xs)), (min(ys), max(ys))


def _p_wave_snr(stream, arrival):
    """Measure the standard-deviation ratio around a predicted P arrival."""
    noise_start, noise_end = arrival - 105, arrival - 5
    signal_start, signal_end = arrival + 5, arrival + 105
    ratios = []
    for trace in stream.select(component="Z"):
        if trace.stats.starttime > noise_start or trace.stats.endtime < signal_end:
            continue
        if np.ma.is_masked(trace.data) or not np.all(np.isfinite(trace.data)):
            continue
        upper_frequency = min(0.5, 0.45 * trace.stats.sampling_rate)
        if upper_frequency <= 0.01:
            continue
        filtered = trace.copy().detrend("linear")
        filtered.filter(
            "bandpass", freqmin=0.01, freqmax=upper_frequency, zerophase=True
        )
        noise = filtered.slice(noise_start, noise_end).data.std()
        signal = filtered.slice(signal_start, signal_end).data.std()
        if np.isfinite(noise) and np.isfinite(signal) and noise > 0:
            ratios.append(signal / noise)
    return max(ratios, default=None)


def select_stations(
    config_file,
    number_stations,
    closest_stations,
    distance_range,
    channel,
    store_format,
    azimuthal,
    station_kind,
    *,
    min_p_snr=None,
):
    cfg = ConfigLoader(config_file, CONFIG_SCHEMA)

    client_name = cfg["general"]["client"]
    path_observations = cfg["general"]["path_observations"]
    waveform_kind = categorize_waveform_kind_by_scale(cfg)
    config_scale = determine_config_scale(cfg)

    if station_kind == "auto":
        if config_scale["regional"] and config_scale["global"]:
            raise ValueError(
                "there are plots with and without instaseis.",
                "cannot determine station_kind with station_kind == 'auto'",
            )
        else:
            is_teleseismic = config_scale["global"]
    else:
        is_teleseismic = station_kind == "global"
    logger.debug(f"station_kind: {station_kind}, is_teleseismic {is_teleseismic}")

    if min_p_snr is not None:
        if not is_teleseismic or not np.isfinite(min_p_snr) or min_p_snr <= 0:
            raise ValueError(
                "min_p_snr must be positive and used with teleseismic selection"
            )
        from obspy.taup import TauPyModel

        travel_time_model = TauPyModel(model="ak135")

    key = "global" if is_teleseismic else "regional"

    assert (
        len(waveform_kind[key]) == 1
    ), f"several waveform kind requested, {waveform_kind[key]}"
    kind_vd = waveform_kind[key][0]

    station_file = cfg["general"]["station_file"]

    processed_data = {}
    """
    if config.has_section("PROCESSED_WAVEFORMS"):
        processed_data["directory"] = config.get("PROCESSED_WAVEFORMS", "directory")
        processed_data["wf_kind"] = config.get("PROCESSED_WAVEFORMS", "wf_kind")
        processed_data["wf_factor"] = config.getfloat(
            "PROCESSED_WAVEFORMS", "wf_factor", fallback=1.0
        )
        processed_data["station_files"] = get_station_files_dict(
            processed_data["directory"]
        )
    """

    spatial_range = {}

    faultfname = cfg["general"]["fault_file"]
    if faultfname:
        polygons = compute_shapely_polygon(faultfname)
        fault_slip_coords = get_fault_slip_coords(faultfname)
        projection = cfg["general"]["projection"]
        fault_info = {}
        fault_info["projection"] = projection
        fault_info["fault_slip_coords"] = fault_slip_coords
        fault_info["polygons"] = polygons
        lon_range, lat_range = compute_min_max_coords(fault_info)
        spatial_range["source_lon_range"] = lon_range
        spatial_range["source_lat_range"] = lat_range

    else:
        fault_info = None

    if not is_teleseismic:
        durations = extract_regional_durations(cfg)
        signal_length = max(durations)
        spatial_range["radius"] = [0.0, 2.5]
    else:
        try:
            import instaseis

            dbs = extract_instaseis_db(cfg)
            signal_length = 0
            for db_name in dbs:
                db = instaseis.open_db(db_name)
                signal_length = max(signal_length, db.info.length)
        except (ImportError, ModuleNotFoundError) as e:
            logger.debug(f"instaseis not available: {e}")
            signal_length = 3600.0
        except (OSError, IOError, ValueError) as e:
            logger.debug(f"Could not open Instaseis DB: {e}")
            signal_length = 3600.0

        spatial_range["radius"] = [30.0, 90.0]

    extra_time = max(100.0, 0.1 * signal_length)
    t_before = extra_time
    t_after = signal_length + extra_time

    if distance_range:
        spatial_range["radius"] = distance_range

    client = initialize_client(client_name)

    # Define the event parameters
    event = deepcopy(cfg["general"]["hypocenter"])
    event["onset"] = UTCDateTime(event["onset"])

    starttime = event["onset"] - t_before
    endtime = event["onset"] + t_after

    os.makedirs(path_observations, exist_ok=True)

    if station_file:
        station_df = pd.read_csv(station_file)
        station_df.rename(columns={"lon": "longitude", "lat": "latitude"}, inplace=True)
    else:
        inventory = load_or_create_inventory(
            client,
            client_name,
            event,
            path_observations,
            spatial_range,
            t_before,
            t_after,
            channel,
        )
        inventory = remove_synthetics_from_inventory(inventory)
        filtered_networks = [net for net in inventory.networks if net.code != "AM"]
        new_inventory = Inventory(networks=filtered_networks, source=inventory.source)
        all_stations = new_inventory.get_contents()["stations"]
        if len(all_stations) > (number_stations):
            logger.debug("remove AM network")
            inventory = new_inventory
        else:
            logger.debug(
                "did not remove AM network, else too no enough stations remaining"
            )

        station_df = generate_station_df(inventory)

    projection = cfg["general"]["projection"]
    if is_teleseismic:
        azimuthal = True
        projection = None

    available_stations = generate_geopanda_dataframe(
        station_df, event, fault_info, projection
    )
    logger.debug("available_stations:")
    logger.debug(available_stations)

    if projection:
        # 60 closest stations are written for seissol output
        s_closest_stations = available_stations.head(60)
        transformer = Transformer.from_crs("epsg:4326", projection, always_xy=True)
        x1, y1 = transformer.transform(
            s_closest_stations["longitude"], s_closest_stations["latitude"]
        )
        n_seissol_station = len(s_closest_stations)
        nstations_in_file = [n_seissol_station]
        if n_seissol_station > 5:
            nstations_in_file.append(5)

        for k in nstations_in_file:
            fname = f"tmp/seissol_station_{k}.txt"
            os.makedirs("tmp", exist_ok=True)
            with open(fname, "w") as fid:
                for i in range(k):
                    fid.write(f"{x1[i]} {y1[i]} 0\n")
            logger.debug(f"done writing {fname}")

        available_stations = available_stations[
            available_stations["distance_km"] >= 0
        ].reset_index(drop=True)

    if azimuthal:
        available_stations = add_distance_backazimuth_to_df(available_stations, event)
        available_stations = available_stations.drop(columns=["geometry"])

    # + 10 because we expect some station with no data
    if len(available_stations) > (number_stations + 10) and not is_teleseismic:
        dmax = available_stations.iloc[number_stations + 10]["distance_km"]
        # Create a boolean mask and filter by distance
        mask = (available_stations["distance_km"] >= 0) & (
            available_stations["distance_km"] <= dmax
        )
        other_available_stations = available_stations[~mask]
        available_stations = available_stations[mask]
        logger.debug(
            f"available ({number_stations + 10} closest, that is up to {dmax} km):"
        )
    else:
        other_available_stations = gpd.GeoDataFrame()
        logger.debug("available (no restrictions):")

    logger.debug(available_stations)
    selected_stations = pd.DataFrame(columns=available_stations.columns)
    station_failures = {}
    closest_stations = min(closest_stations, number_stations)

    checked_stations = set()
    retrieved_count = 0
    phase = "selecting candidates"
    with retrieval_progress(
        lambda: (
            f"{station_kind.capitalize()} selection: "
            f"{retrieved_count}/{number_stations} stations retrieved, "
            f"{len(checked_stations)} candidates checked. Currently {phase}"
        )
    ):
        while len(selected_stations) < number_stations:
            phase = "selecting candidates"
            remaining_needed = number_stations - len(selected_stations)
            if (
                not other_available_stations.empty
                and len(available_stations) < remaining_needed
            ):
                available_stations = gpd.GeoDataFrame(
                    pd.concat(
                        [available_stations, other_available_stations],
                        ignore_index=True,
                    )
                )
                other_available_stations = gpd.GeoDataFrame()

            if available_stations.empty:
                break

            previous_selected = selected_stations.copy()
            remaining_candidates = len(available_stations)
            batch_target = min(
                number_stations, len(selected_stations) + remaining_candidates
            )

            # 1 Select new candidate stations
            if len(selected_stations) < closest_stations:
                logger.debug("selecting nearest stations")
                selected_stations, available_stations = select_closest_stations(
                    available_stations,
                    selected_stations,
                    closest_stations - len(selected_stations),
                )

            elif azimuthal:
                logger.debug(
                    "selecting stations aiming for azimuthal and distance coverage"
                )
                (
                    selected_stations,
                    available_stations,
                ) = select_teleseismic_stations_aiming_for_azimuthal_coverage(
                    available_stations, selected_stations, batch_target
                )
            else:
                logger.debug("selecting stations maximizing distance")
                (
                    selected_stations,
                    available_stations,
                ) = select_stations_maximizing_distance(
                    available_stations, selected_stations, batch_target
                )

            if len(available_stations) >= remaining_candidates:
                raise RuntimeError("Station selection did not consume any candidates.")

            # 2 Determine newly added stations
            new_rows = selected_stations[
                ~selected_stations["code"].isin(previous_selected["code"])
            ]
            logger.debug("Added stations:\n%s", new_rows)

            # 3 Retrieve data
            net_sta_dict = compute_dict_network_station(new_rows)
            network_station = [
                f"{net}.{sta}" for net, stas in net_sta_dict.items() for sta in stas
            ]

            phase = f"fetching response metadata for {len(network_station)} candidates"
            responses = Inventory()
            for network, stations in net_sta_dict.items():
                responses.extend(
                    get_station_data(
                        client,
                        network,
                        stations,
                        channel,
                        "response",
                        starttime,
                        endtime,
                        path_observations,
                        fallback_to_individual=True,
                    )
                )

            phase = f"retrieving waveforms for {len(network_station)} candidates"
            retrieved_waveforms = retrieve_waveforms(
                network_station,
                client_name,
                kind_vd,
                path_observations,
                starttime,
                endtime,
                processed_data=processed_data,
                output_format=store_format,
                parallel=True,
                channel=channel,
                is_regional=not is_teleseismic,
                client=client,
                response_inventory=responses,
                bulk=True,
                station_failures=station_failures,
                show_progress=False,
            )

            if min_p_snr is not None:
                phase = "checking P-wave signal-to-noise ratios"
                for row in new_rows.itertuples(index=False):
                    stream = retrieved_waveforms.get(row.code)
                    if stream is None:
                        continue
                    arrivals = travel_time_model.get_travel_times(
                        source_depth_in_km=event["depth_in_km"],
                        distance_in_degree=row.distance,
                        phase_list=["P", "p"],
                    )
                    if not arrivals:
                        station_failures[row.code] = "no predicted P arrival"
                    else:
                        snr = _p_wave_snr(stream, event["onset"] + arrivals[0].time)
                        if snr is None:
                            station_failures[row.code] = "P-wave SNR unavailable"
                        elif snr < min_p_snr:
                            station_failures[
                                row.code
                            ] = f"P-wave SNR {snr:.2f} below {min_p_snr:g}"
                        else:
                            continue
                    del retrieved_waveforms[row.code]

            retrieved_codes = list(retrieved_waveforms.keys())
            retrieved_rows = selected_stations[
                selected_stations["code"].isin(retrieved_codes)
            ]

            # 4 Keep only retrieved rows
            selected_stations = pd.concat(
                [previous_selected, retrieved_rows], ignore_index=True
            )
            checked_stations.update(network_station)
            retrieved_count = len(selected_stations)
            logger.debug("Current selected stations:\n%s", selected_stations)

        # Waveform cache hits bypass metadata retrieval. Ensure responses are
        # cached for every selected station before updating the configuration.
        phase = "checking response metadata for selected stations"
        for network, stations in compute_dict_network_station(
            selected_stations
        ).items():
            inventory = get_station_data(
                client,
                network,
                stations,
                "*",
                "response",
                starttime,
                endtime,
                path_observations,
                fallback_to_individual=True,
            )
            cached_codes = {
                f"{net.code}.{sta.code}" for net in inventory for sta in net
            }
            missing = sorted({f"{network}.{sta}" for sta in stations} - cached_codes)
            if missing:
                raise RuntimeError(
                    "Could not cache response metadata for selected stations: "
                    + ", ".join(missing)
                )

    if not selected_stations.empty:
        generate_station_map(selected_stations, cfg, is_teleseismic)

    dict_teleseismic = {
        syn["name"]: (syn["type"] == "instaseis") for syn in cfg["synthetics"]
    }
    need_update = False
    for i_plot, wf_plot in enumerate(cfg["waveform_plots"]):
        if not wf_plot.get("enabled", True):
            continue
        global_sta = any(dict_teleseismic[name] for name in wf_plot["synthetics"])
        if is_teleseismic == global_sta:
            if len(wf_plot["stations"]) == 0:
                wf_plot["stations"] = list(selected_stations["code"])
                logger.debug(
                    f"updating stations in waveform_plots{i_plot} ({wf_plot['type']})"
                )
                need_update = True
            else:
                logger.debug(
                    (
                        f"not updating stations in waveform_plots{i_plot}, because ",
                        f"the station field is already filled: ({wf_plot['stations']})",
                    )
                )
                logger.debug("please manually add:")
                station_codes = ", ".join(selected_stations["code"])
                logger.debug(f"stations = [{station_codes}]")

    if need_update:
        yaml_dump(cfg.config, config_file)

    print_station_summary(
        selected_stations["code"],
        station_failures,
        heading=f"{station_kind.capitalize()} station selection",
    )


def main(args):
    select_stations(
        args.config_file,
        args.number_stations,
        args.closest_stations,
        args.distance_range,
        args.channel,
        args.store_format,
        args.azimuthal,
        args.station_kind,
        min_p_snr=args.min_p_snr,
    )
