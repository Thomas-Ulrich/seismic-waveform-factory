import glob
import gzip
import logging
import os
from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import contextmanager, nullcontext
from fnmatch import fnmatchcase
from functools import partial
from threading import BoundedSemaphore, Event, Lock, Thread
from time import monotonic

import numpy as np
from lxml.etree import XMLSyntaxError
from obspy import Stream, UTCDateTime, read, read_inventory
from obspy.clients.fdsn import Client, RoutingClient
from obspy.clients.fdsn.header import FDSNException, FDSNNoDataException
from obspy.core.inventory import Inventory
from obspy.core.util.obspy_types import ObsPyException
from requests.exceptions import ConnectionError


logger = logging.getLogger(__name__)


NOA_FDSN_URL = "https://eida.gein.noa.gr"
KOERI_FDSN_URL = "https://eida.koeri.boun.edu.tr"
GEONET_FDSN_URL = "https://service.geonet.org.nz"
GEONET_NRT_URL = "https://service-nrt.geonet.org.nz"
INGV_FDSN_URL = "https://webservices.ingv.it"
SCEDC_FDSN_URL = "https://service.scedc.caltech.edu"
CNSN_FDSN_URL = "https://earthquakescanada.nrcan.gc.ca"
EPOS_FRANCE_FDSN_URL = "https://seisdata.epos-france.fr"


class AutoFDSNClient:
    """Route network-specific requests to their regional FDSN archives."""

    regional_networks = {
        "NCEDC": ("BK", "NC"),
        NOA_FDSN_URL: ("HA", "HC", "HI", "HL", "HP", "HT"),
        KOERI_FDSN_URL: ("KO",),
        GEONET_FDSN_URL: ("NZ",),
        INGV_FDSN_URL: ("IV",),
        SCEDC_FDSN_URL: ("CI",),
        CNSN_FDSN_URL: ("CN",),
        EPOS_FRANCE_FDSN_URL: ("FR", "RA", "GL", "MQ", "PF", "QM", "WI"),
        "https://geofon.gfz.de": ("CX", "GE"),
    }

    def __init__(self):
        self._clients = {}
        self._client_locks = {
            provider: Lock()
            for provider in (*self.regional_networks, "EARTHSCOPE", GEONET_NRT_URL)
        }
        self._scedc_downloads = BoundedSemaphore(3)

    def _client(self, provider):
        with self._client_locks[provider]:
            if provider not in self._clients:
                self._clients[provider] = initialize_client(provider, timeout=20)
            return self._clients[provider]

    def _provider(self, network):
        for provider, networks in self.regional_networks.items():
            if network in networks:
                return provider
        return "EARTHSCOPE"

    def get_stations(self, *, network="*", **kwargs):
        selectors = network.split(",")
        regional = {
            provider: [
                code
                for code in networks
                if any(fnmatchcase(code, selector) for selector in selectors)
            ]
            for provider, networks in self.regional_networks.items()
        }
        routed_codes = {code for networks in regional.values() for code in networks}
        earthscope = [
            selector for selector in selectors if selector not in routed_codes
        ]
        requests_by_provider = {
            provider: networks
            for provider, networks in {"EARTHSCOPE": earthscope, **regional}.items()
            if networks
        }
        results = {}
        errors = []
        with ThreadPoolExecutor(max_workers=len(requests_by_provider)) as executor:
            queries = {
                provider: executor.submit(
                    self._get_stations_at, provider, networks, kwargs
                )
                for provider, networks in requests_by_provider.items()
            }
            for provider, query in queries.items():
                try:
                    results[provider] = query.result()
                except FDSNNoDataException:
                    continue
                except (FDSNException, ConnectionError) as error:
                    logger.warning(
                        "Station query at %s failed: %s", provider, type(error).__name__
                    )
                    errors.append(error)

        inventory = Inventory()
        archived_codes = {
            net.code
            for provider, result in results.items()
            if provider != "EARTHSCOPE"
            for net in result
        }
        for provider, result in results.items():
            if provider == "EARTHSCOPE":
                result.networks = [
                    net for net in result if net.code not in archived_codes
                ]
            inventory.extend(result)

        if inventory.networks:
            return inventory
        if not earthscope:
            return self._get_stations_at("EARTHSCOPE", selectors, kwargs)
        if errors:
            raise errors[0]
        raise FDSNNoDataException(f"No station metadata for {network}")

    def _get_stations_at(self, provider, networks, kwargs):
        client = self._client(provider)
        params = kwargs.copy()
        capabilities = client.services.get("station", {})
        # Some servers advertise includeavailability but reject it.
        if (
            provider not in (NOA_FDSN_URL, KOERI_FDSN_URL, INGV_FDSN_URL, CNSN_FDSN_URL)
            and "includeavailability" in capabilities
        ):
            params.setdefault("includeavailability", True)
        else:
            params.pop("includeavailability", None)
        if "includerestricted" not in capabilities:
            params.pop("includerestricted", None)
        return client.get_stations(network=",".join(networks), **params)

    def _waveform_provider(self, network, starttime):
        provider = self._provider(network)
        if (
            provider == GEONET_FDSN_URL
            and UTCDateTime(starttime) >= UTCDateTime() - 7 * 86400
        ):
            return GEONET_NRT_URL
        return provider

    def get_waveforms(self, *, network, **kwargs):
        provider = self._waveform_provider(network, kwargs.get("starttime"))
        if (
            provider in (GEONET_FDSN_URL, GEONET_NRT_URL)
            and kwargs.get("location") == "00,"
        ):
            kwargs["location"] = "*"
        try:
            with self._download_limit(provider):
                return self._client(provider).get_waveforms(network=network, **kwargs)
        except (FDSNException, ConnectionError):
            if provider == "EARTHSCOPE":
                raise
            return self._client("EARTHSCOPE").get_waveforms(network=network, **kwargs)

    def _download_limit(self, provider):
        return self._scedc_downloads if provider == SCEDC_FDSN_URL else nullcontext()

    def get_waveforms_bulk(self, requests):
        by_provider = {}
        for net, sta, location, channel, start, end in requests:
            provider = self._waveform_provider(net, start)
            if provider in (GEONET_FDSN_URL, GEONET_NRT_URL) and location == "00,--":
                location = "*"
            # SCEDC accepts the location codes individually in POST lines.
            locations = (
                location.split(",") if provider == SCEDC_FDSN_URL else [location]
            )
            by_provider.setdefault(provider, []).extend(
                (net, sta, loc, channel, start, end) for loc in locations
            )

        stream = Stream()
        for provider, batch in by_provider.items():
            try:
                with self._download_limit(provider):
                    stream += self._client(provider).get_waveforms_bulk(batch)
            except (FDSNException, ConnectionError) as error:
                if provider == "EARTHSCOPE":
                    if isinstance(error, FDSNNoDataException):
                        continue
                    raise
                try:
                    stream += self._client("EARTHSCOPE").get_waveforms_bulk(batch)
                except FDSNNoDataException:
                    if not isinstance(error, FDSNNoDataException):
                        raise error
        return stream


def initialize_client(client_name, *, timeout=120):
    exceptions_to_catch = (UnicodeDecodeError,)
    max_retries = 5

    assert isinstance(client_name, str)
    if client_name.lower() == "auto":
        return AutoFDSNClient()

    for retry_count in range(max_retries):
        try:
            if client_name in ["eida-routing", "iris-federator"]:
                return RoutingClient(client_name)
            else:
                return Client(client_name, timeout=timeout)
        except exceptions_to_catch as e:
            logger.debug(f"Error initializing client: {e.__class__.__name__}")
            if retry_count == max_retries - 1:
                raise Exception(
                    f"Max retry count reached while initializing client: {e}"
                )


def load_cached_station_data(network, stations, level, path_observations):
    inv = Inventory()
    stations_not_cached = []
    for station in stations:
        cache_file = os.path.join(path_observations, f"{network}_{station}_{level}.xml")
        if os.path.exists(cache_file):
            logger.debug(f"Loading cached data for {network}.{station}")
            station_inv = read_inventory(cache_file)
            inv.extend(station_inv)
        else:
            logger.debug(f"No cached data found for {network}.{station}")
            stations_not_cached.append(station)
    return inv, stations_not_cached


def save_station_data(inventory, level, path_observations):
    # Save inventory station-wise regardless of retrieval method
    for net in inventory:
        for sta in net:
            station_inv = Inventory(networks=[net.copy()])
            station_inv[0].stations = [sta]
            station_cache_file = os.path.join(
                path_observations, f"{net.code}_{sta.code}_{level}.xml"
            )
            station_inv.write(station_cache_file, format="STATIONXML")
            logger.debug(f"Saved station data {net.code}.{sta.code}")


def filter_channels_by_availability(inventory, starttime, endtime):
    """Filter out channels that don't have data availability in the specified time
    window.

    Parameters:
    -----------
    inventory: obspy.core.inventory.Inventory
        The station inventory to filter
    starttime: str or UTCDateTime
        Start time of the period of interest
    endtime: str or UTCDateTime
        End time of the period of interest

    Returns:
    --------
    obspy.core.inventory.Inventory
        Filtered inventory with only channels that have data in the specified period
    """
    # Convert times to UTCDateTime if they're strings
    if isinstance(starttime, str):
        starttime = UTCDateTime(starttime)
    if isinstance(endtime, str):
        endtime = UTCDateTime(endtime)

    # Create a new inventory
    filtered_networks = []
    code_station_removed = []

    for network in inventory:
        filtered_stations = []

        for station in network:
            filtered_channels = []
            if len(station) == 0:
                logger.debug(
                    f"no channel information for {network.code}.{station.code}"
                )
                filtered_stations.append(station)
                continue

            for channel in station:
                # Check if channel has data availability information
                if channel.data_availability:
                    # Check if the requested time window is included
                    # in channel availability
                    chan_start = channel.data_availability.start
                    chan_end = channel.data_availability.end

                    if chan_start <= starttime and chan_end >= endtime:
                        filtered_channels.append(channel)
                else:
                    # keep all channel with no data availability information
                    filtered_channels.append(channel)

            # Only keep station if it has any channels left
            if filtered_channels:
                station.channels = filtered_channels
                filtered_stations.append(station)
            else:
                code_station_removed.append(f"{network.code}.{station.code}")

        # Only keep network if it has any stations left
        if filtered_stations:
            network.stations = filtered_stations
            filtered_networks.append(network)

    # Create new inventory with filtered networks
    filtered_inventory = inventory.copy()
    filtered_inventory.networks = filtered_networks

    if code_station_removed:
        logger.debug(
            f"removed {len(code_station_removed)} stations based on data availability"
        )
        logger.debug(code_station_removed)
    else:
        station_count_ini = sum(len(network.stations) for network in inventory)
        if station_count_ini > 1:
            logger.debug("no station removed based on data availability")

    return filtered_inventory


def get_station_data(
    client_or_clientname,
    network,
    stations,
    channel,
    level,
    t1,
    t2,
    path_observations,
    network_wise=True,
    *,
    fallback_to_individual=False,
):
    exceptions_to_catch = (
        FDSNException,
        XMLSyntaxError,
        gzip.BadGzipFile,
        ConnectionError,
    )
    os.makedirs(path_observations, exist_ok=True)
    inv, stations_not_cached = load_cached_station_data(
        network, stations, level, path_observations
    )
    if not stations_not_cached:
        return inv

    # Initialize client
    if isinstance(client_or_clientname, str):
        client_or_clientname = initialize_client(client_or_clientname)

    batch_with_fallback = (
        network_wise and fallback_to_individual and len(stations_not_cached) > 1
    )
    if network_wise:
        station_param = [",".join(stations_not_cached)]
    else:
        station_param = stations_not_cached

    for station in station_param:
        retry_message = f"network {network} at station(s) {station}"
        max_retries = 1 if batch_with_fallback else 5
        for retry_count in range(max_retries):
            kargs = {}
            station_service = getattr(client_or_clientname, "services", {}).get(
                "station", {}
            )
            if "includeavailability" in station_service:
                kargs["includeavailability"] = True
            try:
                if retry_count == 0:
                    logger.debug(f"Getting {level}s for {retry_message}...")

                inventory = client_or_clientname.get_stations(
                    network=network,
                    station=station,
                    channel=channel,
                    level=level,
                    starttime=t1,
                    endtime=t2,
                    **kargs,
                )

                inv.extend(inventory)
                save_station_data(inventory, level, path_observations)
                break
            except FDSNNoDataException:
                logger.debug(f"No {level} metadata for {retry_message}")
                break
            except exceptions_to_catch as e:
                if retry_count == max_retries - 1:
                    logger.debug(
                        f"Max retry count reached for {retry_message}. Skipping."
                    )
                    logger.debug(f"Failed getting {level} for {retry_message}")
                    logger.debug(f"Error: {e.__class__.__name__}")
                else:
                    logger.debug(
                        f"Error occurred in get_station for {retry_message}:"
                        f" {e.__class__.__name__}"
                    )
                continue
    if batch_with_fallback:
        returned = {sta.code for net in inv if net.code == network for sta in net}
        missing = [
            station for station in stations_not_cached if station not in returned
        ]
        if missing:
            inv.extend(
                get_station_data(
                    client_or_clientname,
                    network,
                    missing,
                    channel,
                    level,
                    t1,
                    t2,
                    path_observations,
                    network_wise=False,
                )
            )
    inv = filter_channels_by_availability(inv, t1, t2)
    return inv


def get_waveforms(client, network, station, selected_band, t1, t2, *, failures=None):
    code = f"{network}.{station}"
    try:
        return client.get_waveforms(
            network=network,
            station=station,
            location="00,",
            channel=selected_band,
            starttime=t1,
            endtime=t2,
        )
    except FDSNNoDataException:
        return False
    except (FDSNException, XMLSyntaxError, gzip.BadGzipFile, ConnectionError) as error:
        if failures is not None:
            failures[code] = f"waveform request failed ({type(error).__name__})"
        logger.debug("Waveform request failed for %s", code, exc_info=True)
        return False


def get_pre_filt(is_regional, fs):
    nyq = fs / 2
    f1 = 0.001 if is_regional else 0.00033
    f2 = 0.005 if is_regional else 0.001
    f3 = min(15, nyq * 0.8)  # passband end
    f4 = min(30, nyq * 0.95)  # high cut
    return [f1, f2, f3, f4]


def select_band_with_data(
    stream, channels, is_regional, priorities=["B", "H", "E", "M"]
):
    """Select a band based on priority, considering only channels with actual data.

    :param stream: ObsPy Stream object containing retrieved waveform data.
    :param channels: List of channel codes from the inventory.
    :return: The selected band, or None if no suitable band has data.
    """
    instrument_codes = ["N", "H"] if is_regional else ["H"]

    for sub_band in instrument_codes:
        for band in priorities:
            full_band = band + sub_band
            if any(channel.startswith(full_band) for channel in channels):
                # Check if the stream contains data for this band
                if stream.select(channel=f"{full_band}*"):
                    return full_band
    return None


def find_saturated_channels(
    stream, min_run=3, min_samples=5, min_excursion_fraction=0.1
):
    """Flag repeated flat extrema in raw counts (a conservative clipping heuristic).

    Require at least min_samples samples at an extreme, including a consecutive
    run of at least min_run samples. Gaps do not join runs. Constant traces and
    extrema near the median are left to separate flatline/data-quality checks.
    min_excursion_fraction is relative to the trace's peak-to-peak range.
    """
    if min_run < 2 or min_samples < min_run:
        raise ValueError("Require min_samples >= min_run >= 2")
    if not 0 < min_excursion_fraction <= 0.5:
        raise ValueError("Require 0 < min_excursion_fraction <= 0.5")
    saturated = set()
    for trace in stream.copy().split():
        data = np.asarray(trace.data, dtype=float)
        finite = data[np.isfinite(data)]
        if finite.size < min_samples or np.ptp(finite) == 0:
            continue
        median = np.median(finite)
        for extreme in (finite.min(), finite.max()):
            if abs(extreme - median) < min_excursion_fraction * np.ptp(finite):
                continue
            at_extreme = data == extreme
            if np.count_nonzero(at_extreme) < min_samples:
                continue
            edges = np.flatnonzero(np.diff(np.r_[False, at_extreme, False]))
            if np.any(edges[1::2] - edges[::2] >= min_run):
                saturated.add(trace.id)
                break
    return sorted(saturated)


def _cached_mseed_files(code, kind_vd, starttime, path_observations):
    pattern = f"{code}_*_{kind_vd}_{starttime.date}.mseed"
    return sorted(glob.glob(os.path.join(path_observations, pattern)))


def _download_waveform_batches(client, codes, channel, starttime, endtime):
    waveforms = {}
    batch_size = 10
    for offset in range(0, len(codes), batch_size):
        batch = codes[offset : offset + batch_size]
        requests = [
            (*code.split("."), "00,--", channel, starttime, endtime) for code in batch
        ]
        try:
            stream = client.get_waveforms_bulk(requests)
        except FDSNNoDataException:
            stream = Stream()
        except (
            FDSNException,
            XMLSyntaxError,
            gzip.BadGzipFile,
            ConnectionError,
            NotImplementedError,
        ) as error:
            logger.debug(
                f"Bulk waveform request failed ({type(error).__name__}); "
                "trying stations individually."
            )
            continue

        # A completed batch can omit stations for which there are no waveforms.
        batch_waveforms = {code: Stream() for code in batch}
        for trace in stream:
            code = f"{trace.stats.network}.{trace.stats.station}"
            if code in batch_waveforms:
                batch_waveforms[code].append(trace)
        waveforms.update(batch_waveforms)
    return waveforms


def _retrieve_waveforms(
    network_station,
    client_name,
    kind_vd,
    path_observations,
    t1,
    t2,
    output_format,
    selected_channels,
    is_regional,
    *,
    client=None,
    response_inventory=None,
    raw_waveforms=None,
    failures=None,
):
    if failures is None:
        failures = {}
    level = "response"

    os.makedirs(path_observations, exist_ok=True)
    retrieved_waveforms = {}
    for network, stations in network_station.items():
        sac_file_needed = False
        if output_format == "sac":
            sac_file_needed = True
            for station in stations.copy():
                # Get SAC data files
                pattern = f"{network}.{station}.*.sac"
                search_path = os.path.join(path_observations, pattern)
                matching_files = glob.glob(search_path)

                # Get PZ files
                pattern = f"SAC_PZs_{network}_{station}_*"
                search_path = os.path.join(path_observations, pattern)
                matching_pz_files = glob.glob(search_path)

                if matching_files and matching_pz_files:
                    sac_file_needed = False

        for station in stations.copy():
            matching_files = _cached_mseed_files(
                f"{network}.{station}", kind_vd, t1, path_observations
            )
            if matching_files:
                fullfname = matching_files[0]
                if not sac_file_needed:
                    logger.debug(f"reading the data from {fullfname}")
                    code = f"{network}.{station}"
                    retrieved_waveforms[code] = read(fullfname)
                    stations.remove(station)
                else:
                    logger.debug(
                        f"{fullfname} found, but we will redownload the data because "
                        "the sac file is needed (and we need raw data, not instrumented"
                        "  corrected)"
                    )

        if not stations:
            continue
        if client is None:
            client = initialize_client(client_name)

        if response_inventory is None:
            inventory = get_station_data(
                client,
                network,
                stations,
                selected_channels,
                level,
                t1,
                t2,
                path_observations,
                network_wise=False,
            )
        else:
            inventory = Inventory()
            for station in stations:
                inventory.extend(
                    response_inventory.select(network=network, station=station)
                )
        response_codes = {sta.code for net in inventory for sta in net}
        for station in stations:
            if station not in response_codes:
                failures[f"{network}.{station}"] = "no usable response metadata"

        for station in [sta for net in inventory for sta in net]:
            code = f"{network}.{station.code}"
            logger.debug(f"requesting waveform data for {network}.{station.code}")
            channels = [channel.code for channel in station]
            logger.debug("Available channels for %s: %s", code, channels)
            kargs = {
                "client": client,
                "network": network,
                "station": station.code,
                "selected_band": selected_channels,
                "t1": t1,
                "t2": t2,
            }
            logger.debug(kargs)
            # Get waveforms for all channels
            st_obs0 = None if raw_waveforms is None else raw_waveforms.get(code)
            if st_obs0 is None:
                st_obs0 = get_waveforms(**kargs, failures=failures)
            if not st_obs0:
                failures.setdefault(code, "no waveform data in the requested window")
                continue

            # Dynamically select a band with actual data
            selected_band = select_band_with_data(st_obs0, channels, is_regional)
            if not selected_band:
                failures[code] = "no supported channel band with waveform data"
                continue

            # Filter the stream for the selected band
            st_obs0 = st_obs0.select(channel=f"{selected_band}*")
            saturated = find_saturated_channels(st_obs0)
            if saturated:
                failures[code] = f"suspected saturation in {', '.join(saturated)}"
                continue
            if output_format == "sac":
                # Save as SAC without response removal
                write_sac_files(st_obs0, inventory, path_observations)

            # define a filter band to prevent amplifying noise during the deconvolution
            # pre_filt = [0.00033, 0.001, 1.0, 3.0]
            # Process and save as MSEED with response removal
            output_dic = {
                "acceleration": "ACC",
                "velocity": "VEL",
                "displacement": "DISP",
            }
            pre_filt = get_pre_filt(is_regional, fs=st_obs0[0].stats.sampling_rate)

            def get_water_level(output, instrument_code):
                """
                adapt water_level to instrument measured quantity
                (see warning in)
                https://docs.obspy.org/master/packages/autogen/
                obspy.core.trace.Trace.remove_response.html
                """
                if output == "ACC" and instrument_code == "H":
                    return None
                else:
                    return 60.0

            water_level = get_water_level(
                output_dic[kind_vd], st_obs0[0].stats.channel[1]
            )

            try:
                st_obs0.remove_response(
                    output=output_dic[kind_vd],
                    pre_filt=pre_filt,
                    water_level=water_level,
                    zero_mean=True,
                    taper=True,
                    taper_fraction=0.05,
                    inventory=inventory,
                )
            except (ObsPyException, ValueError) as error:
                failures[code] = f"response removal failed: {error}"
                continue
            try:
                st_obs0.rotate(method="->ZNE", inventory=inventory)
            except ValueError as error:
                failures[code] = f"rotation failed: {error}"
                continue

            write_mseed_files(
                st_obs0, code, selected_band, kind_vd, t1, path_observations
            )

            retrieved_waveforms[code] = st_obs0
    return retrieved_waveforms


def write_mseed_files(st_obs0, code, selected_band, kind_vd, t1, path_observations):
    """Write seismic data in MSEED format.

    Parameters:
    -----------
    st_obs0 : obspy.Stream
        Stream object containing the seismic data
    code : str
        Station code
    selected_band : str
        Selected frequency band
    kind_vd : str
        Kind of data (velocity, displacement, etc.)
    t1 : datetime
        Start time
    path_observations : str
        Path where the MSEED files will be saved
    """
    fname = f"{code}_{selected_band}_{kind_vd}_{t1.date}.mseed"
    fullfname = os.path.join(path_observations, fname)
    # The input encoding may no longer match the response-corrected data.
    for trace in st_obs0:
        if "mseed" in trace.stats:
            trace.stats.mseed.pop("encoding", None)
    st_obs0.write(fullfname, format="MSEED")
    logger.debug(f"done writing {fullfname}")


def write_sac_files(st_obs0, inventory, path_observations):
    """Write seismic data in SAC format and corresponding SAC pole-zero files.

    Parameters:
    -----------
    st_obs0 : obspy.Stream
        Stream object containing the seismic data
    inventory : obspy.Inventory
        Station inventory containing metadata
    path_observations : str
        Path where the SAC files will be saved
    """
    for tr in st_obs0:
        # Get station coordinates from inventory
        inv_channel = inventory.select(
            network=tr.stats.network,
            station=tr.stats.station,
            channel=tr.stats.channel,
            location=tr.stats.location,
        )

        # Get coordinates from the first (and usually only) selected station
        if inv_channel[0].stations:
            station = inv_channel[0].stations[0]
            channel = inv_channel[0][0][0]

            # Initialize SAC dictionary if it doesn't exist
            if not hasattr(tr.stats, "sac"):
                tr.stats.sac = {}

            # Set station coordinates in SAC header
            tr.stats.sac.stla = station.latitude
            tr.stats.sac.stlo = station.longitude
            tr.stats.sac.stel = station.elevation

            # Set component orientation based on channel code
            comp = tr.stats.channel[-1].upper()
            if comp in ["1", "2"]:
                if hasattr(channel, "azimuth") and hasattr(channel, "dip"):
                    tr.stats.sac.cmpaz = channel.azimuth  # Azimuth from north (degrees)
                    tr.stats.sac.cmpinc = (
                        90 + channel.dip
                    )  # Convert dip to incidence angle
                else:
                    raise ValueError(
                        f"channel.azimuth abd channel.dip unknown for {tr.id}"
                    )

        # Write SAC waveform file
        fname = f"{tr.stats.network}.{tr.stats.station}.{tr.stats.channel}.sac"
        fullfname = os.path.join(path_observations, fname)
        tr.write(fullfname, format="SAC")

        # Write SAC pole-zero file
        location_padded = tr.stats.location.ljust(2, "_")

        pz_fname = (
            f"SAC_PZs_{tr.stats.network}_{tr.stats.station}_"
            f"{tr.stats.channel}_{location_padded}"
        )
        fullfname_pz = os.path.join(path_observations, pz_fname)
        inv_channel.write(fullfname_pz, format="SACPZ")
        logger.debug(f"done writing {fullfname_pz}")


def retrieve_waveforms_preprocessed(
    code,
    client_name,
    kind_vd,
    path_observations,
    starttime,
    endtime,
    processed_data,
):
    keys_to_check = {"directory", "wf_kind", "wf_factor", "station_files"}
    if keys_to_check.issubset(processed_data.keys()):
        pr_wf_kind = processed_data["wf_kind"]
        pr_wf_factor = processed_data["wf_factor"]
        processed_station_files = processed_data["station_files"]

        # Check for preprocessed waveforms
        if code in processed_station_files:
            st_obs = read(processed_station_files[code])  # Read preprocessed waveform
            # Convert between waveform kinds if needed
            kind_mapping = {"acceleration": 0, "velocity": 1, "displacement": 2}
            kind_difference = kind_mapping[kind_vd] - kind_mapping[pr_wf_kind]
            operation = (
                st_obs.integrate if kind_difference > 0 else st_obs.differentiate
            )
            for _ in range(abs(kind_difference)):
                operation()
            for tr in st_obs:
                tr.data *= pr_wf_factor  # Apply scaling factor
            return st_obs
    elif processed_data:
        raise ValueError(
            f"{processed_data} is given but does not provides all keys_to_check"
        )
    else:
        return None


def handle_station(
    code,
    client_name,
    kind_vd,
    path_observations,
    starttime,
    endtime,
    output_format,
    processed_data,
    channel,
    is_regional,
    *,
    client=None,
    response_inventory=None,
    raw_waveforms=None,
    failures=None,
):
    """Handle a single station: read preprocessed or retrieve raw waveforms."""
    network, station = code.split(".")

    st_obs = retrieve_waveforms_preprocessed(
        code,
        client_name,
        kind_vd,
        path_observations,
        starttime,
        endtime,
        processed_data,
    )
    if st_obs:
        return code, st_obs

    # Retrieve raw waveforms if no preprocessed data is available
    network_station_tmp = {network: [station]}
    retrieved_waveforms_tmp = _retrieve_waveforms(
        network_station_tmp,
        client_name,
        kind_vd,
        path_observations,
        starttime,
        endtime,
        output_format,
        channel,
        is_regional,
        client=client,
        response_inventory=response_inventory,
        raw_waveforms=raw_waveforms,
        failures=failures,
    )
    if code in retrieved_waveforms_tmp:
        return code, retrieved_waveforms_tmp[code]

    # If nothing is retrieved, return None
    return code, None


@contextmanager
def retrieval_progress(message, *, interval=30):
    """Report that a retrieval stage is still active, even during a blocking request."""
    started = monotonic()
    stop = Event()

    def heartbeat():
        while not stop.wait(interval):
            elapsed = int(monotonic() - started)
            print(f"{message()} ({elapsed}s elapsed)", flush=True)

    print(message(), flush=True)
    reporter = Thread(target=heartbeat, daemon=True)
    reporter.start()
    try:
        yield
    finally:
        stop.set()
        reporter.join()


def print_station_summary(retrieved, failures, *, heading="Waveform retrieval"):
    retrieved = set(retrieved)
    rejected = {
        code: reason for code, reason in failures.items() if code not in retrieved
    }
    print(f"{heading}: {len(retrieved)} retrieved, {len(rejected)} not retrieved")
    if retrieved:
        print(f"  Retrieved: {', '.join(sorted(retrieved))}")
    for code, reason in sorted(rejected.items()):
        print(f"  {code}: {reason}")


def retrieve_waveforms(
    station_codes,
    client_name,
    kind_vd,
    path_observations,
    starttime,
    endtime,
    processed_data={},
    output_format="mseed",
    parallel=False,
    channel="*",
    is_regional=True,
    *,
    client=None,
    response_inventory=None,
    bulk=False,
    station_failures=None,
    show_progress=True,
):
    """Retrieve waveforms. Pass station_failures to collect results
    without a summary."""
    retrieved_waveforms = {}
    failures = {}
    station_codes = list(dict.fromkeys(station_codes))
    assert output_format in ["sac", "mseed"]
    completed = 0
    phase = "Retrieving and processing waveforms"
    progress = nullcontext()
    if show_progress:
        progress = retrieval_progress(
            lambda: f"{phase}: {completed}/{len(station_codes)} stations finished"
        )

    with progress:
        raw_waveforms = None
        if (
            bulk
            and output_format == "mseed"
            and response_inventory is not None
            and callable(getattr(client, "get_waveforms_bulk", None))
        ):
            with_responses = {
                f"{net.code}.{sta.code}" for net in response_inventory for sta in net
            }
            preprocessed = processed_data.get("station_files", {})
            pending = [
                code
                for code in station_codes
                if code in with_responses
                and code not in preprocessed
                and not _cached_mseed_files(code, kind_vd, starttime, path_observations)
            ]
            if pending:
                phase = f"Downloading bulk waveforms for {len(pending)} stations"
                raw_waveforms = _download_waveform_batches(
                    client, pending, channel, starttime, endtime
                )
                phase = "Processing waveforms"
        # Predefine arguments using partial
        handle_station_partial = partial(
            handle_station,
            client_name=client_name,
            kind_vd=kind_vd,
            path_observations=path_observations,
            starttime=starttime,
            endtime=endtime,
            processed_data=processed_data,
            output_format=output_format,
            channel=channel,
            is_regional=is_regional,
            client=client,
            response_inventory=response_inventory,
            raw_waveforms=raw_waveforms,
            failures=failures,
        )

        if parallel:
            # Use ThreadPoolExecutor for parallel processing
            with ThreadPoolExecutor(max_workers=10) as executor:
                # Submit tasks for all stations
                futures = {
                    executor.submit(handle_station_partial, code): code
                    for code in station_codes
                }

                # Collect results as tasks complete
                for future in as_completed(futures):
                    code = futures[future]
                    try:
                        station_code, waveform = future.result()
                        if waveform:
                            retrieved_waveforms[station_code] = waveform
                    except Exception as e:
                        failures[code] = f"{type(e).__name__}: {e}"
                        logger.debug("Error handling %s", code, exc_info=True)
                    finally:
                        completed += 1

        else:
            for code in station_codes:
                station_code, waveform = handle_station_partial(code)
                completed += 1
                if waveform:
                    retrieved_waveforms[station_code] = waveform

    for code in station_codes:
        if code not in retrieved_waveforms:
            failures.setdefault(code, "no usable waveform")
    if station_failures is None:
        print_station_summary(retrieved_waveforms, failures)
    else:
        station_failures.update(failures)
    return retrieved_waveforms
