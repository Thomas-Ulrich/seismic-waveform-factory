from types import SimpleNamespace
from unittest.mock import Mock, call

import numpy as np
import pandas as pd
import pytest
from obspy import Trace, UTCDateTime
from obspy.core.inventory import Inventory, Network, Station

from seismic_waveform_factory.utils import waveform

START = UTCDateTime("2020-01-02")


def test_station_files_use_mseed_headers_and_ignore_unreadable_files(tmp_path):
    path = tmp_path / "arbitrary.mseed"
    trace = Trace(np.arange(5, dtype=np.int32), {"network": "XX", "station": "ABC"})
    trace.write(path, format="MSEED")
    (tmp_path / "broken.mseed").write_text("invalid waveform")
    (tmp_path / "notes.txt").write_text("not a waveform")

    assert waveform.get_station_files_dict(tmp_path) == {"XX.ABC": str(path)}


def test_coordinates_combine_csv_and_fdsn_metadata(tmp_path, monkeypatch):
    path = tmp_path / "stations.csv"
    path.write_text("network,station,lon,lat\nXX,LOCAL,21,31\nXX,OTHER,22,32\n")
    cache = tmp_path / "inventory"

    def get_station_data(client, network, stations, channel, level, t1, t2, cache_dir):
        (code,) = stations
        if code == "FAILED":
            raise RuntimeError("provider unavailable")
        if code == "EMPTY":
            return Inventory()
        station = Station(code, latitude=35, longitude=25, elevation=0)
        return Inventory([Network("YY", stations=[station])])

    fetch = Mock(side_effect=get_station_data)
    monkeypatch.setattr(waveform, "get_station_data", fetch)

    result = waveform.compile_station_coords_main(
        ["XX.LOCAL", "REMOTE", "XX.FAILED", "XX.EMPTY"], path, "TEST", START, cache
    )

    assert result == {"XX.LOCAL": (21, 31), "YY.REMOTE": (25, 35)}
    assert cache.is_dir()
    fetch.assert_has_calls(
        [
            call("TEST", net, [code], "*", "response", START, START + 100, cache)
            for net, code in [("*", "REMOTE"), ("XX", "FAILED"), ("XX", "EMPTY")]
        ],
        any_order=True,
    )
    assert fetch.call_count == 3


def test_complete_station_csv_skips_fdsn(tmp_path, monkeypatch):
    path = tmp_path / "stations.csv"
    path.write_text("network,station,lon,lat\nXX,LOCAL,21,31\n")
    fetch = Mock()
    monkeypatch.setattr(waveform, "get_station_data", fetch)

    assert waveform.compile_station_coords_main(
        ["XX.LOCAL"], path, "TEST", START, tmp_path
    ) == {"XX.LOCAL": (21, 31)}
    fetch.assert_not_called()


def test_station_csv_requires_latitude(tmp_path):
    path = tmp_path / "stations.csv"
    path.write_text("network,station,lon\nXX,LOCAL,21\n")

    with pytest.raises(AssertionError, match="Column 'lat' is missing"):
        waveform.compile_station_coords_csv(["XX.LOCAL"], path)


def test_station_coordinates_are_ordered_clockwise_from_north():
    stations = {"W": (-1, 0), "S": (0, -1), "E": (1, 0), "NE": (1, 1)}

    ordered = waveform.reorder_station_coords_from_azimuth(stations, 0, 0)

    assert list(ordered) == ["NE", "E", "S", "W"]
    assert ordered == stations


@pytest.mark.parametrize(("arrivals", "expected"), [([420, 435], 420), ([], 0.0)])
def test_travel_time_uses_first_arrival_or_zero(monkeypatch, arrivals, expected):
    model = Mock()
    model.get_travel_times.return_value = [SimpleNamespace(time=t) for t in arrivals]
    factory = Mock(return_value=model)
    monkeypatch.setattr(waveform, "TauPyModel", factory)

    assert waveform.estimate_travel_time(20, 40, "XX.ABC", phase="SH") == expected
    factory.assert_called_once_with(model="ak135")
    model.get_travel_times.assert_called_once_with(
        source_depth_in_km=20, distance_in_degree=40, phase_list=["SH"]
    )


def test_merge_gof_uses_outer_join_and_skips_disabled_plots():
    plots = [
        SimpleNamespace(
            enabled=True,
            gof_df=pd.DataFrame(
                {"station": ["A", "B"], "distance": [30, 40], "g_Z0": [0.8, 0.9]}
            ),
        ),
        SimpleNamespace(enabled=False),
        SimpleNamespace(
            enabled=True,
            gof_df=pd.DataFrame(
                {"station": ["B", "C"], "azimuth": [20, 25], "p_Z0": [0.7, 0.6]}
            ),
        ),
    ]

    pd.testing.assert_frame_equal(
        waveform.merge_gof_dfs(plots).sort_values("station").reset_index(drop=True),
        pd.DataFrame(
            {
                "station": ["A", "B", "C"],
                "g_Z0": [0.8, 0.9, np.nan],
                "p_Z0": [np.nan, 0.7, 0.6],
            }
        ),
    )
