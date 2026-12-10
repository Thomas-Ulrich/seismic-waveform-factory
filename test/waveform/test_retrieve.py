from unittest.mock import Mock, call

import numpy as np
import pytest
from obspy import Stream, Trace, UTCDateTime, read
from obspy.clients.fdsn.header import FDSNNoDataException
from obspy.core.inventory import Channel, Inventory, Network, Response, Station
from obspy.core.inventory.util import DataAvailability
from obspy.core.util.obspy_types import ObsPyException
from requests.exceptions import ConnectionError

from seismic_waveform_factory.waveform import retrieve

START = UTCDateTime("2020-01-02")
END = START + 10


def trace(values, channel="BHZ", station="DATA"):
    return Trace(
        np.asanyarray(values, dtype=np.float64),
        header={
            "network": "XX",
            "station": station,
            "channel": channel,
            "starttime": START,
            "sampling_rate": 20,
        },
    )


def channel(code, availability=None):
    return Channel(code, "", 10.0, 20.0, 30.0, 0.0, data_availability=availability)


def inventory(*stations):
    return Inventory([Network("XX", stations=list(stations))], source="test")


def station(code, *channels):
    return Station(code, 10.0, 20.0, 30.0, channels=list(channels))


@pytest.mark.parametrize(
    ("samples", "expected"),
    [
        ([0, 1, 2, 9, 9, 9, 1, 9, 9, 2, 3], ["XX.DATA..BHZ"]),
        ([0, -9, -9, -9, 1, -9, -9, 2, 3, 4, 5], ["XX.DATA..BHZ"]),
        ([0, 9, 9, 1, 9, 9, 2, 9, 3, 4, 5], []),
        ([0, 1, 2, 9, 9, 9], []),
        ([7] * 8, []),
        ([9, 9, np.nan, 9, 9, 0, 1, 9, 9, 2, 3, 4, 5, 6], []),
        (np.ma.array([9, 9, 9, 9, 9, 0, 1], mask=[0, 0, 1, 0, 0, 0, 0]), []),
        ([0, 9, 9, 9, 9, 9, 9, 10], []),
    ],
)
def test_saturation_requires_a_flat_extreme_with_enough_samples(samples, expected):
    assert retrieve.find_saturated_channels(Stream([trace(samples)])) == expected


@pytest.mark.parametrize(
    "kwargs", [{"min_run": 1}, {"min_samples": 2}, {"min_excursion_fraction": 0.6}]
)
def test_saturation_rejects_invalid_thresholds(kwargs):
    with pytest.raises(ValueError, match="Require"):
        retrieve.find_saturated_channels(Stream(), **kwargs)


@pytest.mark.parametrize(
    ("regional", "channels", "expected"),
    [
        (True, ["BNZ", "HNZ", "BHZ"], "HN"),
        (False, ["BNZ", "HNZ", "BHZ"], "BH"),
        (True, ["BNZ", "BHZ"], "BH"),
        (True, ["BNZ"], None),
    ],
)
def test_band_selection_requires_metadata_and_samples(regional, channels, expected):
    stream = Stream([trace([1, 2], code) for code in ("HNZ", "BHZ")])
    assert retrieve.select_band_with_data(stream, channels, regional) == expected


def test_availability_keeps_unknown_and_covers_the_entire_requested_window():
    complete = DataAvailability(START, END)
    partial = DataAvailability(START + 1, END)
    metadata = inventory(
        station(
            "DATA", channel("BHE", complete), channel("BHN", partial), channel("BHZ")
        ),
        station("NOMETA"),
        station("GAP", channel("BHZ", partial)),
    )
    metadata.networks.append(
        Network("YY", stations=[station("GAP", channel("BHZ", partial))])
    )

    result = retrieve.filter_channels_by_availability(metadata, str(START), str(END))

    assert [network.code for network in result] == ["XX"]
    assert {sta.code: [cha.code for cha in sta] for sta in result[0]} == {
        "DATA": ["BHE", "BHZ"],
        "NOMETA": [],
    }


def test_station_metadata_requests_only_cache_misses_and_retries(tmp_path, monkeypatch):
    retrieve.save_station_data(inventory(station("CACHED")), "channel", tmp_path)
    client = Mock(services={"station": {"includeavailability": True}})
    client.get_stations.side_effect = [
        ConnectionError("temporary network failure"),
        inventory(station("DATA", channel("BHZ")), station("OTHER")),
    ]
    initialize = Mock(return_value=client)
    monkeypatch.setattr(retrieve, "initialize_client", initialize)

    result = retrieve.get_station_data(
        "TEST",
        "XX",
        ["CACHED", "DATA", "OTHER"],
        "BH*",
        "channel",
        START,
        END,
        tmp_path,
    )

    request = call(
        network="XX",
        station="DATA,OTHER",
        channel="BH*",
        level="channel",
        starttime=START,
        endtime=END,
        includeavailability=True,
    )
    assert client.get_stations.call_args_list == [request, request]
    assert {sta.code for net in result for sta in net} == {
        "CACHED",
        "DATA",
        "OTHER",
    }
    cached = retrieve.get_station_data(
        "TEST", "XX", ["DATA"], "BH*", "channel", START, END, tmp_path
    )
    assert cached.get_contents()["channels"] == ["XX.DATA..BHZ"]
    initialize.assert_called_once_with("TEST")
    assert client.get_stations.call_count == 2


def test_station_request_skips_unavailable_station_and_keeps_going(tmp_path):
    client = Mock(services={})
    client.get_stations.side_effect = [
        FDSNNoDataException("no data"),
        inventory(station("DATA", channel("BHZ"))),
    ]

    result = retrieve.get_station_data(
        client,
        "XX",
        ["MISSING", "DATA"],
        "*",
        "response",
        START,
        END,
        tmp_path,
        network_wise=False,
    )

    assert result.get_contents()["channels"] == ["XX.DATA..BHZ"]
    assert [
        request.kwargs["station"] for request in client.get_stations.call_args_list
    ] == (["MISSING", "DATA"])
    assert not (tmp_path / "XX_MISSING_response.xml").exists()


@pytest.mark.parametrize(
    ("source_kind", "target_kind", "samples", "expected"),
    [
        ("velocity", "displacement", [0, 2, 4], [0, 0.1, 0.4]),
        (
            "displacement",
            "acceleration",
            [0, 1, 4, 9, 16],
            [800, 1200, 1600, 1200, 800],
        ),
        ("velocity", "velocity", [0, 2, 4], [0, 4, 8]),
    ],
)
def test_preprocessed_data_is_converted_scaled_and_preferred(
    tmp_path, monkeypatch, source_kind, target_kind, samples, expected
):
    path = tmp_path / "processed.mseed"
    Stream([trace(samples)]).write(path, format="MSEED")
    raw = Mock(side_effect=AssertionError("unexpected raw retrieval"))
    monkeypatch.setattr(retrieve, "_retrieve_waveforms", raw)

    result = retrieve.retrieve_waveforms(
        ["XX.DATA"],
        "TEST",
        target_kind,
        tmp_path,
        START,
        END,
        processed_data={
            "directory": tmp_path,
            "wf_kind": source_kind,
            "wf_factor": 2,
            "station_files": {"XX.DATA": str(path)},
        },
    )

    np.testing.assert_allclose(result["XX.DATA"][0].data, expected)
    raw.assert_not_called()


def test_incomplete_preprocessed_config_is_rejected(tmp_path):
    with pytest.raises(ValueError, match="keys_to_check"):
        retrieve.retrieve_waveforms(
            ["XX.DATA"],
            "TEST",
            "velocity",
            tmp_path,
            START,
            END,
            processed_data={"directory": tmp_path},
        )


@pytest.mark.parametrize(
    ("kind", "regional", "output", "water_level", "low_corners"),
    [
        ("velocity", True, "VEL", 60, [0.001, 0.005]),
        ("acceleration", False, "ACC", None, [0.00033, 0.001]),
    ],
)
def test_raw_retrieval_caches_corrected_selected_band(
    tmp_path, monkeypatch, kind, regional, output, water_level, low_corners
):
    raw = trace([0, 1, 2, 3, 4], "BHZ")
    raw.stats.mseed = {"encoding": "STEIM2"}
    client = Mock(services={})
    client.get_stations.return_value = inventory(station("DATA", channel("BHZ")))
    client.get_waveforms.return_value = Stream([raw, trace([0, 1], "HHZ")])
    initialize = Mock(return_value=client)
    monkeypatch.setattr(retrieve, "initialize_client", initialize)
    processed = []

    def remove_response(stream, **kwargs):
        assert [tr.id for tr in stream] == ["XX.DATA..BHZ"]
        assert kwargs["output"] == output
        assert kwargs["water_level"] == water_level
        assert kwargs["pre_filt"] == [*low_corners, 8, 9.5]
        assert kwargs["inventory"].get_contents()["channels"] == ["XX.DATA..BHZ"]
        stream[0].data *= 0.5
        processed.append("remove_response")

    def rotate(stream, **kwargs):
        assert kwargs["method"] == "->ZNE"
        assert processed == ["remove_response"]
        processed.append("rotate")

    monkeypatch.setattr(Stream, "remove_response", remove_response)
    monkeypatch.setattr(Stream, "rotate", rotate)
    args = (["XX.DATA"], "TEST", kind, tmp_path, START, END)

    first = retrieve.retrieve_waveforms(*args, channel="BH*", is_regional=regional)
    cached = retrieve.retrieve_waveforms(*args, channel="BH*", is_regional=regional)

    assert processed == ["remove_response", "rotate"]
    assert first["XX.DATA"][0].id == cached["XX.DATA"][0].id == "XX.DATA..BHZ"
    np.testing.assert_array_equal(cached["XX.DATA"][0].data, [0, 0.5, 1, 1.5, 2])
    initialize.assert_called_once_with("TEST")
    client.get_waveforms.assert_called_once_with(
        network="XX",
        station="DATA",
        location="00,",
        channel="BH*",
        starttime=START,
        endtime=END,
    )
    assert (tmp_path / f"XX.DATA_BH_{kind}_{START.date}.mseed").is_file()


@pytest.mark.parametrize(
    "failure", ["empty", "no-data", "no-band", "clipped", "response", "rotate"]
)
def test_failed_raw_retrieval_does_not_cache_waveforms(tmp_path, monkeypatch, failure):
    client = Mock(services={})
    client.get_stations.return_value = inventory(station("DATA", channel("BHZ")))
    client.get_waveforms.return_value = Stream([trace([0, 1, 2, 3, 4])])
    monkeypatch.setattr(retrieve, "initialize_client", lambda _: client)
    remove_response = Mock()
    rotate = Mock()
    monkeypatch.setattr(Stream, "remove_response", remove_response)
    monkeypatch.setattr(Stream, "rotate", rotate)

    if failure == "empty":
        client.get_waveforms.return_value = Stream()
    elif failure == "no-data":
        client.get_waveforms.side_effect = FDSNNoDataException("no data")
    elif failure == "no-band":
        client.get_waveforms.return_value = Stream([trace([0, 1], "HHZ")])
    elif failure == "clipped":
        client.get_waveforms.return_value = Stream(
            [trace([0, 1, 2, 3, 4, 5, 9, 9, 9, 9, 9])]
        )
    elif failure == "response":
        remove_response.side_effect = ObsPyException()
    else:
        rotate.side_effect = ValueError()

    assert (
        retrieve.retrieve_waveforms(
            ["XX.DATA"], "TEST", "velocity", tmp_path, START, END
        )
        == {}
    )
    assert not list(tmp_path.glob("*.mseed"))
    assert remove_response.called is (failure in {"response", "rotate"})
    assert rotate.called is (failure == "rotate")


def test_parallel_retrieval_keeps_other_results_after_a_station_fails(
    tmp_path, monkeypatch
):
    path = tmp_path / "processed.mseed"
    Stream([trace([1, 2])]).write(path, format="MSEED")
    raw = Mock(side_effect=RuntimeError("provider failed"))
    monkeypatch.setattr(retrieve, "_retrieve_waveforms", raw)

    result = retrieve.retrieve_waveforms(
        ["XX.FAILED", "XX.DATA"],
        "TEST",
        "velocity",
        tmp_path,
        START,
        END,
        parallel=True,
        processed_data={
            "directory": tmp_path,
            "wf_kind": "velocity",
            "wf_factor": 1,
            "station_files": {"XX.DATA": str(path)},
        },
    )

    assert list(result) == ["XX.DATA"]
    np.testing.assert_array_equal(result["XX.DATA"][0].data, [1, 2])
    assert raw.call_args.args[0] == {"XX": ["FAILED"]}


@pytest.mark.parametrize(
    ("name", "uses_router"), [("eida-routing", True), ("IRIS", False)]
)
def test_client_initialization_retries_decode_errors(monkeypatch, name, uses_router):
    client = object()
    constructor = Mock(
        side_effect=[UnicodeDecodeError("utf-8", b"\xff", 0, 1, "bad byte"), client]
    )
    other_constructor = Mock()
    monkeypatch.setattr(
        retrieve, "RoutingClient", constructor if uses_router else other_constructor
    )
    monkeypatch.setattr(
        retrieve, "Client", other_constructor if uses_router else constructor
    )

    assert retrieve.initialize_client(name) is client
    expected_call = call(name) if uses_router else call(name, timeout=120)
    assert constructor.call_args_list == [expected_call, expected_call]
    other_constructor.assert_not_called()


def test_client_initialization_stops_after_five_decode_errors(monkeypatch):
    constructor = Mock(
        side_effect=UnicodeDecodeError("utf-8", b"\xff", 0, 1, "bad byte")
    )
    monkeypatch.setattr(retrieve, "Client", constructor)

    with pytest.raises(Exception, match="Max retry count reached"):
        retrieve.initialize_client("IRIS")

    assert constructor.call_count == 5


def test_sac_output_preserves_raw_samples_and_channel_orientation(
    tmp_path, monkeypatch
):
    metadata = channel("BH1")
    metadata.azimuth = 35
    metadata.dip = -10
    metadata.response = Response.from_paz(
        zeros=[0j],
        poles=[-1 + 1j, -1 - 1j],
        stage_gain=2,
    )
    client = Mock(services={})
    client.get_stations.return_value = inventory(station("DATA", metadata))
    client.get_waveforms.side_effect = lambda **_: Stream([trace([0, 1, 2, 3], "BH1")])
    initialize = Mock(return_value=client)
    monkeypatch.setattr(retrieve, "initialize_client", initialize)

    def remove_response(stream, **kwargs):
        stream[0].data *= 0.5

    monkeypatch.setattr(Stream, "remove_response", remove_response)
    monkeypatch.setattr(Stream, "rotate", Mock())
    args = (["XX.DATA"], "TEST", "velocity", tmp_path, START, END)

    retrieve.retrieve_waveforms(*args)
    assert not list(tmp_path.glob("*.sac"))
    retrieve.retrieve_waveforms(*args, output_format="sac")
    result = retrieve.retrieve_waveforms(*args, output_format="sac")

    (sac,) = read(tmp_path / "XX.DATA.BH1.sac")
    np.testing.assert_array_equal(sac.data, [0, 1, 2, 3])
    assert sac.stats.sac.stla == pytest.approx(10)
    assert sac.stats.sac.stlo == pytest.approx(20)
    assert sac.stats.sac.stel == pytest.approx(30)
    assert sac.stats.sac.cmpaz == pytest.approx(35)
    assert sac.stats.sac.cmpinc == pytest.approx(80)
    assert "POLES" in (tmp_path / "SAC_PZs_XX_DATA_BH1___").read_text()
    np.testing.assert_array_equal(result["XX.DATA"][0].data, [0, 0.5, 1, 1.5])
    assert initialize.call_count == client.get_waveforms.call_count == 2
