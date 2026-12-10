import sys
from types import ModuleType, SimpleNamespace
from unittest.mock import Mock

import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
import yaml
from obspy import Stream, Trace, UTCDateTime

from seismic_waveform_factory import cli
from seismic_waveform_factory.figure import generate_figure_synthetics as workflow

ORIGIN = UTCDateTime("2020-01-02")


@pytest.fixture
def plot_config(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "stations.csv").write_text("network,station,lon,lat\nXX,DATA,12,45\n")
    config = {
        "general": {
            "setup_name": "test",
            "hypocenter": {
                "lon": 11,
                "lat": 45,
                "depth_in_km": 10,
                "onset": str(ORIGIN),
            },
            "projection": "EPSG:4326",
            "station_file": "stations.csv",
            "line_colors": ["r"],
            "misfit": "normalized_rms",
        },
        "waveform_plots": [
            {
                "type": "generic",
                "kind": "velocity",
                "stations": ["XX.DATA"],
                "components": ["Z"],
                "t_before": 0.0,
                "t_after": 4.0,
                "taper": False,
            }
        ],
    }
    # The CLI adjusts display settings for interactive reporting.
    with (
        plt.rc_context(),
        pd.option_context(
            "display.max_rows",
            60,
            "display.max_columns",
            20,
            "display.width",
            80,
            "display.colheader_justify",
            "right",
        ),
    ):
        yield config
        plt.close("all")


def run_plot(config, tmp_path, monkeypatch):
    path = tmp_path / "plot.yaml"
    path.write_text(yaml.safe_dump(config))
    monkeypatch.setattr(sys, "argv", ["swf", "plot-waveforms", str(path)])
    cli.main()


def waveform(start=ORIGIN, factor=1):
    return Stream(
        [
            Trace(
                factor * np.sin(np.arange(32) / 4),
                {
                    "network": "XX",
                    "station": "DATA",
                    "channel": "BHZ",
                    "starttime": start,
                    "sampling_rate": 4,
                },
            )
        ]
    )


def test_cli_plots_seissol_against_local_mseed_and_exports_gof(
    plot_config, tmp_path, monkeypatch
):
    prefix = "dyn_0042"
    rows = "\n".join(
        f"{i / 4} 0 0 {value}" for i, value in enumerate(waveform()[0].data)
    )
    (tmp_path / f"{prefix}-receiver-00001.dat").write_text(
        'TITLE = "receiver"\nVARIABLES = "Time", "v1", "v2", "v3"\n'
        "# x 12\n# y 45\n# z 0\n" + rows
    )
    processed = tmp_path / "processed"
    processed.mkdir()
    waveform().write(processed / "observed.mseed", format="MSEED")
    plot_config["processed_waveforms"] = {"directory": str(processed)}
    plot_config["synthetics"] = [
        {"type": "seissol", "name": "rupture", "outputs": [prefix]}
    ]
    plot_config["waveform_plots"][0]["synthetics"] = ["rupture"]

    run_plot(plot_config, tmp_path, monkeypatch)

    rows = pd.read_pickle("gof_per_station.pkl")
    assert rows.columns.tolist() == ["station", "g0_Z0"]
    assert rows.iloc[0]["station"] == "DATA"
    assert rows.iloc[0]["g0_Z0"] == pytest.approx(1)
    (average,) = pd.read_pickle("gof_test_waveforms_average.pkl").to_dict("records")
    assert average == {
        "gofa_name": "g0_Z0",
        "gofa": pytest.approx(1),
        "plot_id": 0,
        "src": ("rupture", prefix),
        "sim_id": 42,
    }
    assert (tmp_path / "plots/test_0_velocity_generic.png").is_file()


def test_observation_only_p_plot_requests_phase_relative_window(
    plot_config, tmp_path, monkeypatch
):
    arrival = Mock(return_value=120.0)
    fetch = Mock(return_value={"XX.DATA": waveform(ORIGIN + 120)})
    monkeypatch.setattr(workflow, "estimate_travel_time", arrival)
    monkeypatch.setattr(workflow, "retrieve_waveforms", fetch)
    plot_config["waveform_plots"][0].update(type="p", t_before=300.0)

    run_plot(plot_config, tmp_path, monkeypatch)

    assert arrival.call_args.args[0] == 10
    assert arrival.call_args.args[2:] == ("XX.DATA", "P")
    fetch.assert_called_once_with(
        {"XX.DATA"},
        "earthscope",
        "velocity",
        "./observations",
        ORIGIN - 180,
        ORIGIN + 224,
        processed_data={},
        is_regional=False,
    )
    assert (tmp_path / "plots/test_0_velocity_p.png").is_file()
    assert not (tmp_path / "gof_per_station.pkl").exists()


@pytest.mark.parametrize("backend", ["pyprop8", "instaseis", "axitra"])
def test_backend_receives_deduplicated_nonempty_sources(
    backend, plot_config, tmp_path, monkeypatch
):
    folder = tmp_path / "sources"
    folder.mkdir()
    first = folder / "PointSource_dyn_0012.h5"
    empty = folder / "PointSource_dyn_0013.h5"
    for path, xyz in [(first, [[12, 45, -1000]]), (empty, np.empty((0, 3)))]:
        with h5py.File(path, "w") as data:
            data["xyz"] = xyz
    second = tmp_path / "dyn_0014.param"
    second.touch()
    ignored = tmp_path / "notes.txt"
    ignored.touch()
    config = {
        "name": "model",
        "type": backend,
        "source_files": [str(first), str(folder), str(second), str(ignored)],
    }
    if backend == "instaseis":
        config["db"] = "mock-db"
    else:
        config.update(fmax=2, duration=20, velocity_model="model.txt")
    if backend == "axitra":
        config["path"] = [str(tmp_path)]
        config["green_cache_dir"] = "axitra-greens"
    plot_config["synthetics"] = [config]
    plot_config["waveform_plots"][0]["synthetics"] = ["model"]
    plot_config["waveform_plots"].append(
        {**plot_config["waveform_plots"][0], "enabled": False, "stations": ["XX.SKIP"]}
    )
    synthesize = Mock(return_value=[waveform(), waveform(factor=2)])
    module_name = f"seismic_waveform_factory.simulation.{backend}"
    module = ModuleType(module_name)
    setattr(module, f"generate_synthetics_{backend}", synthesize)
    monkeypatch.setitem(sys.modules, module_name, module)
    fetch = Mock(return_value={"XX.DATA": waveform()})
    monkeypatch.setattr(workflow, "retrieve_waveforms", fetch)

    run_plot(plot_config, tmp_path, monkeypatch)

    synthesize.assert_called_once()
    if backend == "axitra":
        assert synthesize.call_args.kwargs == {"green_cache_dir": "axitra-greens"}
    request = synthesize.call_args.args
    offset = int(backend == "instaseis")
    assert request[offset : offset + 4] == (
        [str(first), str(second)],
        {"XX.DATA": (12, 45)},
        ORIGIN,
        "velocity",
    )
    assert fetch.call_args.kwargs["is_regional"] is (backend != "instaseis")
    scores = pd.read_pickle("gof_test_waveforms_average.pkl")
    assert scores["src"].tolist() == [("model", str(first)), ("model", str(second))]
    assert scores["sim_id"].tolist() == [12, 14]
    assert scores["gofa"].tolist() == pytest.approx([1, np.exp(-1)])


def test_no_enabled_plots_exits_before_station_lookup(
    plot_config, tmp_path, monkeypatch
):
    lookup = Mock()
    monkeypatch.setattr(workflow, "compile_station_coords_main", lookup)
    plot_config["waveform_plots"] = []

    workflow.main(SimpleNamespace(config_file=write_config(plot_config, tmp_path)))

    lookup.assert_not_called()
    assert not (tmp_path / "plots").exists()


def write_config(config, tmp_path):
    path = tmp_path / "plot.yaml"
    path.write_text(yaml.safe_dump(config))
    return path


def test_missing_station_coordinates_report_sorted_codes(
    plot_config, tmp_path, monkeypatch
):
    monkeypatch.setattr(workflow, "compile_station_coords_main", Mock(return_value={}))
    fetch = Mock()
    monkeypatch.setattr(workflow, "retrieve_waveforms", fetch)
    plot_config["waveform_plots"][0]["stations"] = ["XX.Z", "XX.A"]

    with pytest.raises(ValueError, match=r"coordinates for: XX.A, XX.Z"):
        run_plot(plot_config, tmp_path, monkeypatch)
    fetch.assert_not_called()
