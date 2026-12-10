from copy import deepcopy

import pytest
import yaml

from seismic_waveform_factory.config.loader import ConfigLoader
from seismic_waveform_factory.config.utils import (
    categorize_stations_by_scale,
    categorize_waveform_kind_by_scale,
    determine_config_scale,
    extract_instaseis_db,
    extract_regional_durations,
    yaml_dump,
)


@pytest.fixture
def schema():
    return {
        "event": {
            "type": dict,
            "schema": {"depth": {"type": float, "default": 12}},
        },
        "sources": {
            "type": list,
            "schema": {
                "type": {"type": str, "choices": ["global", "regional"]},
                "db": {"type": str, "when": {"type": "global"}},
                "duration": {
                    "type": (float, dict),
                    "when": {"type": ["regional"]},
                    "default": 20,
                },
                "window": {"type": (str, dict)},
                "bands": {"type": list, "element_type": float},
                "stations": {"type": list},
            },
        },
    }


def test_loader_applies_defaults_and_conditional_fields(tmp_path, schema):
    path = tmp_path / "config.yaml"
    path.write_text(
        "sources:\n"
        "  - type: global\n"
        "    db: greens\n"
        "    duration: ignored\n"
        "    bands: [1, 2.5]\n"
        "    stations: [XX.A]\n"
        "    extra: true\n"
        "  - type: regional\n"
        "    db: 123\n"
        "    window: {P: 10}\n"
        "  - type: regional\n"
        "    duration: {P: 30}\n"
    )

    with pytest.warns(UserWarning, match=r"sources\[0\].*extra"):
        config = ConfigLoader(path, schema)

    assert config["event"] == {"depth": 12.0}
    assert isinstance(config.get("event", "depth"), float)
    assert config.get("missing", "key", "fallback") == "fallback"
    global_source, regional_default, regional_override = config["sources"]
    assert global_source == {
        "type": "global",
        "db": "greens",
        "window": None,
        "bands": [1.0, 2.5],
        "stations": ["XX.A"],
    }
    assert all(isinstance(value, float) for value in global_source["bands"])
    assert regional_default == {
        "type": "regional",
        "duration": 20,
        "window": {"P": 10},
        "bands": [],
        "stations": [],
    }
    assert regional_override["duration"] == {"P": 30}


def test_empty_yaml_uses_defaults(tmp_path, schema):
    path = tmp_path / "empty.yaml"
    path.touch()

    config = ConfigLoader(path, schema)

    assert config["event"] == {"depth": 12.0}
    assert config["sources"] == []


@pytest.mark.parametrize(
    ("contents", "error", "match"),
    [
        ("event: []", TypeError, r"event expected dict"),
        ("event: {depth: deep}", TypeError, r"event.depth expected float"),
        ("sources: {}", TypeError, r"sources expected list"),
        ("sources: [1]", TypeError, r"sources\[0\] expected dict"),
        ("sources: [{type: 2}]", TypeError, r"sources\[0\].type expected str"),
        ("sources: [{type: local}]", ValueError, r"local not in allowed choices"),
        (
            "sources: [{type: regional, duration: long}]",
            TypeError,
            r"sources\[0\].duration expected one of",
        ),
        (
            "sources: [{type: global, window: 4}]",
            TypeError,
            r"sources\[0\].window expected one of",
        ),
        (
            "sources: [{type: global, bands: [bad]}]",
            TypeError,
            r"sources\[0\].bands\[0\] expected float",
        ),
    ],
)
def test_loader_reports_invalid_field(tmp_path, schema, contents, error, match):
    path = tmp_path / "invalid.yaml"
    path.write_text(contents)

    with pytest.raises(error, match=match):
        ConfigLoader(path, schema)


def test_config_classification_respects_enabled_plots_and_mixed_models():
    config = {
        "synthetics": [
            {"name": "global", "type": "instaseis", "db": "greens"},
            {"name": "rupture", "type": "seissol"},
            {"name": "regional", "type": "axitra", "duration": 90},
        ],
        "waveform_plots": [
            {
                "synthetics": ["regional", "global"],
                "stations": ["XX.A", "XX.B", "XX.A"],
                "kind": "velocity",
            },
            {
                "synthetics": ["rupture"],
                "stations": "XX.C",
                "kind": "acceleration",
            },
            {
                "enabled": False,
                "synthetics": ["global"],
                "stations": ["XX.SKIP"],
                "kind": "displacement",
            },
        ],
    }

    assert determine_config_scale(config) == {"global": True, "regional": True}
    stations = categorize_stations_by_scale(config)
    assert set(stations["global"]) == {"XX.A", "XX.B"}
    assert len(stations["global"]) == 2
    assert stations["regional"] == ["XX.C"]
    assert categorize_waveform_kind_by_scale(config) == {
        "global": ["velocity"],
        "regional": ["acceleration"],
    }
    assert extract_instaseis_db(config) == ["greens"]
    assert extract_regional_durations(config) == [200.0, 90]


def test_yaml_dump_removes_nested_nulls_without_mutating_input(tmp_path):
    config = {"items": [[1, None, 2], {"a": None, "b": False}, None], "empty": None}
    original = deepcopy(config)
    path = tmp_path / "config.yaml"

    yaml_dump(config, path)

    assert yaml.safe_load(path.read_text()) == {"items": [[1, 2], {"b": False}]}
    assert config == original
