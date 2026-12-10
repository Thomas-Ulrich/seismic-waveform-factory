import matplotlib.pyplot as plt
import numpy as np
import pytest
from obspy import Stream, Trace, UTCDateTime

from seismic_waveform_factory.figure.generator import WaveformFigureGenerator

START = UTCDateTime("2020-01-02")


@pytest.fixture
def make_generator():
    figures = []

    def make(**overrides):
        general = {
            "misfit": "normalized_rms",
            "line_colors": ["r", "k"],
            "line_widths": [1.0, 1.0],
            "relative_offset": 0.5,
            "global_legend_labels": ["Synthetic", "Observed"],
        }
        config = {
            "components": ["Z"],
            "fault_strike": None,
            "type": "generic",
            "kind": "velocity",
            "t_before": 0,
            "t_after": 15,
            "stations": ["XX.DATA"],
            "filter_tmin": None,
            "filter_tmax": None,
            "enabled": True,
            "ncol_per_component": 1,
            "shift_match_correlation": False,
            "normalize": False,
            "taper": False,
            "misfit": "auto",
            "scaling": 1.0,
            "annotations": {
                "distance_unit": "km",
                "fields": ["misfit", "distance", "azimuth"],
            },
        }
        generator = WaveformFigureGenerator(general, {**config, **overrides}, 1, 2)
        if generator.enabled:
            figures.append(generator.fig)
        return generator

    yield make

    for figure in figures:
        plt.close(figure)


def make_trace(samples, component="Z", start=START):
    return Trace(
        np.array(samples, dtype=float),
        {
            "channel": "BH" + component,
            "network": "XX",
            "station": "DATA",
            "starttime": start,
            "sampling_rate": 4,
            "distance_km": 50,
            "back_azimuth": 70,
        },
    )


def test_plot_station_records_fit_and_saves_figure(tmp_path, make_generator):
    generator = make_generator(t_before={"default": 3, "XX.DATA": 1})
    reference = START + 1
    times = np.arange(64) / 4
    observed = Stream([make_trace(np.sin(times))])
    synthetic = observed.copy()
    synthetic[0].data *= 2

    generator.add_plot_station(observed, [synthetic], reference, ista=0)
    output = tmp_path / "station.png"
    generator.finalize_and_save_fig(output)

    axis = generator.axarr[0, 0]
    assert axis.get_xlim() == pytest.approx((-1, 15))
    assert axis.get_title() == "UD"
    assert axis.get_ylabel() == "XX.DATA"
    assert len(axis.get_lines()) == 2
    assert [
        text.get_text() for text in generator.legend_ax.get_legend().get_texts()
    ] == ["Synthetic"]
    assert output.read_bytes().startswith(b"\x89PNG\r\n\x1a\n")
    row = generator.gof_df.iloc[0]
    assert (row["station"], row["distance"], row["azimuth"]) == ("DATA", 50, 70)
    assert row["g2_Z0"] == pytest.approx(np.exp(-1))
    np.testing.assert_array_equal(observed[0].data, np.sin(times))
    np.testing.assert_array_equal(synthetic[0].data, 2 * np.sin(times))


def test_fault_components_are_plotted_and_scored_without_mutating_input(make_generator):
    generator = make_generator(components=["parallel", "normal"], fault_strike=0)
    times = np.arange(64) / 4
    observed = Stream([make_trace(np.cos(times), "N"), make_trace(np.sin(times), "E")])
    synthetic = observed.copy()
    synthetic[1].data *= 2

    generator.add_plot_station(observed, [synthetic], START, ista=0)

    np.testing.assert_allclose(
        generator.axarr[0, 0].lines[-1].get_ydata(), np.cos(times)
    )
    np.testing.assert_allclose(
        generator.axarr[0, 1].lines[-1].get_ydata(), -np.sin(times), atol=1e-14
    )
    row = generator.gof_df.iloc[0]
    assert row["g2_f0"] == pytest.approx(1)
    assert row["g2_o0"] == pytest.approx(np.exp(-1))
    assert row["g2_fo0"] == pytest.approx((1 + np.exp(-1)) / 2)
    assert [tr.stats.channel for tr in observed] == ["BHN", "BHE"]


def test_empty_station_selection_disables_plot(make_generator):
    assert not make_generator(stations=[]).enabled


def test_missing_component_or_overlap_has_zero_fit(make_generator):
    generator = make_generator(shift_match_correlation=True)
    observed = Stream([make_trace([1, 2, 3])])
    missing = Stream([make_trace([1, 2, 3], "E")])
    late = Stream([make_trace([1, 2, 3], start=START + 20)])

    for synthetic in (missing, late):
        assert generator.compute_misfit(synthetic, observed, "Z", START) == (0, 0)
        assert generator.compute_shift_correlation(synthetic, observed, START) == 0


def test_shifted_pulse_recovers_correlation_lag(make_generator):
    generator = make_generator(
        type="p", shift_match_correlation=True, misfit="cross-correlation"
    )
    generator.set_estimated_travel_time(80)
    samples = np.zeros(61)
    samples[12:16] = [1, 3, 2, 1]
    observed = Stream([make_trace(samples)])
    synthetic = Stream([make_trace(np.roll(samples, 4))])

    assert generator.compute_shift_correlation(
        synthetic, observed, START
    ) == pytest.approx(1)
    gof, _ = generator.compute_misfit(synthetic, observed, "Z", START)
    assert gof == pytest.approx(1, abs=0.01)


def test_normalized_scaling_uses_only_visible_time_window(make_generator):
    generator = make_generator(normalize=True, t_before=0, t_after=0.5, scaling=2)
    trace = make_trace([1, -4, 2, 100])

    scaling, annotation = generator.compute_scaling(trace, START)

    assert scaling == pytest.approx(0.5)
    assert float(annotation) == 4
    assert generator.compute_max_abs_value([Stream([trace])], START) == 4
    assert generator.compute_max_abs_value([Stream([trace])], START + 20) == 0


def test_shifted_rms_matches_an_integer_sample_delay(make_generator):
    generator = make_generator(type="p", misfit="min_shifted_normalized_rms")
    samples = np.zeros(61)
    samples[12:16] = [1, 3, 2, 1]
    observed = Stream([make_trace(samples)])
    synthetic = Stream([make_trace(np.roll(samples, 4))])

    gof, _ = generator.compute_misfit(synthetic, observed, "Z", START)

    assert gof == pytest.approx(1)


@pytest.mark.parametrize(
    ("tmin", "tmax", "attenuated_frequency", "retained_frequency"),
    [
        (None, 2, 0.125, 0.75),
        (2, None, 1.5, 0.125),
        (1, 2, 1.5, 0.75),
    ],
)
def test_plot_filters_at_configured_periods(
    make_generator, tmin, tmax, attenuated_frequency, retained_frequency
):
    generator = make_generator(filter_tmin=tmin, filter_tmax=tmax, t_after=50)
    times = np.arange(256) / 4
    samples = sum(np.sin(2 * np.pi * freq * times) for freq in (0.125, 0.75, 1.5))
    observed = Stream([make_trace(samples)])

    generator.add_plot_station(observed, [observed], START, ista=0)

    (synthetic_line, observed_line) = generator.axarr[0, 0].get_lines()
    spectrum = np.abs(np.fft.rfft(observed_line.get_ydata()))
    bin_width = 4 / len(samples)
    assert spectrum[round(retained_frequency / bin_width)] > 100
    assert spectrum[round(attenuated_frequency / bin_width)] < 15
    assert len(synthetic_line.get_ydata()) == len(samples)
    np.testing.assert_array_equal(observed[0].data, samples)
