import hashlib
import logging
import os
from contextlib import contextmanager
from pathlib import Path
from shutil import copyfileobj
from tempfile import NamedTemporaryFile
from secrets import randbelow
from zipfile import BadZipFile, ZipFile

import h5py
import numpy as np
from axitra import Axitra, moment
from obspy import Trace, read
from obspy.imaging.beachball import MomentTensor, mt2plane
from pyproj import Transformer
from scipy.signal import fftconvolve
from tqdm import tqdm

from seismic_waveform_factory.utils import cmt


logger = logging.getLogger(__name__)
GREEN_OUTPUTS = (".head", ".res")


@contextmanager
def _axitra_job_id():
    # The convolution extension formats IDs as at most three decimal digits.
    start = randbelow(999)
    for offset in range(999):
        job_id = (start + offset) % 999 + 1
        reservation = Path(f".axitra-{job_id}.lock")
        try:
            reservation.touch(exist_ok=False)
        except FileExistsError:
            continue
        try:
            if not any(Path().glob(f"axi_{job_id}.*")):
                yield job_id
                return
        finally:
            reservation.unlink(missing_ok=True)
    raise RuntimeError("No Axitra scratch IDs available in the working directory")


def _green_archive_path(ap, cache_dir, executable_digest):
    # Hash the actual solver inputs. Only the scratch filenames vary between runs.
    digest = hashlib.sha256(b"axitra-moment-green-v1")
    digest.update(executable_digest)
    for suffix in (".data", ".source", ".stat"):
        data = Path(f"{ap.sid}{suffix}").read_bytes()
        if suffix == ".data":
            for filename in (".source", ".stat"):
                data = data.replace(
                    f'"{ap.sid}{filename}"'.encode(), f'"axi{filename}"'.encode()
                )
        digest.update(hashlib.sha256(data).digest())
    return cache_dir / f"{digest.hexdigest()}.zip"


def _restore_greens(archive_path, ap):
    try:
        with ZipFile(archive_path) as archive:
            for suffix in GREEN_OUTPUTS:
                if archive.getinfo(suffix).file_size == 0:
                    raise BadZipFile(f"Empty Axitra output {suffix}")
                with (
                    archive.open(suffix) as source,
                    open(f"{ap.sid}{suffix}", "wb") as target,
                ):
                    copyfileobj(source, target)
    except FileNotFoundError:
        return False
    except (BadZipFile, EOFError, KeyError) as error:
        logger.warning("Ignoring invalid Axitra cache %s: %s", archive_path, error)
        for suffix in GREEN_OUTPUTS:
            Path(f"{ap.sid}{suffix}").unlink(missing_ok=True)
        return False
    return True


def _generate_or_restore_greens(ap, cache_dir, executable_digest):
    moment.save_files(ap)
    archive_path = _green_archive_path(ap, cache_dir, executable_digest)
    if _restore_greens(archive_path, ap):
        logger.info("Using cached Axitra Green's functions from %s", archive_path)
        return

    status = moment.run_green_fortran(ap)
    if status != 0:
        raise RuntimeError(f"Axitra Green's function solver failed (status {status})")

    # Publish both files together so parallel readers never see a partial entry.
    with NamedTemporaryFile(dir=cache_dir, suffix=".tmp", delete=False) as temporary:
        temporary_path = Path(temporary.name)
    try:
        with ZipFile(temporary_path, mode="w") as archive:
            for suffix in GREEN_OUTPUTS:
                output = Path(f"{ap.sid}{suffix}")
                if not output.is_file() or output.stat().st_size == 0:
                    raise RuntimeError(f"Axitra did not produce {output}")
                archive.write(output, arcname=suffix)
        os.replace(temporary_path, archive_path)
    finally:
        temporary_path.unlink(missing_ok=True)


def create_axitra_station_file(station_coords):
    stations_array_axitra = np.zeros((len(station_coords), 4))
    for ins, station_code in enumerate(station_coords):
        lon, lat = station_coords[station_code]
        stations_array_axitra[ins, :] = [ins + 1, lat, lon, 0]
    return stations_array_axitra


def create_axitra_source_from_h5(filename):
    with h5py.File(filename) as h5f:
        normalizedMomentRate = h5f["normalized_moment_rates"][:, :]
        nsource, ndt = normalizedMomentRate.shape
        xyz = h5f["xyz"][:, :]
        moment_tensors = h5f["moment_tensors"][:, :]
        dt = h5f["dt"][0]
        sources = np.zeros((nsource, 4))
        sources[:, 0] = np.arange(nsource) + 1
        sources[:, 1] = xyz[:, 1]
        sources[:, 2] = xyz[:, 0]
        sources[:, 3] = -xyz[:, 2]
        convention = h5f.attrs["coordinates_convention"]
        assert convention == "geographic", (
            f"Expected coordinates_convention='geographic', " f"got '{convention}'"
        )

    hist = np.zeros((nsource, 8))
    delay = 0
    for isrc in range(nsource):
        M0all = cmt.compute_seismic_moment(moment_tensors[isrc, :])
        # Mw = 2.0 / 3.0 * np.log10(M0all) - 6.07
        nopl = mt2plane(MomentTensor(moment_tensors[isrc, :], 0))
        hist[isrc, :] = [
            isrc + 1,
            M0all,
            nopl.strike,
            nopl.dip,
            nopl.rake,
            0,
            0,
            delay,
        ]
    return sources, hist, dt, normalizedMomentRate


def compute_dt_nt(ap):
    nt = int(2 ** (1 + np.ceil(np.log2((ap.duration - 0.499999) * ap.fmax))))
    dt = ap.duration / nt
    return dt, nt


def generate_synthetics_from_axitra_green_functions(
    ap, dt_stf, stf, hist, nstation, kind_vd
):
    nsrc, ndt_stf = stf.shape
    time_stf = np.arange(ndt_stf) * dt_stf

    dt_axitra, ndt_axitra = compute_dt_nt(ap)
    time_resampled = np.arange(0, time_stf[-1], dt_axitra)
    synth = np.zeros((nstation * 3, ndt_axitra))
    output_dic = {"acceleration": 3, "velocity": 2, "displacement": 1}

    for isrc in range(nsrc):
        histc = hist.copy()
        # we cant convolve with a set of source time function for each source
        # therefore we convolve one by one, and delay the other sources
        histc[:, -1] = 1e10
        histc[isrc, -1] = 0
        resampled_stf = np.interp(time_resampled, time_stf, stf[isrc, :])
        # 4 seems to decrease the HF noise
        # we convolve manually because I cant
        # make sfunc work properly
        t, sx, sy, sz = moment.conv(
            ap,
            histc,
            source_type=4,
            t0=dt_axitra,
            unit=output_dic[kind_vd],
        )
        assert np.abs(dt_axitra - t[1]) < 1e-6
        gf_list = [sx, sy, sz]
        for ista in range(nstation):
            for k, gf in enumerate(gf_list):
                # the dt_axitra normalizes the dirac
                synth[k * nstation + ista] += fftconvolve(
                    gf[ista, :], resampled_stf, "full"
                )[0:ndt_axitra]
    # dt_axitra: normalization of the Dirac?
    return dt_axitra, synth * dt_axitra


def create_synthetic_stream(starttime, dt, station_coords, synth):
    st_syn = read()
    st_syn.clear()
    xyz = "NEZ"
    nsta = len(station_coords)
    for ista, code in enumerate(station_coords):
        net, sta = code.split(".")
        for i in range(0, 3):
            tr = Trace()
            tr.stats.network = net
            tr.stats.station = sta
            tr.stats.channel = xyz[i]
            tr.data = synth[i * nsta + ista, :]
            tr.stats.delta = dt
            tr.stats.starttime = starttime
            st_syn.append(tr)
    return st_syn


def generate_synthetics_axitra(
    source_files,
    station_coords,
    onset,
    kind_vd,
    fmax,
    duration,
    vel_model_fname,
    path_axitra,
    green_cache_dir=None,
):
    cache_dir = None
    if green_cache_dir is not None:
        cache_dir = Path(green_cache_dir)
        cache_dir.mkdir(parents=True, exist_ok=True)
        executable = hashlib.sha256()
        with (Path(path_axitra) / "axitra").open("rb") as binary:
            for block in iter(lambda: binary.read(1 << 20), b""):
                executable.update(block)
        executable_digest = executable.digest()

    lst = []
    nsta = len(station_coords)

    for fname in tqdm(source_files):
        # because of ap.clean, model and station_array_axitra need to be rewritten
        model = np.loadtxt(vel_model_fname, comments="#")
        stations_array_axitra = create_axitra_station_file(station_coords)
        sources, hist, dt_stf, stf = create_axitra_source_from_h5(fname)
        latlon = False

        if not latlon:
            print("sources", sources)
            if len(sources) == 0:
                # we need to use a projection anyway
                print("Warning, {fname} has no sources")
                lat0, lon0 = (
                    stations_array_axitra[0, 1] + 0.01,
                    stations_array_axitra[0, 2] + 0.01,
                )
            else:
                lat0, lon0 = sources[:, 1].mean(), sources[:, 2].mean()
            proj = f"+proj=tmerc +datum=WGS84 +k=0.9996 +lon_0={lon0} +lat_0={lat0}"
            transformer = Transformer.from_crs("epsg:4326", proj, always_xy=False)

            # x=north, y=east, z=upward therefore the index swap
            arrays = [sources, stations_array_axitra]
            for array in arrays:
                array[:, 2], array[:, 1] = transformer.transform(
                    array[:, 1], array[:, 2]
                )

        with _axitra_job_id() as job_id:
            ap = Axitra(
                model,
                stations_array_axitra,
                sources,
                fmax=fmax,
                duration=duration,
                xl=0.0,
                latlon=latlon,
                axpath=path_axitra,
                id=job_id,
            )
            try:
                if cache_dir is None:
                    ap = moment.green(ap)
                else:
                    _generate_or_restore_greens(ap, cache_dir, executable_digest)
                dt_axitra, synth = generate_synthetics_from_axitra_green_functions(
                    ap, dt_stf, stf, hist, nsta, kind_vd
                )
                st_syn = create_synthetic_stream(
                    onset, dt_axitra, station_coords, synth
                )
                lst.append(st_syn)
            finally:
                ap.clean()
    return lst
