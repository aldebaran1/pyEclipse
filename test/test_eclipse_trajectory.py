"""Offline regression tests for trajectory extraction and envelope plotting."""

from datetime import datetime
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest
import xarray as xr

import eclipse_trajectory as trajectory


def write_mask(folder, stamp, values, sza=None, lon=(-10, 0, 10), lat=(0, 10), transpose=False):
    values = np.asarray(values, dtype=float)
    if sza is None:
        sza = np.full(values.shape, 30.0)
    source = xr.Dataset({
        'of': (('glat', 'glon'), values),
        'sza': (('glat', 'glon'), np.asarray(sza, dtype=float)),
    }, coords={'glon': list(lon), 'glat': list(lat)})
    source['time'] = np.datetime64(stamp, 'ns')
    source['wl'] = '193'
    source['alt_km'] = 150
    if transpose:
        source = source.transpose('glon', 'glat')
    path = folder / f'{datetime.fromisoformat(stamp):%Y%m%d%H%M%S}_150km_193_1.nc'
    source.to_netcdf(path)
    return path


def test_daytime_extrema_and_exact_envelope(tmp_path):
    sza = [[100, 30, 30], [30, 30, 30]]
    first = write_mask(tmp_path, '2026-08-12T17:40', [[0, 0.494, 0.9], [1, 1, 1]], sza)
    write_mask(tmp_path, '2026-08-12T17:45', [[0, 0.495, 0.7], [1, 0.3, 1]], sza, transpose=True)
    result = trajectory.extract_trajectory(tmp_path)
    np.testing.assert_allclose(result.track_glon, [0, 0])
    np.testing.assert_allclose(result.track_glat, [0, 10])
    np.testing.assert_allclose(result.track_eof, [0.494, 0.3])
    assert np.isnan(result.minimum_eof.values[0, 0])
    assert np.isnat(result.time_of_maximum.values[0, 0])
    assert result.minimum_eof.values[0, 1] == 0.494
    assert result.time_of_maximum.values[0, 1] == np.datetime64('2026-08-12T17:40')
    assert result.max_attenuation.values[1, 1] == 0.7
    with xr.open_dataset(first) as unchanged:
        assert unchanged.of.values[0, 0] == 0


def test_night_and_unattenuated_frames_have_no_track(tmp_path):
    write_mask(tmp_path, '2026-08-12T15:00', np.zeros((2, 3)), np.full((2, 3), 100))
    write_mask(tmp_path, '2026-08-12T15:05', np.ones((2, 3)))
    result = trajectory.extract_trajectory(tmp_path)
    assert np.isnan(result.track_glon.values).all()
    assert np.isnan(result.track_glat.values).all()
    np.testing.assert_array_equal(result.max_attenuation.values, np.zeros((2, 3)))
    assert np.isnat(result.time_of_maximum.values).all()


def test_inconsistent_grid_is_rejected(tmp_path):
    write_mask(tmp_path, '2026-08-12T17:40', np.ones((2, 3)))
    write_mask(tmp_path, '2026-08-12T17:45', np.ones((2, 3)), lon=(-9, 1, 11))
    with pytest.raises(ValueError, match='Inconsistent mask grid'):
        trajectory.extract_trajectory(tmp_path)


def test_time_selection_is_inclusive(tmp_path):
    for time in ('17:40', '17:45', '17:50'):
        write_mask(tmp_path, '2026-08-12T' + time, np.full((2, 3), 0.5))
    result = trajectory.extract_trajectory(tmp_path, tlim=['2026-08-12T17:45Z', '2026-08-12T17:50Z'])
    assert result.sizes['time'] == 2
    assert result.time.values[0] == np.datetime64('2026-08-12T17:45')


def test_legacy_filename_pattern_without_eta_suffix(tmp_path):
    path = write_mask(tmp_path, '2021-06-10T10:40', np.full((2, 3), 0.5))
    path.rename(path.with_name(path.name.replace('_193_1.nc', '_193.nc')))
    with pytest.raises(FileNotFoundError):
        trajectory.extract_trajectory(tmp_path)
    result = trajectory.extract_trajectory(tmp_path, pattern='*_150km_193.nc')
    assert result.sizes['time'] == 1
    assert result.attrs['source_pattern'] == '*_150km_193.nc'
    assert float(result.track_attenuation[0]) == 0.5


def test_plot_interpolation_wraps_first_column_and_stays_in_bounds():
    field = np.tile([0.2, 0.4, 0.6, 0.8], (2, 1))
    result = xr.Dataset({'max_attenuation': (('glat', 'glon'), field)},
                        coords={'glon': [-180, -90, 0, 90], 'glat': [-10, 10]})
    lon, lat, interpolated = trajectory.penumbra_plot_grid(result, 10)
    assert lon[0] == -180 and lon[-1] == 180
    assert lat[0] == -10 and lat[-1] == 10
    np.testing.assert_allclose(interpolated[:, 0], 0.2)
    np.testing.assert_allclose(interpolated[:, -1], 0.2)


def test_cli_writes_track_and_penumbra_outputs_without_network(tmp_path):
    masks = tmp_path / 'masks'
    masks.mkdir()
    write_mask(masks, '2026-08-12T17:40', [[1, 0.5, 1], [1, 1, 1]])
    write_mask(masks, '2026-08-12T17:45', [[1, 0.6, 1], [1, 0.3, 1]])
    output = tmp_path / 'trajectory'
    run = subprocess.run([
        sys.executable, str(Path(trajectory.__file__).resolve()), str(masks),
        '--odir', str(output), '--no-coastlines', '--plot-resolution', '0.5',
    ], cwd=tmp_path, capture_output=True, text=True)
    assert run.returncode == 0, run.stdout + run.stderr
    stem = 'eclipse_trajectory_20260812_193A_150km'
    assert (output / f'{stem}.png').stat().st_size > 0
    assert len((output / f'{stem}.csv').read_text().splitlines()) == 3
    with xr.open_dataset(output / f'{stem}.nc') as result:
        assert result.sizes['time'] == 2
        assert result.attrs['source_count'] == 2
        assert np.isfinite(result.max_attenuation.values).all()
