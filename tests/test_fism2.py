from datetime import datetime
from io import BytesIO
from pathlib import Path

import netCDF4
import numpy as np
import pytest

from pyFISM import fism2
from pyFISM.cli import select_masks


@pytest.mark.parametrize('date', ['2024099', '20240408'])
def test_dates(date):
    assert fism2.parse_date(date) == datetime(2024, 4, 8)


@pytest.mark.parametrize('date', ['2023366', '20241301', '2024-04-08'])
def test_bad_dates(date):
    with pytest.raises(ValueError):
        fism2.parse_date(date)


def test_mask_time_selection_including_first_file(tmp_path):
    names = ['20240408150000_150km_alleof.nc', '20240408150500_150km_alleof.nc',
             '20240409150000_150km_alleof.nc']
    for name in names:
        (tmp_path / name).touch()
    assert len(select_masks('2024099', tmp_path)) == 2
    for time in ['1500', '15:00']:
        selected = select_masks('2024099', tmp_path, time=time)
        assert len(selected) == 1 and selected[0][0].name == names[0]
    assert len(select_masks('2024099', None, filename=tmp_path/names[0])) == 1
    with pytest.raises(ValueError, match='five minutes'):
        select_masks('2024099', tmp_path, time='1800')
    with pytest.raises(ValueError, match='does not match'):
        select_masks('2024099', tmp_path, filename=tmp_path/names[2])


def test_sample_selection_delay_and_end_of_day():
    data = {'utc': np.array([3., 63., 123.]), 'irradiance': np.ones((3, 1900))}
    _, sod = fism2.select_spectrum(data, datetime(2021, 12, 4, 0, 1))
    assert sod == 63
    with pytest.raises(ValueError, match='No FISM2 sample'):
        fism2.select_spectrum(data, datetime(2021, 12, 4, 23, 59))


def test_mapping_boundaries_and_alias():
    tags = np.tile(np.arange(1, 13), 84)[:1000]
    channels = set(fism2.CHANNELS) - {'284'} | {'285'}
    mapping = fism2.proxy_channels(tags, channels)
    assert np.all(mapping[:60] == 'X')
    assert mapping[60] == '304' and mapping[61] == '94'
    assert np.all(mapping[130:141] == '131')
    assert np.all(mapping[280:291] == '285')
    assert mapping[1060] == '304' and mapping[1401] == '1600' and mapping[1651] == '1700'
    with pytest.warns(UserWarning, match='XRT'):
        fallback = fism2.proxy_channels(tags, ['94', '171', '304', '335'])
    assert np.all(fallback[:60] == '94') and np.all(fallback[1060:] == '304')


def test_channel_order_independence_and_invalid_masks():
    masks = {'94': np.array([[.25, 1]]), 'X': np.array([[.5, 0]])}
    mapping = np.array(['X', '94', 'X'])
    np.testing.assert_array_equal(fism2.map_occultation(masks, mapping), [[[.5, .25, .5], [0, 1, 0]]])
    with pytest.raises(ValueError, match='fractions'):
        fism2.map_occultation({'94': np.array([[np.nan]])}, ['94'])


def test_bins_preserve_pairs_and_conserve_energy():
    wave = np.arange(10)/10 + .05
    spectra = np.ones((2, 3, 10)) * 2
    # A wide interval containing a line: sorting ends independently breaks this.
    actual = fism2.integrate_bins(wave, spectra, [0, .2, .5], [.5, .3, 1])
    np.testing.assert_allclose(actual, np.broadcast_to([1, .2, 1], (2, 3, 3)))
    np.testing.assert_allclose(actual[..., 0] + actual[..., 2], 2)
    line = fism2.integrate_bins(wave, spectra, [.267], [.267])
    np.testing.assert_allclose(line, .2)
    with pytest.raises(ValueError, match='outside'):
        fism2.integrate_bins(wave, spectra, [0], [2])


def test_cache_uses_latest_version_without_network(tmp_path, monkeypatch):
    folder = tmp_path/'2024'; folder.mkdir()
    for version in ['02_09', '02_10']:
        (folder/f'FISM_60sec_2024099_v{version}.sav').write_bytes(b'cached')
    monkeypatch.setattr(fism2, 'urlopen', lambda *a, **k: pytest.fail('Unexpected network request'))
    assert fism2.download_fism2(tmp_path, '2024099').name.endswith('v02_10.sav')


def test_download_and_failed_download_cleanup(tmp_path, monkeypatch):
    html = b'<a href="FISM_60sec_2024099_v02_01.sav">download</a>'
    monkeypatch.setattr(fism2, 'urlopen', lambda url, **kw: BytesIO(html if url.endswith('/') else b'data'))
    monkeypatch.setattr(fism2, 'load_fism2', lambda path: {})
    file = fism2.download_fism2(tmp_path, '2024099')
    assert file.read_bytes() == b'data'
    file.unlink()
    def reject(path):
        raise ValueError('Invalid SAV')
    monkeypatch.setattr(fism2, 'load_fism2', reject)
    with pytest.raises(ValueError, match='Invalid SAV'):
        fism2.download_fism2(tmp_path, '2024099')
    assert list((tmp_path/'2024').iterdir()) == []


def test_missing_remote_day(tmp_path, monkeypatch):
    monkeypatch.setattr(fism2, 'urlopen', lambda *a, **k: BytesIO(b'<html></html>'))
    with pytest.raises(FileNotFoundError, match='No FISM2 data'):
        fism2.download_fism2(tmp_path, '2024099')


def test_end_to_end_netcdf(tmp_path):
    mask = tmp_path/'20240408180000_150km_alleof.nc'
    with netCDF4.Dataset(mask, 'w') as ds:
        ds.createDimension('glat', 1); ds.createDimension('glon', 3)
        ds.createVariable('glat', 'f4', ('glat',))[:] = [40]
        ds.createVariable('glon', 'f4', ('glon',))[:] = [-100, -90, -80]
        ds.createVariable('sza', 'f4', ('glat', 'glon'))[:] = [[20, 40, 95]]
        for channel in fism2.CHANNELS:
            ds.createVariable(channel, 'f4', ('glat', 'glon'))[:] = [[1, .25, 0]]
    data = {'utc': np.array([64800.]), 'wavelength': np.arange(1900)/10 + .05,
            'irradiance': np.ones((1, 1900), dtype=np.float32)*2}
    out = tmp_path/'out.nc4'
    bins = {'euvac': ('gitm', [0, 1], [1, 2])}
    fism2.write_masked(out, datetime(2024, 4, 8, 18), data, mask, np.ones(1000), bins)
    with netCDF4.Dataset(out) as ds:
        assert ds['msk_irradiance'].shape == (1, 3, 1900)
        np.testing.assert_allclose(ds['msk_irradiance'][0, :, 0], [2, .5, 0])
        np.testing.assert_allclose(ds['euvac/EOF'][0, :, 0], [1, .25, 0])
        np.testing.assert_allclose(ds['euvac/msk_irradiance_gitm'][0, :, 0], [2, .5, 0])
        assert ds['msk_irradiance'].units == 'W m-2 nm-1'
        assert ds['euvac/msk_irradiance_gitm'].units == 'W m-2'
        assert ds['ProxyChannel'][59] == 'X'


def test_gather_masks(tmp_path):
    import xarray as xr
    from mask_to_fism2_input import main
    for channel in [94, 171]:
        source = xr.Dataset({'sza': (('glat', 'glon'), [[30.]]),
                             'of': (('glat', 'glon'), [[.5]]), 'wl': channel},
                            coords={'glat': [40.], 'glon': [-90.]})
        source.to_netcdf(tmp_path/f'20240408180000_150km_{channel}_1.nc')
    main(tmp_path, 150)
    path = tmp_path/'fism2_input/20240408180000_150km_alleof.nc'
    with xr.open_dataset(path) as combined:
        assert set(combined.data_vars) == {'sza', '94', '171'}
    stamp = path.stat().st_mtime_ns
    main(tmp_path, 150)
    assert path.stat().st_mtime_ns == stamp
