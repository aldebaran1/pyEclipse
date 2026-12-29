"""Regression checks for the consolidated FISM2 configuration resources."""

from configparser import ConfigParser
from importlib.resources import files

import yaml

from fism.fism2 import configured_bins


def test_bundled_configurations():
    package = files('fism')
    cfg = package.joinpath('cfg')
    assert not package.joinpath('config').is_dir()

    config = yaml.safe_load(cfg.joinpath('fism_for_eclipse.yml').read_text())['defaults']
    legacy = ConfigParser()
    legacy_package = files('fism.tlsm')
    legacy.read_string(legacy_package.joinpath('cfg', 'fism_for_eclipse.config').read_text())
    assert legacy.has_section('defaults')
    assert legacy['defaults']['best_primary_proxy'] == config['best_primary_proxy']

    assert cfg.joinpath(config['best_primary_proxy']).is_file()
    assert not package.joinpath('input').is_dir()
    assert 'best_primary_proxy_fuv' not in config
    assert not cfg.joinpath('best_primary_proxy_fuv.sav').is_file()
    assert legacy_package.joinpath('input', legacy['defaults']['best_primary_proxy_fuv']).is_file()
    for _, starts, ends in configured_bins(config).values():
        assert starts.shape == ends.shape
        assert starts.size > 0
        assert (ends >= starts).all()


def test_legacy_resources_and_module_boundary():
    from fism import utils as active
    from fism.tlsm.lib import utils as legacy

    assert callable(active.estimate_fism2_eclipse_irradiance)
    assert not files('fism').joinpath('lib').is_dir()
    assert not hasattr(active, 'rebin')
    assert not hasattr(legacy, 'estimate_fism2_eclipse_irradiance')
    for name in ('get_spectra', 'hi_to_nm', 'nm_to_hs', 'rebin', 'writeFISMNetCDF'):
        assert callable(getattr(legacy, name))

    package = files('fism.tlsm')
    names = {
        'best_primary_proxy_fuv.sav', 'eve2008_min.dat', 'henken.tab',
        'nm_bins.txt', 'phfenn.tab', 'sc21refw.dat',
        'see__L3_merged_2009316_010.ncdf', 'see__L3_merged_2009316_010_37_py.nc',
    }
    assert {path.name for path in package.joinpath('input').iterdir()} == names
    starts, ends = legacy.getbins(str(package.joinpath('input', 'nm_bins.txt')), 0)
    assert starts.size == ends.size == 123
    assert (ends >= starts).all()


def test_fuv_proxy_contents():
    import numpy as np
    from scipy.io import readsav

    path = files('fism.tlsm').joinpath('input', 'best_primary_proxy_fuv.sav')
    data = readsav(str(path), python_dict=True)
    wave = data['sol_wv']
    tags = data['best_primary_tag_fuv']
    assert wave.shape == tags.shape == (6501,)
    np.testing.assert_allclose(wave[[0, -1]], [115, 310])
    np.testing.assert_allclose(np.diff(wave), 0.03)
    assert set(np.unique(tags)) == {1, 2, 3}


def test_legacy_content_download_import(monkeypatch, tmp_path):
    import sys
    from types import SimpleNamespace
    from fism.tlsm.lib import utils

    content = tmp_path / 'download.txt'
    content.write_text('example spectrum', encoding='utf-8')
    urls = []

    def download(url):
        urls.append(url)
        return str(content)

    monkeypatch.setitem(sys.modules, 'wget', SimpleNamespace(download=download))
    assert utils.getContent('https://example.invalid/spectrum') == 'example spectrum'
    assert urls == ['https://example.invalid/spectrum']
