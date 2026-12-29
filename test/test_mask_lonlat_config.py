"""Regression checks for solar-image configuration lookup in the mask CLI."""

from unittest.mock import Mock

import pytest
import yaml

import mask_lonlat_cli as cli


TIMES = ['2026-08-12T18:00', '2026-08-12T18:00']


def test_packaged_config_from_another_directory(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(ValueError, match=r'defaults.sdofolder.*fism_for_eclipse.yml'):
        cli.main(TIMES, odir=str(tmp_path / 'output'), dlon=180, dlat=90)


def test_custom_config_image_folder(monkeypatch, tmp_path):
    image_dir = tmp_path / 'images'
    image_dir.mkdir()
    config_path = tmp_path / 'settings.yml'
    config_path.write_text(yaml.safe_dump({'defaults': {'sdofolder': str(image_dir)}}))
    load = Mock(side_effect=RuntimeError('image loader reached'))
    monkeypatch.setattr(cli.eio, 'load', load)

    with pytest.raises(RuntimeError, match='image loader reached'):
        cli.main(TIMES, odir=str(tmp_path / 'output'),
                 dlon=180, dlat=90, config_path=config_path)
    assert load.call_args.kwargs['folder'] == str(image_dir)


def test_explicit_image_folder_bypasses_config(monkeypatch, tmp_path):
    load = Mock(side_effect=RuntimeError('image loader reached'))
    monkeypatch.setattr(cli.eio, 'load', load)
    with pytest.raises(RuntimeError, match='image loader reached'):
        cli.main(TIMES, odir=str(tmp_path / 'output'), aiafolder=str(tmp_path),
                 dlon=180, dlat=90, config_path=tmp_path / 'nonexistent.yml')
    assert load.call_args.kwargs['folder'] == str(tmp_path)


@pytest.mark.parametrize('options', [{'wl': 'geo'}, {'instrument': 'geo'}])
def test_geo_bypasses_config(monkeypatch, tmp_path, options):
    run_geo = Mock()
    monkeypatch.setattr(cli, '_run_geo', run_geo)
    cli.main(TIMES, odir=str(tmp_path / 'output'), dlon=180, dlat=90,
             config_path=tmp_path / 'nonexistent.yml', **options)
    run_geo.assert_called_once()


def test_cli_image_directory_and_time_forwarding(tmp_path):
    from pathlib import Path
    import subprocess
    import sys

    from astropy.io import fits
    import numpy as np
    import xarray

    image_dir = tmp_path / 'solar images'
    image_dir.mkdir()
    for minute in ('00', '02'):
        image = fits.ImageHDU(np.ones((8, 8)))
        image.header.update({
            'DATE-OBS': f'2026-08-12T18:{minute}:00',
            'WAVELNTH': 193, 'CRPIX1': 4.5, 'CRPIX2': 4.5, 'CDELT1': 0.6,
        })
        fits.HDUList([fits.PrimaryHDU(), image]).writeto(image_dir / f'aia_{minute}.fits')

    output = tmp_path / 'output'
    command = [
        sys.executable, str(Path(cli.__file__).resolve()), *TIMES, str(output),
        '--imdir', str(image_dir), '--imtime', '2026-08-12T18:02',
        '--glon', '-105', '-104', '--glat', '20', '21', '--proc', '1',
    ]
    result = subprocess.run(command, cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    with xarray.open_dataset(next(output.glob('*.nc'))) as dataset:
        assert dataset['time_image'].values == np.datetime64('2026-08-12T18:02')
        assert dataset['time'].values == np.datetime64(TIMES[0])
