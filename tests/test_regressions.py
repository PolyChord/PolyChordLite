import numpy as np
import pytest
import pypolychord
from pypolychord.priors import UniformPrior


def gaussian(theta, sigma=0.1):
    return float(-0.5 * np.sum(theta**2) / sigma**2
                 - len(theta) / 2 * np.log(2 * np.pi * sigma**2))


def twin_gaussian(theta):
    return float(np.logaddexp(
        -0.5 * np.sum((theta - 0.5)**2) / 0.03**2,
        np.log(0.2) - 0.5 * np.sum((theta + 0.5)**2) / 0.03**2,
    ))


def options(tmp_path, **kwargs):
    return dict(base_dir=str(tmp_path), file_root='test', feedback=0, seed=1,
                read_resume=False, prior=UniformPrior(-1, 1), **kwargs)


def test_increasing_nlives(tmp_path):
    nDims = 4
    ns = pypolychord.run(gaussian, nDims, nlive=50, nlives={-100.: 200},
                         **options(tmp_path))
    assert ns.nlive.max() == 200
    assert abs(ns.logZ() + nDims * np.log(2)) < 5 * ns.logZ(200).std()


@pytest.mark.parametrize('name', ['prior', 'dumper'])
def test_callback_exceptions(tmp_path, name):
    def callback(*args):
        raise RuntimeError(f'{name} failed')
    kwargs = options(tmp_path, nlive=50, max_ndead=10, compression_factor=0.0)
    kwargs[name] = callback
    with pytest.raises(RuntimeError, match=f'{name} failed'):
        pypolychord.run(gaussian, 2, **kwargs)
