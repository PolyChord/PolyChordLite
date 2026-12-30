import sys
import numpy as np
import pytest
import pypolychord
import _pypolychord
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


def test_callback_refcounts_after_exception(tmp_path):
    should_fail = [True]

    def like(theta, phi):
        if should_fail[0]:
            raise RuntimeError('likelihood failed')
        return gaussian(theta)

    def prior(cube, theta):
        theta[:] = 2 * cube - 1

    def dumper(*args):
        pass

    keep = [like] * 20 + [prior] * 20 + [dumper] * 20

    def run_once(subdir):
        out = tmp_path / subdir
        (out / 'clusters').mkdir(parents=True)
        _pypolychord.run(
            like, prior, dumper, 2, 0, 50, 10, -1, -1, True, 0, 1e-3,
            -1e30, -1, 0.0, True, True, True, False, False, False, True,
            True, True, True, False, 0.36, True, str(out), 'test',
            [1.0], [2], {}, 1,
        )

    before = (sys.getrefcount(like), sys.getrefcount(prior),
              sys.getrefcount(dumper))
    for i in range(4):
        with pytest.raises(RuntimeError, match='likelihood failed'):
            run_once(f'fail_{i}')
    after_fails = (sys.getrefcount(like), sys.getrefcount(prior),
                   sys.getrefcount(dumper))
    assert after_fails == before

    should_fail[0] = False
    run_once('ok')
    after_ok = (sys.getrefcount(like), sys.getrefcount(prior),
                sys.getrefcount(dumper))
    assert after_ok == tuple(c + 1 for c in before)
    del keep


def test_cluster_posterior_logl(tmp_path):
    pypolychord.run(twin_gaussian, 2, nlive=200, **options(tmp_path))
    clusters = tmp_path / 'clusters'
    for i in [1, 2]:
        for name in [f'test_{i}.txt', f'test_{i}_equal_weights.txt']:
            data = np.loadtxt(clusters / name)
            logL = [twin_gaussian(theta) for theta in data[:, 2:4]]
            np.testing.assert_allclose(-data[:, 1] / 2, logL, atol=1e-8)


def test_no_leftover_temp_cluster_files(tmp_path):
    pypolychord.run(twin_gaussian, 2, nlive=200, **options(tmp_path))
    clusters = tmp_path / 'clusters'
    assert not list(clusters.glob('*temp*'))


def test_stats_sigma_with_constant_derived_parameter(tmp_path):
    pypolychord.run(lambda theta: (gaussian(theta), [1.]), 2, nDerived=1,
                    nlive=100, **options(tmp_path))
    lines = (tmp_path / 'test.stats').read_text().splitlines()
    start = [line.startswith('Dim No.') for line in lines].index(True) + 1
    sigmas = [float(line.split()[3]) for line in lines[start:start+2]]
    np.testing.assert_allclose(sigmas, 0.1, rtol=0.2)
