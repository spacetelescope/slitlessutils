"""Tests for the pick-off mirror (POM) classes."""

import numpy as np
import pytest
from astropy.io import fits

from slitlessutils.core.wfss.config.instrumentconfig import InstrumentConfig
from slitlessutils.core.wfss.config.pom import ImagePOM, PolygonPOM, load_pom


# Only the inner pixels count, because the range limits are exclusive
IMAGE = np.array([[0.0, 0.0, 0.0, 0.0, 0.0],
                  [0.0, 0.1, 0.4, 0.9, 0.0],
                  [0.0, 0.0, 0.0, 0.0, 0.0]])


@pytest.fixture
def pom_file(tmp_path):
    filename = tmp_path / "pom.fits"
    fits.writeto(filename, IMAGE)
    return str(filename)


def test_polygon_pom_single_pixel():
    pom = load_pom(POMX=[0, 10, 10, 0], POMY=[0, 0, 10, 10])
    assert isinstance(pom, PolygonPOM)
    assert pom(5, 5)
    assert pom(np.average([5.0, 5.0]), np.average([5.0, 5.0]))
    assert not pom(50, 5)


def test_polygon_pom_array():
    pom = PolygonPOM([0, 10, 10, 0], [0, 0, 10, 10])
    np.testing.assert_array_equal(pom(np.array([5, 50]), np.array([5, 5])), [True, False])


def test_image_pom_without_threshold(pom_file):
    pom = load_pom(POMFILE=pom_file)
    assert isinstance(pom, ImagePOM)
    assert pom(3, 1) == 0.9
    np.testing.assert_array_equal(pom(np.arange(1, 4), np.ones(3)), [0.1, 0.4, 0.9])


def test_image_pom_applies_threshold(pom_file):
    pom = load_pom(POMFILE=pom_file, POMTHRESH=0.5)
    assert not pom(1, 1)
    assert pom(3, 1)
    np.testing.assert_array_equal(pom(np.arange(1, 4), np.ones(3)),
                                  [False, False, True])


def test_niriss_drizzle_checks_pom():
    """The NIRISS configurations describe the POM as a polygon."""
    config = InstrumentConfig('JWST', 'NIRISS', ('GR150C', 'F115W'), fwcpos=354.2111)
    detector = config['NIS']
    wav = config.disperser.wavelengths()
    y = np.array([1000., 1000., 1001., 1001.])

    inside = detector.drizzle(np.array([1000., 1001., 1001., 1000.]), y, '+1', wav)
    outside = detector.drizzle(np.array([5000., 5001., 5001., 5000.]), y, '+1', wav)

    assert len(inside[0]) > 0
    assert len(outside[0]) == 0
