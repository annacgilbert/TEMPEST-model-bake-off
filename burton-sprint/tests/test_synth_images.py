"""Known-answer tests for the synthetic image renderer."""

import numpy as np

from burton_sprint.synth_images import Camera, add_noise, expected_counts, in_view


def centroid(img):
    s, r, c = np.indices(img.shape)
    m = img.sum()
    return (c * img).sum() / m, (r * img).sum() / m, (s * img).sum() / m


def test_noise_free_spot_centroid_and_flux():
    cam = Camera(nx=40, ny=30, nz=12)
    true = np.array([[17.3, 12.8, 5.0]])            # sub-pixel in x and y
    img = expected_counts(true, np.ones(1), cam)
    cx, cy, _ = centroid(img)
    assert abs(cx - 17.3) < 1e-3 and abs(cy - 12.8) < 1e-3
    # the in-focus slice holds the whole flux, integrated over pixels
    assert abs(img[5].sum() - cam.flux) < 1e-3 * cam.flux


def test_sheet_profile_between_slices():
    cam = Camera(nx=40, ny=30, nz=12)
    img = expected_counts(np.array([[20.0, 15.0, 5.5]]), np.ones(1), cam)
    per_slice = img.sum(axis=(1, 2))
    sig = cam.sheet_fwhm / 2.3548200450309493 / cam.dz
    expect = cam.flux * np.exp(-0.5 * (0.5 / sig) ** 2)
    assert np.isclose(per_slice[5], expect, rtol=1e-3)
    assert np.isclose(per_slice[6], expect, rtol=1e-3)


def test_pixel_coordinates_and_view():
    cam = Camera(v_cam=0.5)
    x0, y0, z0 = cam.origin()
    # centre of pixel (0, 0), slice 0 at t = 0, and the same point at t = 2
    p = np.array([[x0 + 0.5 * cam.px, y0 + 0.5 * cam.px, z0 + 0.5 * cam.dz]])
    assert np.allclose(cam.to_pixels(p, 0.0), 0.0)
    assert np.allclose(cam.to_pixels(p + [1.0, 0, 0], 2.0), 0.0)
    assert in_view(cam.to_pixels(p, 0.0), cam)[0]
    assert not in_view(cam.to_pixels(p - [cam.px, 0, 0], 0.0), cam)[0]


def test_noise_statistics_and_determinism():
    cam = Camera(nx=64, ny=64, nz=8)
    blank = np.zeros((cam.nz, cam.ny, cam.nx))
    a = add_noise(blank, cam, np.random.default_rng(3))
    b = add_noise(blank, cam, np.random.default_rng(3))
    assert np.array_equal(a, b) and a.dtype == np.uint16
    assert abs(a.mean() - cam.background) < 0.2
    expect_sd = np.sqrt(cam.background + cam.read_noise**2 + 1 / 12)
    assert abs(a.std() / expect_sd - 1) < 0.03
