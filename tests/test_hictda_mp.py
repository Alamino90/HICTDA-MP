# SPDX-License-Identifier: Apache-2.0
import json
import tempfile

import numpy as np

from hictda_mp import Config, Window, analyze, core, self_check


def ring(n=24):
    t = np.linspace(0, 2 * np.pi, n, endpoint=False)
    p = np.c_[np.cos(t), np.sin(t)]
    return np.round(500 * np.exp(-3 * np.linalg.norm(p[:, None] - p[None], axis=2)))


def test_known_answers():
    assert self_check()


def test_unknown_mode_is_rejected():
    try:
        Config(mode="other")
    except ValueError:
        return
    raise AssertionError("expected ValueError")


def test_log_length_is_scale_free():
    a = core.bar_lengths(np.array([[1.0, 2.0]]), 1000, log=True)
    b = core.bar_lengths(np.array([[100.0, 200.0]]), 1000, log=True)
    assert np.allclose(a, b)


def test_ring_has_a_loop():
    r = analyze(Window(ring(), 50000), Config(k=4))
    assert r.stats(r.selected[2], 1)["n_sig"] >= 1


def test_filenames_separate_settings_and_samples():
    w = Window(ring(), 50000, source="a.hic", norm="KR")
    stems = {analyze(w, Config(k=4)).stem(),
             analyze(w, Config(k=4, max_distance_q=0.4)).stem(),
             analyze(w, Config(k=4, h2=True)).stem(),
             analyze(w, Config(k=4, h2=True, h2_max_bins=10)).stem(),
             analyze(Window(ring(), 50000, source="b.hic", norm="KR"), Config(k=4)).stem(),
             analyze(Window(ring(), 50000, source="a.hic", norm="VC"), Config(k=4)).stem()}
    assert len(stems) == 6


def test_saved_settings_match_saved_data():
    with tempfile.TemporaryDirectory() as tmp:
        for limit, computed in ((300, True), (10, False)):
            r = analyze(Window(ring(), 50000), Config(k=4, h2=True, h2_max_bins=limit))
            npz, csv_path, js = r.save(tmp)
            with np.load(npz) as z:
                assert json.loads(str(z["settings"]))["config"]["h2_max_bins"] == limit
                assert bool(np.isfinite(z["surface"][2]).any()) == computed
