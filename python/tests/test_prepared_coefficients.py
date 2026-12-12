"""Exact coefficient preparation, changing support, and owned-sample checks."""
from pathlib import Path
import numpy as np
import pandas as pd
import pytest
from fastcsdidpy import fit, prepare_estimator, IdentificationError
from fastcsdidpy.core import _point


ROOT = Path(__file__).resolve().parents[1] / "validation" / "frozen"


def inputs(method="dr", weighted=True, control="never", fixture=None):
    d = pd.read_csv(fixture or ROOT / "fixture.csv")
    options = dict(gvar="g", cluster="cluster", method=method,
                   covariates=None if method == "none" else ["x", "z"],
                   control_group=control, weights="w" if weighted else None)
    return d, options


@pytest.mark.parametrize("method", ["none", "reg", "ipw", "dr"])
@pytest.mark.parametrize("weighted", [False, True])
@pytest.mark.parametrize("control", ["never", "not_yet"])
def test_prepared_point_native_and_every_deletion(method, weighted, control):
    d, options = inputs(method, weighted, control)
    p = prepare_estimator(d, "y", "time", **options)
    full = fit(d, "y", "time", inference="jackknife", **options)
    point = p.evaluate()
    native = p.evaluate(native=True)
    pd.testing.assert_frame_equal(point["group_time"], full["group_time"])
    np.testing.assert_allclose(point["estimate"], full["estimate"], atol=2e-12, rtol=0)
    for key in ("influence_att", "influence_aggregate", "covariance", "cluster_influence"):
        assert point[key] is None
        np.testing.assert_allclose(native[key], full[key], atol=2e-12, rtol=0)
    assert len(point["aggregation"]) == 1
    assert len(native["aggregation"]) == len(full["aggregation"])
    batch = p.deletions()
    assert batch["status"] == "pass"
    np.testing.assert_allclose(batch["deleted_estimates"], full["jackknife"]["deleted_estimates"], atol=2e-12, rtol=0)
    assert batch["support_changed"] == full["jackknife"]["support_changed"]
    columns = ["group", "base", "post", "event"]
    for i, cluster in enumerate(p.cluster_ids):
        reference = fit(d[d.cluster != cluster], "y", "time", **options)
        expected = tuple(map(tuple, reference["group_time"].loc[
            np.isfinite(reference["group_time"].estimate), columns].to_numpy()))
        assert batch["supports"][i] == expected


@pytest.mark.parametrize("method", ["none", "reg", "ipw", "dr"])
def test_reassignments_and_transformed_outcomes(method):
    d, options = inputs(method)
    # A fresh preparation binds the transformed outcome, not just its labels.
    d.y = d.y - .7*((d.g > 0) & (d.time >= d.g))
    p = prepare_estimator(d, "y", "time", null=.7, **options)
    rng = np.random.default_rng(41023)
    for _ in range(4):
        a = rng.permutation(p.cohorts)
        changed = d.copy()
        changed.g = changed.cluster.map(dict(zip(p.cluster_ids, np.where(np.isfinite(a), a, 0))))
        reference = fit(changed, "y", "time", null=.7, **options)
        point, native = p.evaluate(a), p.evaluate(a, native=True)
        np.testing.assert_allclose(point["estimate"], reference["estimate"], atol=2e-12, rtol=0)
        np.testing.assert_allclose(native["native_se"], reference["native_se"], atol=2e-12, rtol=0)
        np.testing.assert_allclose(native["native_p"], reference["native_p"], atol=2e-12, rtol=0)


@pytest.mark.parametrize("method", ["none", "reg", "ipw", "dr"])
def test_surviving_cells_and_failed_full_sample(method):
    d, options = inputs(method, fixture=Path(__file__).parent / "fixtures/partial_deletion.csv")
    p = prepare_estimator(d, "y", "time", **options)
    result = p.deletions()
    assert result["status"] == "pass" and len(result["deleted_estimates"]) == 13
    i = list(p.cluster_ids).index(13)
    assert result["support_changed"][i] and result["supports"][i]
    assert np.isfinite(result["deleted_estimates"]).all()
    fixed = p.deletions(support="fixed")
    assert fixed["statuses"][i] == "IDENTIFICATION_FAILURE"
    assert np.isnan(fixed["deleted_estimates"][i])
    assert fixed["support_changed"][i] and fixed["supports"][i] == result["supports"][i]
    broken = prepare_estimator(d[d.cluster != 13], "y", "time", **options)
    assert broken.evaluate()["status"] == "IDENTIFICATION_FAILURE"
    bad_batch = broken.deletions()
    assert len(bad_batch["deleted_estimates"]) == 12
    assert all(s == "IDENTIFICATION_FAILURE" for s in bad_batch["statuses"])


@pytest.mark.parametrize("method", ["reg", "ipw", "dr"])
def test_rank_failure_matches_native_and_no_cell_is_dropped(method):
    d, options = inputs(method)
    d.z = d.x
    p = prepare_estimator(d, "y", "time", **options)
    for result in (p.evaluate(), p.evaluate(native=True)):
        assert result["status"] == "IDENTIFICATION_FAILURE"
        assert result["group_time"].estimate.isna().all()
    batch = p.deletions()
    assert len(batch["deleted_estimates"]) == 12
    assert np.isnan(batch["deleted_estimates"]).all()


def test_long_labels_owned_sample_and_returned_metadata_are_isolated():
    d, options = inputs()
    d.cluster = d.cluster.map(lambda h: f"{h}:" + "state"*2100)
    p = prepare_estimator(d, "y", "time", **options)
    first = p.evaluate(native=True)
    expected = first["estimate"]
    d.loc[:, "y"] = 99.
    p.cluster_ids[:] = "changed"
    p.cohorts[:] = 0
    first["group_time"].loc[:, "estimate"] = 0
    first["covariance"][:] = 0
    assert p.evaluate()["estimate"] == expected
    assert np.any(p.evaluate(native=True)["covariance"] != 0)
    with pytest.raises(ValueError, match="unknown"):
        p.evaluate(omit="changed")
    for invalid in ([0], np.full(len(p.cluster_ids), np.nan)):
        with pytest.raises(ValueError, match="cohorts"):
            p.evaluate(invalid)
    empty = p.deletions(np.zeros(len(p.cluster_ids)))
    assert len(empty["deleted_estimates"]) == len(p.cluster_ids)
    assert empty["status"] == "IDENTIFICATION_FAILURE"


def test_only_deletions_can_use_partial_support():
    d, options = inputs(fixture=Path(__file__).parent / "fixtures/partial_deletion.csv")
    p = prepare_estimator(d, "y", "time", **options)
    assert p.evaluate(omit=13)["status"] == "pass"
    with pytest.raises(IdentificationError, match="fixed"):
        p.evaluate(omit=13, support="fixed")


def test_point_kernel_never_constructs_ratio_or_nuisance_influence(monkeypatch):
    import fastcsdidpy.core as core
    d, options = inputs()
    p = prepare_estimator(d, "y", "time", **options)
    for name in ("_ratio", "_wls", "_logit"):
        original = getattr(core, name)
        def guard(*args, _original=original, **kwargs):
            assert kwargs.get("influence") is False
            return _original(*args, **kwargs)
        monkeypatch.setattr(core, name, guard)
    assert np.isfinite(p.evaluate()["estimate"])
    assert p.deletions()["status"] == "pass"
