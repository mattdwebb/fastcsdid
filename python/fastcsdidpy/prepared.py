"""Owned coefficient preparation and complete exact deletion evaluations.

These objects retain a private copy of a validated sample. They have no global
cache and never infer sample identity from a hash or a set of cluster labels.
Treatment-dependent regressions, overlap decisions and weights are recomputed.
"""
import numpy as np
import pandas as pd
from .core import _prepare_inputs, _point, IdentificationError
from .probability import normal_two_sided


class PreparedEstimator:
    """Use :func:`prepare_estimator` to construct a validated owned evaluator."""

    def __init__(self, data, method, control, covariates, mode, support, window, null):
        self._data = data.copy(deep=True)
        self._ids = pd.unique(data.c).copy()
        self._cohorts = np.array([data.loc[data.c == h, "g"].iloc[0] for h in self._ids])
        self._cluster_index = pd.Index(self._ids).get_indexer(data.c)
        self._method, self._control = method, control
        self._covariates = tuple(covariates)
        self._mode, self._support = mode, support
        self._window = None if window is None else tuple(window)
        self._null = float(null)

    @property
    def cluster_ids(self):
        return self._ids.copy()

    @property
    def cohorts(self):
        """Cohort labels in cluster_ids order; infinity denotes never treated."""
        return self._cohorts.copy()

    def _sample(self, cohorts, omit):
        if cohorts is None:
            assignment = self._cohorts
        else:
            assignment = np.asarray(cohorts, dtype=float).copy()
            if (assignment.shape != self._cohorts.shape or np.isnan(assignment).any()
                    or (assignment < 0).any()):
                raise ValueError("cohorts must contain one nonnegative label per prepared cluster")
            assignment[assignment == 0] = np.inf
        if omit is not None and not np.any(self._ids == omit):
            raise ValueError("unknown prepared cluster deletion")
        # CoW is not assumed: assignment creates its own column and deletion
        # creates its own rows while immutable outcome/covariate columns reuse
        # the owned source. Nothing mutates a caller's DataFrame.
        d = self._data.copy(deep=False)
        d["g"] = assignment[self._cluster_index]
        return d if omit is None else d.loc[d.c != omit]

    def evaluate(self, cohorts=None, *, omit=None, native=False, aggregates=False,
                 support="changing"):
        """Evaluate one assignment or deletion with all nuisance models refit.

        ``native=False`` omits IF/VCE and, by default, aggregates other than the
        simple ATT. Native evaluation retains the ordinary full result arrays.
        Partial ATT support is permitted only after an explicit deletion.
        """
        if support not in ("changing", "fixed"):
            raise ValueError("support must be changing or fixed")
        d = self._sample(cohorts, omit)
        result = _point(d, self._method, self._control, self._window,
                        allow_partial=omit is not None and support == "changing",
                        influence=bool(native), aggregates=bool(native or aggregates))
        if omit is not None and support == "fixed":
            columns = ["group", "base", "post", "event"]
            original = self.evaluate(cohorts)["group_time"][columns].to_numpy()
            surviving = result["group_time"].loc[np.isfinite(result["group_time"].estimate), columns].to_numpy()
            if not np.array_equal(original, surviving):
                raise IdentificationError("deletion changed required ATT support under fixed policy")
        result["metadata"] = dict(
            estimator="CSDID", method=self._method,
            common_method="dripw" if self._method == "dr" else self._method,
            data_mode=self._mode, control_group=self._control,
            event_window=self._window, jackknife_support=support,
            covariates_requested=list(self._covariates), covariates_used=list(self._covariates),
            coefficient_only=not native)
        if native and result["native_se"] > 0:
            result["native_p"] = normal_two_sided((result["estimate"]-self._null)/result["native_se"])
        return result

    def deletions(self, cohorts=None, *, support="changing"):
        """Return every exact deletion with keyed surviving cells and failures.

        This is a coefficient batch, not an approximation to nonlinear refits.
        A failed full-sample aggregate invalidates the batch. Individual failed
        deletions remain in their original positions and are never discarded.
        """
        if support not in ("changing", "fixed"):
            raise ValueError("support must be changing or fixed")
        columns = ["group", "base", "post", "event"]
        try:
            full = self.evaluate(cohorts)
        except (ValueError, np.linalg.LinAlgError) as exc:
            # Invalid assignments fail once, but the returned batch still has
            # every original cluster position and an explicit failure reason.
            return dict(status="IDENTIFICATION_FAILURE", estimate=np.nan,
                        deleted_estimates=np.full(len(self._ids), np.nan),
                        delete_clusters=self._ids.copy(),
                        statuses=["IDENTIFICATION_FAILURE"]*len(self._ids),
                        reasons=[str(exc)]*len(self._ids),
                        support_changed=[None]*len(self._ids), supports=[()]*len(self._ids),
                        group_time=[None]*len(self._ids), full_group_time=None,
                        jackknife_support=support)
        required = full["group_time"][columns].to_numpy()
        estimates = np.full(len(self._ids), np.nan)
        statuses, reasons, changed, supports, cells = [], [], [], [], []
        full_valid = full["status"] == "pass" and np.isfinite(full["estimate"])
        for i, h in enumerate(self._ids):
            cell = None
            kept, delta = (), None
            try:
                if not full_valid:
                    raise IdentificationError("full-sample aggregate is unidentified")
                if len(self._ids) < 2:
                    raise IdentificationError("at least two clusters required")
                # Inspect all surviving cells before enforcing fixed support,
                # so rejected deletions retain their actual support metadata.
                deleted = self.evaluate(cohorts, omit=h, support="changing")
                cell = deleted["group_time"]
                retained = cell.loc[np.isfinite(cell.estimate), columns].to_numpy()
                kept = tuple(map(tuple, retained))
                delta = not np.array_equal(retained, required)
                if support == "fixed" and delta:
                    raise IdentificationError("deletion changed required ATT support under fixed policy")
                if deleted["status"] != "pass" or not np.isfinite(deleted["estimate"]):
                    raise IdentificationError("deletion aggregate is unidentified")
                estimates[i] = deleted["estimate"]
                statuses.append("pass"); reasons.append("")
            except (ValueError, np.linalg.LinAlgError) as exc:
                statuses.append("IDENTIFICATION_FAILURE"); reasons.append(str(exc))
            changed.append(delta); supports.append(kept); cells.append(cell)
        return dict(status="pass" if all(s == "pass" for s in statuses) else "IDENTIFICATION_FAILURE",
                    estimate=full["estimate"], deleted_estimates=estimates,
                    delete_clusters=self._ids.copy(), statuses=statuses, reasons=reasons,
                    support_changed=changed, supports=supports, group_time=cells,
                    full_group_time=full["group_time"], jackknife_support=support)


def prepare_estimator(data, y, time, unit=None, gvar=None, treatment=None,
                      cluster=None, covariates=None, event_window=None,
                      data_mode="auto", **options):
    """Validate and copy a sample for repeated coefficient/native evaluations.

    Arguments follow :func:`fastcsdidpy.fit`. A new object is required after
    changing outcomes, weights, covariates, or the sample, including transformed
    outcomes for a nonzero sharp null. Native variances are never reused across
    assignments. Cluster labels and data are retained exactly, without hash keys.
    """
    d, method, control, covariates, mode, support = _prepare_inputs(
        data, y, time, unit, gvar, treatment, cluster, covariates, event_window, data_mode, **options)
    return PreparedEstimator(d, method, control, covariates, mode, support, event_window,
                             options.get("null", 0))
