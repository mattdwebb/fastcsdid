# Repeated coefficient estimation

Native standard errors require influence functions. A calculation that needs
only a treatment-effect coefficient can skip that work. The interfaces below
use the same nuisance regressions, overlap rules, group-time comparisons and
aggregation weights as ordinary Fast CSDID estimation. The usual commands
retain their native standard errors and influence arrays.

These interfaces are development additions after the `v1.0.1` tag. Use a commit
containing them; installing that tag alone does not provide them.

## Python

```python
from fastcsdidpy import prepare_estimator

prepared = prepare_estimator(
    data, "earnings", "year", gvar="first_treat", cluster="state",
    covariates=["age", "education"], method="dripw", data_mode="rcs",
)
point = prepared.evaluate()
native = prepared.evaluate(native=True)
deletions = prepared.deletions(support="changing")
```

`cluster_ids` defines the order of a replacement `cohorts` vector supplied to
`evaluate` or `deletions`; zero and infinity denote never-treated clusters.
The prepared object owns a copy of the sample. Changing outcomes, covariates,
weights or rows requires a new object. Nothing is cached across independent
objects, and cluster labels are retained exactly without hash-based identity.

Coefficient results contain all group-time coefficients and their statuses but
only the simple aggregate by default. Set `aggregates=True` for the other
aggregations. Native evaluation retains all aggregates, influence arrays and
covariance. Every assignment gets newly estimated nuisance models and variance.

The deletion batch supplies `deleted_estimates`, `delete_clusters`, `statuses`,
`reasons`, `supports`, `support_changed`, and the individual `group_time` tables.
Each support key is `(group, base, post, event)`. Failed deletions retain their
position and a missing estimate. A failed full-sample aggregate invalidates the
batch. Under changing support, a deletion is valid when an aggregate of
identified surviving cells exists; its weights are recomputed. Fixed support
additionally rejects any loss of required cells. All nonlinear deletions fully
refit their propensity and outcome models.

## R

```r
moments <- collapse_rcs(data, "earnings", "year", "first_treat", "state",
                       xformla = ~age + education)
point <- fit_csdid_moments_point(moments, est_method = "dr")
deleted <- fit_csdid_moments_point(moments, est_method = "dr",
                                  inference = "jackknife")
```

`fit_csdid_moments_point` shares the ordinary estimation core. Its `influence`
and `vcov` components are `NULL`; its default aggregation is `"simple"`.
It retains `att_map`, `att_gt`, `att_support`, aggregation weights and exact
deletion support diagnostics. The point interface requires exact refits when
deletion inference is requested. Use `fit_csdid_moments` for native inference
or diagnostics that depend on analytical influence functions.

## Stata

```stata
fastcsdid earnings, time(year) gvar(first_treat) cluster(state) ///
    method(dripw) covariates(age education) pointonly
```

`pointonly` returns the group-time cells and simple aggregate without `e(V)`;
native SE and p-value scalars are missing. It can be combined with `jackknife`.

Integrators can load `fastcsdid.ado` explicitly with `run` and call the Mata
coefficient kernel `fcs_point_estimate(Z, method, control, lo, hi, M, A, partial)`.
`Z` columns are outcome, time, cohort, numeric cluster, weight, then covariates;
they must have passed the command's input validation. `M` retains group, base,
post, event and coefficient. `partial` must be zero for a full-sample result.

`fcs_delete_support(Z, method, control, lo, hi, M, support, D, S)` returns every
cluster in `D`: cluster, coefficient, status, support-changed flag, remaining
term count. `S` contains cluster, group, base, post, event, coefficient and cell
status. Batch statuses are 0 (valid), 1 (invalid full sample), 2 (no surviving
cells), 3 (fixed-support violation), and 4 (unidentified deletion aggregate).
Cell status is 0 when finite and 1 otherwise. No batch row is silently omitted.

Preparation and coefficient-only work do not make every workload equally fast.
Native inference still needs its analytical variance, and nonlinear nuisance
models must still be solved under every assignment and affected deletion.
