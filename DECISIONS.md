# Development decisions

## DEC-2026-001: Preserve separate counting covariance and background uncertainty

**Date:** 2026-12-04

**Status:** Accepted for the development branch

**Scope:** Experimental reduction, background construction, QFI, branch supports and CI.

The existing `σ` and `D2` fields retain their independent-source-background interpretation for callers that require it. The new numerator counting variance/covariance and marginal background bound are propagated through cut, fold, magnetic conversion and rebinning. Histogram QFI defaults to a conservative bound allowing unknown correlations, while `background_model=:independent` selects the previous error model. This avoids counting the same background variance twice. Arbitrary known spectral covariance is supported by the array QFI API; the exact covariance of fitted/smoothed background models, and model bias, require external provenance or a joint fit. The bound is not an exact joint covariance estimate. No change to the physical QFI kernel is made.

Boolean branch supports remain disjoint for additive QFI; overlapping masks remain available for geometric trajectory analysis. Fractional weights and an explicit unresolved residual provide a conservative composable interface. Fit ambiguity and local resolution assumptions remain model limitations. The representative resolution width and nearly uniform grid assumptions are documented, rather than introducing a new locally varying resolution model without physical validation.

The development branch is included in CI push triggers, with documentation deployment restricted to release/main refs. The edge-detection default was already changed and is documented with legacy reproduction settings. The version remains unreleased pending release validation. Tests cover covariance contractions, fractional closure, unknown cross-covariance, zero-sensitivity exclusion, background bounds under reduction and smoothing, and repeated-junction event selection. Full Julia execution is required to validate implementation; no performance improvement is asserted.

## DEC-2026-002: Require Julia 1.11 or later

**Date:** 2026-12-04

**Status:** Accepted for the development branch

**Scope:** Package compatibility, CI and installation documentation.

Julia 1.11 is the minimum supported version. CI explicitly tests Julia 1.11, 1.12, 1.13 and the latest stable 1.x release. In CI run [47394810743](https://github.com/alt-f4-dev/PHysicalTDA.jl/actions/runs/47394810743), all 1,366 assertions passed on Julia 1.11.9, 1.12.7 and 1.13.4. Julia 1.10.14 passed 1,363 assertions but failed the elastic-tail edge-track regression (two failures and a subsequent indexing error). The cause of that version-dependent numerical behavior has not been established; removing 1.10 from the supported matrix is a compatibility policy change, not a numerical correction. No numerical acceptance criteria or package dependencies have been changed.
