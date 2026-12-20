# Terminal-measure caplet adjoints

Run `Rscript validation/adjoint/run.R` from the package root. The script compares
the price and all six initial-forward deltas against the existing simulator for
three ATM caplets on the synthetic six-forward fixture. Central differences use
a decimal-rate bump of 1e-8, fixed strikes and common Gaussian draws. Maximum
absolute error in the reference run was 3.1e-11 or less. This checks the
discrete estimator on identical paths. It does not measure pricing accuracy.

After sourcing the package R files and `validation/adjoint/adjoint.R`, call
`caplet_adjoint(study_fixture(6L),4L,0.027)`. It returns price per unit
notional, forward deltas per unit decimal rate and their MC standard errors.
A one bp move in one node has linearized impact `delta[j]*1e-4`.

The simulator observer retains forward levels up to fixing. The reverse sweep
propagates log-rate adjoints through the terminal drift on every Euler step.
The payoff, later payment-bond factors and initial terminal discount factor all
contribute. The first discount factor, volatility, correlation and strike are
fixed. This covers positive unshifted term forwards, deterministic volatility
and terminal log-Euler only. It excludes curve bootstrap and recalibration.
The payoff derivative is taken as zero exactly at strike. Finite-difference
checks can disagree when a bump crosses a payoff kink. Tape memory grows with
paths times steps times forwards, so use small fixtures or batches.
