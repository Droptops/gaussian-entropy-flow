Exact checks for the two-mode entropy-flow bounds

Run the following commands in the directory containing checks.py.

    python -m pip install sympy==1.13.1
    python -B checks.py

The reference run used Python 3.12.10 and SymPy 1.13.1. Its standard output
is in checks.txt. A successful run prints 11 PASS lines and exits with
status zero. No input data or random seed is required.

The covariance convention is C = 2 Sigma, with vacuum C = I. The script
checks the fixed and adaptive recovery identities, the leading term of a
restricted cubic Jacobian, and the coefficients along a nonlocal shear.
It also constructs two states with identical readings for one five-probe
design and opposite signs of entropy flow. The last seven lines give the
degrees and leading coefficients of Jacobian determinants for seven
representative bases, one for each momentum multiplicity pattern.

All computations use exact arithmetic. The examples illustrate the lower
bound arguments. The general proofs are in the paper. The script uses
population variances and does not test finite-sample estimation or noise.
