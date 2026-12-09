# Portable near-pole replay


The hash-locked original script and its outputs above are unchanged. On Windows,
NumPy longdouble may have the same precision as float64. The original holdout
then fails the conserved near-pole check: adding the compensating longitudinal
term after multiplying the singular propagator loses digits.

Use the separately named [portable implementation](../check_sewn_sources_portable.py).
It expands J*eta*P before the subtraction: the two longitudinal terms cancel
algebraically, leaving J/(q^2-m^2). This is the same corrected contraction;
the raw propagator, source transversality check, nonconserved negative controls,
and thresholds are unchanged. Windows replay data are
recorded separately from the original Linux archive.

Windows CPython 3.14.7, NumPy 2.5.4, SymPy 1.14.0; seeds 102023 (8 points)
and 560321 (12 points). The conserved pole-check maximum is 1.95e-16 and
3.34e-16, respectively, versus 8.65e-7 for the original Windows holdout
(unchanged acceptance threshold 5e-7).

SHA-256:
- script: b624e618849186ef46fdf64f4cacd372eee68b9bc91990dd5fe794a6b005aa74
- windows-primary.json: dd952e5aa3e69b2c72c6c9e3da63c76fd73cba4b0a5ae2282e2cc19b6b9cef5e
- windows-holdout.json: d2a80ae0598c44783d9ba1e34a2863f5bdeb81efc2e78ebd73a7bf8f14f4fab9
