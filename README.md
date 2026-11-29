# Mixed robust performance certificates

A two-state mechanical plant with two uncertain parameters and a filtered controller is required to remain internally stable while limiting both displacement and control force under disturbance and sensor noise.

Exact certificates establish **1.115 <= R* <= 1.1159**. The lower controller is **k=6063/10000**, **p=12687/1000**. Its proof covers all uncertainties and all frequencies, including infinite frequency. The upper proof covers the entire allowed controller rectangle using two finite-frequency witnesses and the high-frequency noise limit.

[PROBLEM.md](PROBLEM.md) supplies the complete plant and objective. [PROOF.md](PROOF.md) derives the polynomial reduction, stability argument, and global bounds. Three JSON certificates contain the covering leaves; `P1.json` and `P2.json` contain exact polynomial coefficients.

```bash
python -m pip install -r requirements.txt
python derive.py
python certify.py
python stability.py
python upper_certify.py
```

These commands reconstruct and verify every certificate using rational Bernstein coefficients. `bernstein.py` contains the local polynomial subdivision routines. Construction and validation use the same derivation, so this package does not claim an independently implemented proof checker.

The uncertainty is frozen in time. Corner checks and finite frequency grids are insufficient for the stated continuous robust requirement.
