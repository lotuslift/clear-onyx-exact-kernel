# Exact verifier

Run:

```bash
python3 verify_exact_kernel.py
```

The program uses only the Python standard library. Fractions and quadratic
field elements are represented exactly; no floating-point tolerance is used.

The script is a finite computational receipt. Its passing output does not prove
any universal theorem that has not already been reduced to the finite checks
encoded here.

