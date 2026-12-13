# A rigorous upper bound for the topological entropy of the Hénon attractor

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25089522.svg)](https://doi.org/10.5281/zenodo.25089522)

Author: Yitzchak Shmalo, The Hebrew University of Jerusalem.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25089522

Current version on Zenodo: https://doi.org/10.5281/zenodo.25157681

For the Hénon map with the classical parameters a = 1.4, b = 0.3, let Lambda be the maximal invariant set of
Hénon's trapping quadrilateral, the set that contains the Hénon attractor. The paper proves

    h_top(F restricted to Lambda) <= 660 log(1001/1000) < 0.66,

which is below the general bound log 2 = 0.693... In the conjugate form F(x, y) = (a + b y - x^2, x) used in the
paper, the entropy is bounded by the growth of the derivative in the adapted metric of Anikushin and Romanov
(arXiv:2503.11150). The inequalities are checked on a finite graph of dyadic boxes in integer arithmetic. The bound
cannot go below 0.65427, the largest Lyapunov exponent at the fixed point in Lambda.

## Files

- `henon-entropy.tex`, `henon-entropy.pdf`: the paper.
- `certify.py`: the first certificate (trace bound, graph at scale 512, potential function).
  Run `python certify.py --resolution 9 --sub-power 0 --target 2640 --passes 200`; output in `output_certify.txt`.
- `independent.py`: the second certificate (matrix bounds, direct two-step graph at scale 1024, walks of length 141).
  Run `python independent.py --resolution 10 --bound 1351 --steps 250`; output in `output_independent.txt`.
- `audit_certificates.py`: a separate replay of both constructions. Run `python audit_certificates.py trace` and
  `python audit_certificates.py matrix`; outputs in `output_audit_trace.txt` and `output_audit_matrix.txt`.
- `trap_check.py`: exact check that the quadrilateral is mapped into itself and of the position of the two fixed
  points; output in `output_trap_check.txt`.
- `control_certify_2618.txt`, `control_independent_1341.txt`: the same programs with thresholds below the
  exponent of the fixed point (`--target 2618`, `--bound 1341`). Both fail, as they must.

All programs use the Python standard library only. Each certificate runs in under fifteen seconds and under 100 MB.
