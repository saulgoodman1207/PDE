# Li-Wang 2013 reference code

Verbatim copy of the MATLAB source accompanying

> Z.-x. Li, Z.-q. Wang, *Pseudospectral methods for computing the
> multiple solutions of the Lane-Emden equation*, JCP 255 (2013) 407–421.

**Do not edit these files.** They are preserved exactly as received so
that our disk solver can be cross-checked against the original
implementation, and so the Phase 3 bifurcation baseline can invoke them
through thin wrappers without touching internals.

Files:
- `r_jacobi.m`, `gauss.m` — Gauss-Legendre quadrature generators
- `amd.m`                  — Lane-Emden on the DISK, p=3 (n=10, m=12)
- `amd_gj.m`, `amd_gj2.m`  — higher-resolution disk variants
- `amd_gjf.m`              — Lane-Emden on the SQUARE (not used here)
- `ht.m`                   — polar plot helper
