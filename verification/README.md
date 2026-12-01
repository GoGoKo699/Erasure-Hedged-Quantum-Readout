# Reproduce the readout checks

Run from the repository root with Python 3 and NumPy installed.

```sh
python verification/verify.py
```

The script uses a finite second-moment design to reconstruct the two Haar-averaged input states. It then constructs the full two-qudit matrices for cyclically permuted measurement effects in a complex basis. The effects sum to the identity. When the memory survives, the script measures the positive eigenspace of the full branch difference. For an erased memory, it first traces out the stored qudit and measures the positive eigenspace of the remaining difference. The resulting success probability minus $`1/2`$ agrees with the spectral formula for uniform, rank-one, and randomly chosen spectra.

The script also checks the reduction to two eigenvalue levels on seeded random spectra. It uses exact fractions to check the coefficients in the threshold inequality, then numerically maximizes the grouped objective below, at, and above $`p_c=2/(3d-1)`$. These checks complement the analytic argument for arbitrary dimension.

With survival probability $`2/d`$, the script prints the optimal scaled bias and the better of the two endpoint strategies. At $`d=4096`$, the optimum is $`0.62487797`$ and the better endpoint is $`0.50000000`$, in agreement with the limiting values $`5/8`$ and $`1/2`$.
