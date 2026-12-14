# RCPsiSquared.Compute

<!-- CROSSING-CURRENT -->

C# compute engine for Liouvillian spectral analysis of open quantum networks (2-8 qubits). Constructs the Lindblad superoperator, diagonalizes it via native LAPACK, and scores the palindromic mirror symmetry of the decay rate spectrum.

## What it does

This engine is where the R=CPsi^2 project's central question was first put to a machine: is the Liouvillian decay spectrum exactly palindromic? It diagonalizes the full superoperator for N=2 through N=8 (matrices up to 65536x65536) and finds the palindrome intact across every topology, coupling model and noise configuration it runs.

Two modes answer that question at different strengths, and only one of them is the default suite, so it is worth being explicit about which run carries which evidence.

The **default suite** scores the OSCILLATORY RATE SUBSET, d = −Re λ for the modes with |Im λ| > 0.05, and reports an F1 pairing distance in absolute units through `F1SpectrumStatistics.MaxF1RatePairingDistance`, the rate-space entry point beside the canonical complex check. That is a projection, the imaginary parts discarded, so it is a sanity check rather than a verification; its N=8 row scored 54,118 oscillatory rates of a star, not the full spectrum.

The **`rmt` mode** exports the complete spectra for N=2..7 as CSV, and those are the artifact behind the full-eigenvalue pairing at those sizes (4,096/4,096 at N=6 and 16,384/16,384 at N=7, at 1e-7): exported here, checked downstream. At N=8 the full-spectrum verification is the per-sector block spectra in [`f1_n8_n9_metrics/`](../../simulations/results/f1_n8_n9_metrics/), computed by RCPsiSquared.Core rather than by this project. Together those cover the project's canonical 87,376 = Σ4^N over N=2..8. [`MIRROR_SYMMETRY_PROOF.md`](../../docs/proofs/MIRROR_SYMMETRY_PROOF.md) sets out which row of evidence carries what, and is the place to start.

The results feed directly into the [Mirror Symmetry Proof](../../docs/proofs/MIRROR_SYMMETRY_PROOF.md), which provides the analytical explanation via the conjugation operator Pi. This engine supplied the numerics that motivated that proof, and its exported spectra remain part of the evidence behind it.

For time-domain dynamics (information flow, relay protocols, sacrifice-zone formula scaling), see [RCPsiSquared.Propagate](../RCPsiSquared.Propagate/README.md).

## Requirements

- .NET 10.0 SDK
- Intel MKL (via MathNet NuGet, auto-restored)
- OpenBLAS 0.3.31 (native DLLs, manual setup; see below)
- [RCPsiSquared.Core](../RCPsiSquared.Core/) (project reference, auto-built): supplies the shared `Numerics/MklDirect.cs` LAPACK bridge, which used to live in this project
- ~8 GB RAM for N=7, ~73 GB for N=8

## Setup

### 1. Restore NuGet packages

```
cd compute/RCPsiSquared.Compute
dotnet restore
```

### 2. Download OpenBLAS native DLLs

The eigenvalue-only path (required for N=8) calls LAPACK `zgeev_` directly via OpenBLAS. Two builds are needed: LP64 for validation and ILP64 for N=8.

**Windows (PowerShell):**
```powershell
cd compute\RCPsiSquared.Compute
New-Item -ItemType Directory -Force native

# LP64 (32-bit integer LAPACK, for validation at N<=7)
Invoke-WebRequest -Uri "https://github.com/OpenMathLib/OpenBLAS/releases/download/v0.3.31/OpenBLAS-0.3.31-x64.zip" -OutFile OpenBLAS-LP64.zip
Expand-Archive OpenBLAS-LP64.zip -DestinationPath temp-lp64
Copy-Item temp-lp64\win64\bin\libopenblas.dll native\libopenblas.dll

# ILP64 (64-bit integer LAPACK, required for N=8)
Invoke-WebRequest -Uri "https://github.com/OpenMathLib/OpenBLAS/releases/download/v0.3.31/OpenBLAS-0.3.31-x64-64.zip" -OutFile OpenBLAS-ILP64.zip
Expand-Archive OpenBLAS-ILP64.zip -DestinationPath temp-ilp64
Copy-Item temp-ilp64\win64-64\bin\libopenblas.dll native\libopenblas64.dll

# Cleanup
Remove-Item OpenBLAS-LP64.zip, OpenBLAS-ILP64.zip, temp-lp64, temp-ilp64 -Recurse -Force
```

**Linux/macOS/Git Bash (Windows DLLs only - see note):**
```
cd compute/RCPsiSquared.Compute
mkdir -p native

# LP64 (32-bit integer LAPACK, for validation at N<=7)
curl -LO https://github.com/OpenMathLib/OpenBLAS/releases/download/v0.3.31/OpenBLAS-0.3.31-x64.zip
unzip OpenBLAS-0.3.31-x64.zip win64/bin/libopenblas.dll -d .
cp win64/bin/libopenblas.dll native/libopenblas.dll

# ILP64 (64-bit integer LAPACK, required for N=8)
curl -LO https://github.com/OpenMathLib/OpenBLAS/releases/download/v0.3.31/OpenBLAS-0.3.31-x64-64.zip
unzip OpenBLAS-0.3.31-x64-64.zip win64-64/bin/libopenblas.dll -d .
cp win64-64/bin/libopenblas.dll native/libopenblas64.dll

# Cleanup
rm -rf *.zip win64/ win64-64/
```

**Note:** The native DLLs are Windows binaries. The Linux/macOS instructions above are for Git Bash on Windows. Running on native Linux/macOS would require building OpenBLAS from source with the corresponding shared library names (libopenblas.so / libopenblas.dylib). This has not been tested.

The `.csproj` copies both DLLs to the output directory on build. They are gitignored.

### 3. Build and validate

```
dotnet build -c Release

# Quick validation (~6 seconds): compares eigenvalues from three backends at N=5
dotnet run -c Release -- validate
```

Expected output:
```
Match: YES - eigenvalue-only path validated!
Match: YES - ILP64 path validated! N=8 is safe.
```

## Running

```
# Full suite: N=2-7 benchmark + topology survey + stress tests + N=8
# Warning: N=7 alone takes ~92 minutes
dotnet run -c Release

# N=8 only (skip N=2-7): needs ~73 GB free RAM, takes ~10 hours
# Close all other applications first
dotnet run -c Release -- n8

# Validation only (~6 seconds)
dotnet run -c Release -- validate

# RMT eigenvalue export: all complex eigenvalues as CSV (N=2-7, Chain by default)
# N=2-6 in ~1 min, N=7 in ~95 min
dotnet run -c Release -- rmt
# Other topologies (N=3-6): start one N earlier, write topology-prefixed CSVs
dotnet run -c Release -- rmt star
dotnet run -c Release -- rmt ring
dotnet run -c Release -- rmt complete

# Cavity modes at zero noise (N=2-7, ~40 min for N=7)
dotnet run -c Release -- cavity

# Cavity topology/coupling tests (Ring, Complete, non-uniform J)
dotnet run -c Release -- cavity tests

# Eigenvector export + Pauli projection at Re=-2γ (N=2-6, Chain)
# Weight-1 coefficients of the 2N real eigenmodes, with L·v=λv residual checks
dotnet run -c Release -- eigvec

# Slow-mode lens survey: N=5 IBM-profile validation gate, then sweep
# chain/ring/star × {uniform, edge/center sacrifice, moderate asymmetry}
dotnet run -c Release -- lens

# PTF dense eigendecomp at N=7 (eigenvalues + left + right vectors)
# XY chain in PTF convention H=(J/2)(XX+YY); ~16 GB peak, heaviest single run
dotnet run -c Release -- ptf
```

`eigvec`, `lens`, and `ptf` print progress to stdout and write their artifacts under `simulations/results/`. Results are written to:
- `simulations/results/csharp_compute.txt` (main suite). The committed copy predates the switch from a percentage score to the F1 pairing distance, so its `Palindrome: 100,0 %` line is a log of the old scorer and no longer reproducible; regenerating it means re-running the N=8 eigendecomposition, about 10.6 hours.
- `simulations/results/rmt_eigenvalues_N{2..7}.csv` (RMT export, Chain); `rmt_eigenvalues_{star,ring,complete}_N{3..6}.csv` (other topologies)
- `simulations/results/cavity_modes_zero_noise.txt` (cavity modes)
- `simulations/results/cavity_modes_tests.txt` (cavity tests)
- `simulations/results/eigvec_at_minus_gamma_N{2..6}.csv` (eigvec export)
- `simulations/results/lens_survey/` (lens survey: `lens_survey_summary.txt`, `lens_survey_scaling.txt`, `lens_survey_results.json`, `lens_survey_errors.log`)
- `simulations/results/eq014_{eigvals,left_eigvecs,right_eigvecs}_n7.bin` + `eq014_metadata.json` (PTF export; consumed by `simulations/eq014_step23_biorth.py`)

## Architecture

| File | Purpose |
|------|---------|
| PauliOps.cs | Pauli matrices, tensor products, N-qubit Pauli basis, Pauli-basis projection (`ProjectOntoPauliBasis`, `PauliLabel`, `XYWeight`) |
| Topology.cs | Star, Chain, Ring, Complete, Tree, ChainXY (PTF convention) bond generators |
| Liouvillian.cs | Lindblad superoperator: three build paths by N. `GetAllEigenvalues()` for RMT export, `GetAllEigenvaluesAndVectors()` for eigvec, `GetAllEigenvaluesLeftRightMklRaw()` for PTF, `GetCavityModes()` for zero-noise eigenfrequencies |
| LensAnalysis.cs | Slow-mode lens pipeline: extracts the optimal single-excitation state from the slowest eigenmode (`RunFullLensPipeline`, `FindSlowModes`) |
| MirrorAnalysis.cs | F1 pairing distance of the rate spectrum, through `F1SpectrumStatistics.MaxF1RatePairingDistance` in Core, which owns the λ = −d embedding |
| Program.cs | Dispatch: default suite (benchmark + topology survey + stress + N=8), `validate`, `n8`, `rmt`, `cavity`, `eigvec`, `lens`, `ptf` |

The direct LAPACK P/Invoke layer (LP64 + ILP64 with backend auto-detection) used to live here as `MklDirect.cs`; it was promoted to [`RCPsiSquared.Core/Numerics/MklDirect.cs`](../RCPsiSquared.Core/Numerics/MklDirect.cs) once Core's block-spectrum bridge needed it, and is referenced from there.

## Three compute paths

| N | Matrix | Build path | Eigen path | Memory |
|---|--------|-----------|-----------|--------|
| 2-6 | ≤4096² | `Build()` MathNet Kronecker | MathNet `Evd()` via MKL | ≤1 GB |
| 7 | 16384² | `BuildDirectRaw()` element-wise | MKL `z_eigen` (with eigenvectors) | ~8 GB |
| 8 | 65536² | `BuildDirectNative()` parallel, native memory | OpenBLAS `zgeev_` ILP64 (eigenvalues only) | ~73 GB |

N=9 (262144² full, ~1.1 TB dense, infeasible) is not dispatched from this project. For popcount-conserving Hamiltonians it is reached by block decomposition through Core's `LiouvillianBlockSpectrum.ComputeSpectrumPerBlock` (largest joint-popcount sector 15 876²), run via the `SLOW_N9`-tagged xUnit test `F1GeneralTopologyN9BlockSpectrumChainTests` in `compute/RCPsiSquared.Core.Tests/`.

### Why N=8 needs special handling

1. **Array limit**: 65536² = 4.29B elements > .NET `int.MaxValue`. Solved with `NativeMemory.AllocZeroed`.
2. **LAPACK int overflow**: internal offset `lda×n` = 4.29B > `int32`. Solved with ILP64 OpenBLAS (`USE64BITINT`).
3. **Eigenvector memory**: MathNet's `z_eigen` always computes eigenvectors (3×64 GB = 192 GB). Solved with direct `zgeev_` JOBVL='N',JOBVR='N' (64 GB + 1 GB workspace).

## Performance

The C# engine's main advantage is matrix construction: `BuildDirectRaw` (element-wise, no Kronecker products) is orders of magnitude faster than Python's numpy Kronecker approach. Eigendecomposition speed is comparable since both call LAPACK under the hood.

| N | Build (C#) | Eigen (C#) | Engine |
|---|------------|------------|--------|
| 6 | 8.7s | 56s | MathNet + MKL |
| 7 | 0.1s | 92min | Direct build + MKL z_eigen |
| 8 | 5.6s | 10.6h | Native memory + OpenBLAS ILP64 zgeev |

N=7 and N=8 are only feasible in C# due to the direct build path (no Kronecker, no 2GB .NET limit). Python's numpy/scipy cannot build the 16384x16384 or 65536x65536 Liouvillian in reasonable time or memory.

All timings measured on Intel Core Ultra 9 285k (24 cores), 128 GB RAM, Windows 11.

## Relationship to experiments

| Experiment document | Uses Compute for |
|--------------------|-----------------|
| [Non-Heisenberg Palindrome](../../experiments/mirror/NON_HEISENBERG_PALINDROME.md) | Eigendecomposition across XY, Ising, XXZ, DM models. Two Pi families (P1, P4) |
| [XOR Space](../../experiments/spectral/XOR_SPACE.md) | Eigenvalue-to-mode mapping. GHZ vs W initial state spectral decomposition |
| [Standing Wave Analysis](../../experiments/dynamics/STANDING_WAVE_ANALYSIS.md) | Spectral structure behind XX/YY oscillation and ZZZ static behavior |
| [Structural Cartography](../../experiments/crossing/STRUCTURAL_CARTOGRAPHY.md) | 3D spectral manifold, rate count statistics, topology survey |
| [Cavity Modes Formula](../../experiments/dynamics/CAVITY_MODES_FORMULA.md) | Zero-noise eigenfrequencies N=2-7. Closed-form via Clebsch-Gordan. Topology comparison |
| [IBM Cavity Spectral](../../experiments/hardware/IBM_CAVITY_SPECTRAL_ANALYSIS.md) | Sacrifice zone protects cavity modes at 2.80x. Real IBM T2* data |
| [Random Matrix Theory](../../experiments/spectral/RANDOM_MATRIX_THEORY.md) | Direct raw-multiset consecutive-gap ratios of 21,840 eigenvalues (N=2-7), including zero gaps and separately counted undefined 0/0; no standard-ensemble calibration for this degenerate unresolved population. The centered shifted generator has a sectorwise P symmetry after resolving Π²; its full irreducible symmetry class remains OPEN. Uses `rmt` CSV export |
| [PTF Palindrome-Breaking Perturbations](../../experiments/mirror/PTF_PALINDROME_BREAKING_PERTURBATIONS.md) | Full left+right eigendecomposition at N=7 (XY chain, PTF convention) for EP / channel-uniform mode geometry. Uses `ptf` binary export |

## Related standalone analyses (no Compute dependency)

[Crossing Taxonomy](../../experiments/crossing/CROSSING_TAXONOMY.md) is owned by
`simulations/crossing_taxonomy_books.py`, not by this Compute engine.
It fixes the readout C(f), chooses one of two evolution books, and solves
C(f)f/3=1/4: six finite crossings and two never bridges. This is a finite
scalar-response classification, not an eigenvalue or physical-observer theorem.

[Cavity Mode Localization](../../experiments/dynamics/CAVITY_MODE_LOCALIZATION.md)
is owned by `simulations/cavity_mode_localization.py`; it is a standalone
Python analysis, not a Compute export consumer.

## See also

- [RCPsiSquared.Propagate](../RCPsiSquared.Propagate/README.md): Time-domain engine for dynamics, sacrifice-zone formula, relay protocol (N=5 through N=15)
- [Mirror Symmetry Proof](../../docs/proofs/MIRROR_SYMMETRY_PROOF.md): The analytical proof that this engine's numerical results motivated
- [Complete Mathematical Documentation](../../docs/proofs/COMPLETE_MATHEMATICAL_DOCUMENTATION.md): The Tafelwerk
- See main README Section 6 (engineering consequences; the bonding-mode receiver menu is Rule 2 there) for design rules derived from spectral analysis.
