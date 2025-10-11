# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

This repository implements the transverse field Ising model, which exhibits quantum phase transitions driven by quantum fluctuations rather than thermal fluctuations.

## Architecture

### Core Programs

- **qising1d.c**: 1D exact diagonalization (small systems, N ≤ 20)
- **qising2d_qmc.c**: 2D Quantum Monte Carlo (Stochastic Series Expansion)
- **qising3d_qmc.c**: 3D Quantum Monte Carlo (Path Integral Monte Carlo)
- **pcg_random.h**: PCG random number generator (used by QMC codes)
- **scan_phase_transition.sh**: Shell script to scan phase transition
- **finite_size_scaling.sh**: Shell script for finite size scaling data collection
- **plot_quantum_transition.py**: Python visualization script
- **analyze_finite_scaling.py**: Python script for finite size scaling analysis

## Physics

### Hamiltonian

```
H = -J Σ_{⟨i,j⟩} σ_i^z σ_j^z - Γ Σ_i σ_i^x
```

- First term: Ising interaction (classical energy)
- Second term: Transverse field (quantum tunneling)

### Pauli Matrices

```
σ^x = [0 1]    σ^z = [1  0]
      [1 0]          [0 -1]
```

For spin i in computational basis |↑⟩, |↓⟩:
- σ_i^z |↑⟩ = +|↑⟩, σ_i^z |↓⟩ = -|↓⟩
- σ_i^x |↑⟩ = |↓⟩, σ_i^x |↓⟩ = |↑⟩

## 1D Exact Diagonalization

### Method

1. **Basis states**: Use bit representation for 2^N states
   - Example N=3: |000⟩, |001⟩, |010⟩, ..., |111⟩
   - Map to integers: 0, 1, 2, ..., 7

2. **Hamiltonian matrix**: 2^N × 2^N symmetric matrix
   - H[i][j] = matrix element ⟨i|H|j⟩
   - Diagonal: σ^z σ^z terms (no state change)
   - Off-diagonal: σ^x terms (spin flip)

3. **Diagonalization**: Use LAPACK (dsyev) to find eigenvalues/vectors

4. **Observables**:
   - Ground state energy: E_0 = λ_min
   - Magnetization: ⟨ψ_0|σ^z|ψ_0⟩
   - Gap: Δ = λ_1 - λ_0

### Implementation Details

```c
// Basis state to integer
int state_to_int(int *spins, int N);

// Check if bit i is set
int get_bit(int state, int i);

// Flip bit i
int flip_bit(int state, int i);

// Build Hamiltonian matrix
void build_hamiltonian(double *H, int N, double J, double Gamma);

// Compute σ^z expectation
double magnetization_z(double *eigenvector, int N);
```

### Limitations

- **Memory**: Requires (2^N)^2 × 8 bytes
  - N=10: ~8 MB
  - N=15: ~8 GB
  - N=20: ~8 TB (infeasible)
- **Time**: O(N^3) for diagonalization, N = 2^N_spins
- **Practical limit**: N ≤ 20 spins

## 2D/3D Quantum Monte Carlo

### Suzuki-Trotter Decomposition

Map quantum d-dimensional system to classical (d+1)-dimensional system:
- Extra dimension: Imaginary time τ ∈ [0, β]
- Discretize: M time slices, Δτ = β/M
- 2D Quantum → 3D Classical
- 3D Quantum → 4D Classical

### Hamiltonian in Trotter Basis

```
H = H_z + H_x
H_z = -J Σ σ_i^z σ_j^z
H_x = -Γ Σ σ_i^x
```

Trotter approximation:
```
e^{-βH} ≈ (e^{-ΔτH_z} e^{-ΔτH_x})^M
```

### Stochastic Series Expansion (SSE)

1. Expand partition function in power series
2. Sample operator sequences using Metropolis
3. Measure observables from configurations
4. Loop update algorithm for efficiency

### Path Integral Monte Carlo (PIMC)

1. Represent spins as worldlines in space-time
2. Sample worldline configurations
3. Periodic boundary in imaginary time: s(τ=0) = s(τ=β)
4. Measure local and non-local observables

## Critical Behavior

### 1D Transverse Field Ising

- **Γ_c ≈ 1.0** (for J=1)
- **Critical exponents**: Same as 2D classical Ising
  - β = 1/8, γ = 7/4, ν = 1
- **Gap closes**: Δ ∝ |Γ - Γ_c|^{νz} where z=1

### 2D/3D Transverse Field Ising

- **2D**: Γ_c ≈ 3.044 (same universality as 3D classical)
- **3D**: Γ_c ≈ 5.70 (same universality as 4D classical)

## Finite Size Scaling

Finite size scaling (FSS) extracts critical exponents and precise critical points from finite systems.

### Scaling Theory

Near a quantum critical point, observables follow universal scaling forms:

**Gap scaling**:
```
Δ(Γ, N) = N^(-z) f_Δ((Γ - Γ_c) N^(1/ν))
```

**Magnetization scaling**:
```
M(Γ, N) = N^(-β/ν) f_M((Γ - Γ_c) N^(1/ν))
```

where:
- ν: correlation length exponent
- z: dynamic exponent
- β: order parameter exponent
- f_Δ, f_M: universal scaling functions

### Data Collapse

When plotted as:
- x-axis: (Γ - Γ_c) × N^(1/ν)
- y-axis: Δ × N^z or M × N^(β/ν)

Data from different system sizes should collapse onto a single curve.

### 1D Critical Exponents

For the 1D transverse field Ising model:
- ν = 1.0 (correlation length)
- z = 1.0 (dynamic)
- β = 0.125 (magnetization, same as 2D classical Ising)

### Running FSS Analysis

1. **Generate data** for multiple system sizes:
   ```bash
   ./finite_size_scaling.sh > fss_data.txt
   ```
   Default: N = 6, 8, 10, 12, 14, 16; Γ = 0.5 to 1.5

2. **Analyze and plot**:
   ```bash
   python3 analyze_finite_scaling.py fss_data.txt
   ```
   Generates:
   - Gap vs Γ for each N
   - Gap scaling: Δ ~ N^(-z) at Γ_c
   - Data collapse plots
   - Critical exponent extraction

### Expected Results

- **Critical point**: Γ_c ≈ 1.0 (from gap minimum)
- **Gap at Γ_c**: Δ ∝ N^(-1) (straight line on log-log plot)
- **Data collapse**: All curves merge when properly scaled
- **Fitted z ≈ 1.0**: Confirms theoretical prediction

## Temperature Dependence

- **T → 0**: Pure quantum phase transition at Γ_c
- **T > 0**: Crossover from quantum to thermal behavior
- **Finite-T critical line**: T_c(Γ) in (Γ, T) phase diagram

## Output Format

### 1D Exact Diagonalization
```
Gamma  E_0  M_z  Gap
```

### QMC
```
Gamma  M_z  M_x  E  chi  C
```

## Build Commands

### Compilation

**1D Exact Diagonalization** (requires LAPACK):
```bash
# macOS
gcc -o qising1d qising1d.c -lm -framework Accelerate

# Linux
gcc -o qising1d qising1d.c -lm -llapack -lblas

# Windows
# Use precompiled LAPACK or Intel MKL
```

**2D/3D Quantum Monte Carlo** (no dependencies):
```bash
gcc -o qising2d_qmc qising2d_qmc.c -lm
gcc -o qising3d_qmc qising3d_qmc.c -lm
```

### Running Simulations

**Single point**:
```bash
./qising1d 12 0.5              # N=12 spins, Γ=0.5
./qising2d_qmc 16 3.0 10.0     # 16×16 lattice, Γ=3.0, β=10
./qising3d_qmc 8 5.5 10.0      # 8×8×8 lattice, Γ=5.5, β=10
```

**Phase transition scan**:
```bash
./scan_phase_transition.sh > phase_scan.txt
```
This script scans Γ from 0 to 2.5 with step 0.05 for N=12 system.

**Visualization**:
```bash
python3 plot_quantum_transition.py phase_scan.txt
```
Generates `quantum_phase_transition.png` with 4-panel plot showing E₀, magnetizations, gap, and critical scaling.

## Testing

Test suite should verify:
- Hamiltonian hermiticity
- High-Γ limit: Polarized along x, M_z → 0
- Low-Γ limit: Polarized along z, M_z → 1
- Gap closure at Γ_c
- QMC: Detailed balance, correct classical limit

## Key Differences from Classical Ising

1. **Ground state**: Quantum superposition, not simple ↑↑↑... or ↓↓↓...
2. **Phase transition**: At T=0, tuned by Γ (not by T)
3. **Observable**: ⟨σ^x⟩ non-zero due to quantum fluctuations
4. **Dimensionality**: Quantum d-D maps to classical (d+1)-D
