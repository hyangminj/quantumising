# Quantum Ising Model Simulations

Quantum simulations of the transverse field Ising model in 1D, 2D, and 3D.

## Overview

The quantum Ising model includes quantum fluctuations through a transverse magnetic field, leading to quantum phase transitions at zero temperature.

### Hamiltonian

```
H = -J Σ σ_i^z σ_j^z - Γ Σ σ_i^x
```

where:
- J: Coupling constant (ferromagnetic interaction)
- Γ: Transverse field strength
- σ^z, σ^x: Pauli matrices

### Quantum Phase Transition

At T=0, the system undergoes a quantum phase transition at critical field Γ_c:
- **Γ << Γ_c**: Ordered phase (spins aligned along z)
- **Γ >> Γ_c**: Disordered phase (spins aligned along x)
- **Γ = Γ_c**: Quantum critical point

## Implementations

### 1D: Exact Diagonalization

- **qising1d.c**: Full Hamiltonian diagonalization for small systems (N ≤ 20)
- **Method**: Direct matrix diagonalization using LAPACK
- **Critical field**: Γ_c ≈ 1.0 (for J=1)
- **Output**: Ground state energy, magnetization, gap

### 2D/3D: Quantum Monte Carlo

- **qising2d_qmc.c**: 2D transverse field Ising model (Stochastic Series Expansion)
- **qising3d_qmc.c**: 3D transverse field Ising model (Path Integral Monte Carlo)
- **Method**: Suzuki-Trotter decomposition + Metropolis sampling
- **Temperature**: Finite-T quantum phase transition

## Critical Fields

| Dimension | Γ_c/J | Method |
|-----------|-------|--------|
| 1D | ~1.0 | Exact diagonalization |
| 2D | ~3.044 | Quantum Monte Carlo |
| 3D | ~5.70 | Quantum Monte Carlo |

## Compilation

### 1D (requires LAPACK)

```bash
# macOS
gcc -o qising1d qising1d.c -lm -framework Accelerate

# Linux
gcc -o qising1d qising1d.c -lm -llapack -lblas
```

### 2D/3D (no external dependencies)

```bash
gcc -o qising2d_qmc qising2d_qmc.c -lm
gcc -o qising3d_qmc qising3d_qmc.c -lm
```

## Usage

### Basic Simulations

```bash
# 1D exact diagonalization (N spins, Γ transverse field)
./qising1d 12 0.5    # N=12, Γ=0.5

# Scan over Γ for phase transition
for gamma in $(seq 0 0.1 2); do
    ./qising1d 12 $gamma
done

# 2D/3D Quantum Monte Carlo (N lattice size, Γ field, β inverse temperature)
./qising2d_qmc 16 3.0 10.0   # 16×16 lattice, Γ=3.0, β=10
./qising3d_qmc 8 5.5 10.0    # 8×8×8 lattice, Γ=5.5, β=10
```

### Phase Transition Analysis

```bash
# Run phase transition scan for single system size
./scan_phase_transition.sh > phase_scan.txt

# Visualize results
python3 plot_quantum_transition.py phase_scan.txt
# Output: quantum_phase_transition.png
```

### Finite Size Scaling Analysis

Finite size scaling (FSS) extracts precise critical points and critical exponents by analyzing multiple system sizes.

```bash
# Generate FSS data for N = 6, 8, 10, 12, 14, 16
./finite_size_scaling.sh > fss_data.txt

# Analyze and create data collapse plots
python3 analyze_finite_scaling.py fss_data.txt
# Output: finite_size_scaling.png
```

**What FSS reveals:**
- Precise critical field Γ_c from gap minimum
- Critical exponent z from gap scaling: Δ ~ N^(-z)
- Data collapse verification of scaling theory
- Confirmation of universality class

**Expected results for 1D:**
- Γ_c ≈ 1.0 (quantum critical point)
- z ≈ 1.0 (dynamic exponent)
- ν ≈ 1.0 (correlation length exponent)
- β ≈ 0.125 (magnetization exponent)

## Output Format

### 1D Exact Diagonalization
```
Γ  E_0  M_z  Gap
```

### 2D/3D Quantum Monte Carlo
```
Γ  M_z  M_x  E  χ  C
```

## Physics Notes

### Quantum vs Classical

- **Classical Ising**: Thermal phase transition at finite T_c
- **Quantum Ising**: Quantum phase transition at T=0, tuned by Γ/J

### Universality Classes

- **1D Quantum Ising** = **2D Classical Ising** (same universality class)
- **2D Quantum Ising** = **3D Classical Ising**
- **3D Quantum Ising** = **4D Classical Ising**

This is due to the mapping of quantum time to an extra spatial dimension (Suzuki-Trotter).

### Observables

- **⟨σ^z⟩**: Magnetization along z (order parameter)
- **⟨σ^x⟩**: Magnetization along x (quantum fluctuations)
- **Gap**: Energy difference between ground and first excited state

## References

- Sachdev, "Quantum Phase Transitions" (2011)
- Suzuki, "Quantum Monte Carlo Methods in Condensed Matter Physics" (1993)
- Pfeuty, "The one-dimensional Ising model with a transverse field", Ann. Phys. 57, 79 (1970)
