#!/bin/bash
# Finite size scaling analysis for 1D quantum Ising model
# Runs multiple system sizes to extract critical exponents

# System sizes to simulate
SIZES="6 8 10 12 14 16"

# Transverse field range (around critical point Γ_c ≈ 1.0)
GAMMA_MIN=0.5
GAMMA_MAX=1.5
GAMMA_STEP=0.02

echo "# Finite Size Scaling: 1D Quantum Ising Model"
echo "# Scanning Γ from $GAMMA_MIN to $GAMMA_MAX"
echo "# System sizes: $SIZES"
echo "#"
echo "# N  Gamma  E_0  M_z  M_x  Gap"

for N in $SIZES; do
    echo "# Starting N=$N" >&2
    for gamma in $(seq $GAMMA_MIN $GAMMA_STEP $GAMMA_MAX); do
        ./qising1d $N $gamma
    done
    echo "" # Blank line between different system sizes
done

echo "# Finite size scaling scan complete" >&2
