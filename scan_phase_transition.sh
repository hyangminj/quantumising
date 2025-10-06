#!/bin/bash
# Scan quantum phase transition in 1D transverse field Ising model

N=12

echo "# Scanning 1D Quantum Ising phase transition (N=$N)"
echo "# Gamma  E_0  M_z  M_x  Gap"

for gamma in $(seq 0 0.05 2.5); do
    ./qising1d $N $gamma
done
