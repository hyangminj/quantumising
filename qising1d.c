#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

// LAPACK routine for symmetric eigenvalue problem
extern void dsyev_(char* jobz, char* uplo, int* n, double* a, int* lda,
                   double* w, double* work, int* lwork, int* info);

// Bit manipulation utilities
static inline int get_bit(int state, int pos) {
    return (state >> pos) & 1;
}

static inline int flip_bit(int state, int pos) {
    return state ^ (1 << pos);
}

// Count number of aligned pairs
int count_aligned_pairs(int state, int N) {
    int count = 0;
    for (int i = 0; i < N - 1; i++) {
        int si = get_bit(state, i) ? 1 : -1;
        int sj = get_bit(state, i + 1) ? 1 : -1;
        if (si == sj) count++;
    }
    // Periodic boundary condition
    int s0 = get_bit(state, 0) ? 1 : -1;
    int sN = get_bit(state, N - 1) ? 1 : -1;
    if (s0 == sN) count++;
    return count;
}

// Build Hamiltonian matrix
void build_hamiltonian(double *H, int N, double J, double Gamma) {
    int dim = 1 << N;  // 2^N

    // Initialize to zero
    memset(H, 0, dim * dim * sizeof(double));

    for (int i = 0; i < dim; i++) {
        // Diagonal: -J Σ σ_i^z σ_{i+1}^z
        // σ^z eigenvalue: +1 for spin up, -1 for spin down
        double diag = 0.0;
        for (int site = 0; site < N; site++) {
            int next_site = (site + 1) % N;
            int si = get_bit(i, site) ? 1 : -1;
            int sj = get_bit(i, next_site) ? 1 : -1;
            diag -= J * si * sj;
        }
        H[i * dim + i] = diag;

        // Off-diagonal: -Γ Σ σ_i^x
        // σ^x flips the spin
        for (int site = 0; site < N; site++) {
            int j = flip_bit(i, site);
            H[i * dim + j] -= Gamma;
        }
    }
}

// Compute magnetization <ψ|σ^z|ψ>
double magnetization_z(double *eigenvector, int N) {
    int dim = 1 << N;
    double mz = 0.0;

    for (int i = 0; i < dim; i++) {
        double amp = eigenvector[i];
        // Compute total magnetization for this basis state
        double sz_total = 0.0;
        for (int site = 0; site < N; site++) {
            int spin = get_bit(i, site) ? 1 : -1;
            sz_total += spin;
        }
        mz += amp * amp * sz_total;
    }

    return mz / N;  // Per site
}

// Compute <ψ|σ^x|ψ> for site 0
double magnetization_x(double *eigenvector, int N) {
    int dim = 1 << N;
    double mx = 0.0;

    for (int i = 0; i < dim; i++) {
        for (int site = 0; site < N; site++) {
            int j = flip_bit(i, site);
            mx += eigenvector[i] * eigenvector[j];
        }
    }

    return mx / N;  // Per site
}

int main(int argc, char *argv[]) {
    if (argc != 3) {
        fprintf(stderr, "Usage: %s N Gamma\n", argv[0]);
        fprintf(stderr, "  N: number of spins (max ~20)\n");
        fprintf(stderr, "  Gamma: transverse field strength\n");
        return 1;
    }

    int N = atoi(argv[1]);
    double Gamma = atof(argv[2]);
    double J = 1.0;

    if (N <= 0 || N > 20) {
        fprintf(stderr, "Error: N must be in range 1-20\n");
        return 1;
    }

    int dim = 1 << N;  // 2^N
    fprintf(stderr, "# 1D Quantum Ising Model (Exact Diagonalization)\n");
    fprintf(stderr, "# N=%d spins, dim=%d, Gamma=%.4f\n", N, dim, Gamma);

    // Allocate Hamiltonian matrix (stored in column-major for LAPACK)
    double *H = (double *)malloc(dim * dim * sizeof(double));
    if (!H) {
        fprintf(stderr, "Error: Failed to allocate %d MB\n",
                (int)(dim * dim * sizeof(double) / 1024 / 1024));
        return 1;
    }

    // Build Hamiltonian
    fprintf(stderr, "# Building Hamiltonian...\n");
    build_hamiltonian(H, N, J, Gamma);

    // Diagonalize using LAPACK
    fprintf(stderr, "# Diagonalizing...\n");
    double *eigenvalues = (double *)malloc(dim * sizeof(double));

    char jobz = 'V';  // Compute eigenvalues and eigenvectors
    char uplo = 'U';  // Upper triangle
    int lda = dim;
    int lwork = 3 * dim;
    double *work = (double *)malloc(lwork * sizeof(double));
    int info;

    dsyev_(&jobz, &uplo, &dim, H, &lda, eigenvalues, work, &lwork, &info);

    if (info != 0) {
        fprintf(stderr, "Error: LAPACK dsyev failed with info=%d\n", info);
        free(H);
        free(eigenvalues);
        free(work);
        return 1;
    }

    // Ground state is first eigenvector (column 0)
    double *ground_state = H;  // First column
    double E0 = eigenvalues[0];
    double E1 = eigenvalues[1];
    double gap = E1 - E0;

    // Compute observables
    double mz = magnetization_z(ground_state, N);
    double mx = magnetization_x(ground_state, N);

    // Output
    printf("# Gamma\tE_0\tM_z\tM_x\tGap\n");
    printf("%.6f\t%.8f\t%.6f\t%.6f\t%.8f\n", Gamma, E0, mz, mx, gap);

    // Cleanup
    free(H);
    free(eigenvalues);
    free(work);

    return 0;
}
