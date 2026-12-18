# Matrix Inversion Using Cholesky Decomposition

*Co-authored by OpenAI Codex GPT-6.3 Astra*

## Table of Contents

- [Single-Threaded Implementation](#single-threaded-implementation)
  - [Algorithms](#algorithms)
  - [Computational Complexity](#computational-complexity)
  - [Key Computational Difference](#key-computational-difference)
- [Multi-Threaded Implementation](#multi-threaded-implementation)
- [GPU Implementation](#gpu-implementation)
- [Communication Complexity](#communication-complexity)
- [References](#references)

## Single-Threaded Implementation

The proposed implementation is based on the algorithm presented in [1] and its MATLAB implementation [2].

### Algorithms

Consider a Hermitian positive-definite matrix $A$ with Cholesky factorization $A=R^H R$, where $R$ is upper triangular. We consider three approaches to computing $X=A^{-1}$.

**1. LAPACK `POTRI`**

LAPACK computes the triangular inverse $V=R^{-1}$ using `TRTRI` and then evaluates $X=VV^H$ using `LAUUM`.

**2. Overlapping Conventional Implementation**

The overlapping implementation interleaves triangular inversion and multiplication by computing each block column of $X$ as soon as the requisite block columns of $V$ become available.

**3. Proposed Implementation (`POTRI2`)**

The proposed algorithm exploits the triangular structure of $R^{-H}$ and the Hermitian symmetry of $X$ to solve $RX=R^{-H}$ by backward substitution, thereby avoiding explicit triangular inversion. The optimized implementation processes entire block columns in place, storing the input and output in the upper and lower triangles of the same matrix, respectively.

### Computational Complexity

All three algorithms have the same leading-order arithmetic complexity. For a fixed block size, they require $\frac{2}{3}n^3+O(n^2)$ floating-point operations in real arithmetic and $\frac{8}{3}n^3+O(n^2)$ in complex arithmetic, where $n$ is the matrix order. These counts exclude the Cholesky factorization.

### Key Computational Difference

For each off-diagonal panel, `POTRI2` replaces the two triangular matrix multiplications (`TRMM`) of the overlapping conventional implementation with one general matrix multiplication (`GEMM`) of equivalent leading-order arithmetic cost. Combining this product with the existing panel update reduces the number of BLAS calls and can improve performance when `GEMM` achieves higher throughput than `TRMM`.

## Multi-Threaded Implementation

## GPU Implementation

## Communication Complexity

## References

[1] A. Krishnamoorthy and D. Menon, “Matrix inversion using Cholesky decomposition,” 2011. [arXiv:1111.4144](https://arxiv.org/abs/1111.4144).

[2] A. Krishnamoorthy, “Matrix inversion using Cholesky decomposition,” 2013. [MATLAB Central File Exchange](https://www.mathworks.com/matlabcentral/fileexchange/41957-matrix-inversion-using-cholesky-decomposition).
