N=8192; X = randn(N,N);
X = X*X';
U = Matrix(cholesky(X).U);
@btime LAPACK.potri!('U', copy(U));
@btime potri2_blocked_parallel!('U', copy(U); bs_col=256, bs_row=256);
