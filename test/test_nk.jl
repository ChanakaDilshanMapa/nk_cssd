using Revise, nk_ccsd, Test, NPZ, LinearAlgebra

pkg_root = dirname(dirname(pathof(nk_ccsd)));
base_dir = joinpath(pkg_root, "test/data/lih_sto3g");

fmo = npzread(joinpath(base_dir, "fockmo.npy"));
moeris = npzread(joinpath(base_dir, "eri_mo.npy"));
t1    = npzread(joinpath(base_dir, "t1.npy"));
t2    = npzread(joinpath(base_dir, "t2.npy"));
t2_mp2 = npzread(joinpath(base_dir, "t2_mp2.npy"));

nocc = size(t1, 1);
nvir = size(t1, 2);

i_guess_t1 = zeros(size(t1));
i_guess_t2 = t2_mp2;
t0 = pack_amplitudes(i_guess_t1, i_guess_t2);

F(x) = ccsd_residual(x, fmo, moeris, nocc, nvir)

xsol = newton_krylov(
    F,
    t0;
    n_tol = 1e-8,
    m = 5,
    max_iter = 50
);

t1_sol, t2_sol = unpack_amplitudes(
    xsol,
    nocc,
    nvir
);

@test norm(t1_sol - t1) < 1e-6
@test norm(t2_sol - t2) < 1e-6