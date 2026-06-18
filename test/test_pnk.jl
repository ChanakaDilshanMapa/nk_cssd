using Revise, nk_ccsd, Test, NPZ, LinearAlgebra

pkg_root = dirname(dirname(pathof(nk_ccsd)));
base_dir = joinpath(pkg_root, "test/data/C2H6_6-31g");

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

F(t) = ccsd_residual(t, fmo, moeris, nocc, nvir);

tsol_pnk = pnk(
    F,
    t0,
    fmo,
    nocc,
    nvir;
    n_tol = 1e-8,
    m_nk = 5,
    m_p = 25,
    max_iter = 50,
    purt = 1e-8
);

t1_sol_pnk, t2_sol_pnk = unpack_amplitudes(
    tsol_pnk,
    nocc,
    nvir
);

@test norm(t1_sol_pnk - t1) < 1e-6
@test norm(t2_sol_pnk - t2) < 1e-6
