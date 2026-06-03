using Revise, nk_ccsd, Test, NPZ, LinearAlgebra

pkg_root = dirname(dirname(pathof(nk_ccsd)));
base_dir = joinpath(pkg_root, "test/data/LiH_sto3g");

fmo = npzread(joinpath(base_dir, "fockmo.npy"));
moeris = npzread(joinpath(base_dir, "eri_mo.npy"));
t1    = npzread(joinpath(base_dir, "t1.npy"));
t2    = npzread(joinpath(base_dir, "t2.npy"));

r1 = res_singles(fmo, moeris, t1, t2);
@test norm(r1) < 1e-7

r2 = res_doubles(fmo, moeris, t1, t2);
@test norm(r2) < 1e-7