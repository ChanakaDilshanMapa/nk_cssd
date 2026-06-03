export Foo, Fvv, Fov, res_singles
export Loo, Lvv, Woooo, Wvoov, Wvovo, Wvvvv, res_doubles

# I put the singles intermediates below

function Foo(t1, t2, fmo, moeris)
    nocc = size(t1, 1)
    foo = fmo[1:nocc, 1:nocc]
    eris_ovov = moeris[1:nocc, nocc+1:end, 1:nocc, nocc+1:end]
    @tensor Fki[k, i] := 2 * eris_ovov[k, c, l, d] * t2[i, l, c, d]
    @tensor Fki[k, i] -= eris_ovov[k, d, l, c] * t2[i, l, c, d]
    @tensor Fki[k, i] += 2 * eris_ovov[k, c, l, d] * t1[i, c] * t1[l, d]
    @tensor Fki[k, i] -= eris_ovov[k, d, l, c] * t1[i, c] * t1[l, d]
    return Fki + foo
end

function Fvv(t1, t2, fmo, moeris)
    nocc = size(t1, 1)
    fvv = fmo[nocc+1:end, nocc+1:end]
    eris_ovov = moeris[1:nocc, nocc+1:end, 1:nocc, nocc+1:end]
    @tensor Fac[a, c] := -2 * eris_ovov[k, c, l, d] * t2[k, l, a, d]
    @tensor Fac[a, c] += eris_ovov[k, d, l, c] * t2[k, l, a, d]
    @tensor Fac[a, c] -= 2 * eris_ovov[k, c, l, d] * t1[k, a] * t1[l, d]
    @tensor Fac[a, c] += eris_ovov[k, d, l, c] * t1[k, a] * t1[l, d]
    return Fac + fvv
end

function Fov(t1, fmo, moeris)
    nocc = size(t1, 1)
    fov = fmo[1:nocc, nocc+1:end]
    eris_ovov = moeris[1:nocc, nocc+1:end, 1:nocc, nocc+1:end]
    @tensor Fkc[k, c] := 2 * eris_ovov[k, c, l, d] * t1[l, d]
    @tensor Fkc[k, c] -= eris_ovov[k, d, l, c] * t1[l, d]
    return Fkc + fov
end

# I put the doubles intermediates below

function Loo(t1, t2, fmo, moeris)
    nocc = size(t1, 1)
    fov = fmo[1:nocc, nocc+1:end]
    eris_ovoo = moeris[1:nocc, nocc+1:end, 1:nocc, 1:nocc]

    Lki = Foo(t1, t2, fmo, moeris)
    @tensor Lki[k,i] += fov[k,c] * t1[i,c]
    @tensor Lki[k,i] += 2 * eris_ovoo[l,c,k,i] * t1[l,c]
    @tensor Lki[k,i] -= eris_ovoo[k,c,l,i] * t1[l,c]

    return Lki
end

function Lvv(t1, t2, fmo, moeris)
    nocc = size(t1, 1)
    fov = fmo[1:nocc, nocc+1:end]
    eris_ovvv = moeris[1:nocc, nocc+1:end, nocc+1:end, nocc+1:end]
    
    Lac = Fvv(t1, t2, fmo, moeris)
    @tensor Lac[a,c] -= fov[k,c] * t1[k,a]
    @tensor Lac[a,c] += 2 * eris_ovvv[k,d,a,c] * t1[k,d]
    @tensor Lac[a,c] -= eris_ovvv[k,c,a,d] * t1[k,d]

    return Lac
end

function Woooo(t1, t2, moeris)
    nocc = size(t1, 1)
    eris_ovoo = moeris[1:nocc, nocc+1:end, 1:nocc, 1:nocc]
    eris_ovov = moeris[1:nocc, nocc+1:end, 1:nocc, nocc+1:end]    
    eris_oooo = moeris[1:nocc, 1:nocc, 1:nocc, 1:nocc]
    
    @tensor Wklij[k,l,i,j] := eris_ovoo[l,c,k,i] * t1[j,c]
    @tensor Wklij[k,l,i,j] += eris_ovoo[k,c,l,j] * t1[i,c]
    @tensor Wklij[k,l,i,j] += eris_ovov[k,c,l,d] * t2[i,j,c,d]
    @tensor Wklij[k,l,i,j] += eris_ovov[k,c,l,d] * t1[i,c] * t1[j,d]
    Wklij .+= permutedims(eris_oooo,(1,3,2,4))

    return Wklij
end

function Wvvvv(t1, moeris)
    nocc = size(t1, 1)
    eris_ovvv = moeris[1:nocc, nocc+1:end, nocc+1:end, nocc+1:end]
    eris_vvvv = moeris[nocc+1:end, nocc+1:end, nocc+1:end, nocc+1:end]

    @tensor Wabcd[a,b,c,d] := eris_ovvv[k,d,a,c] * -t1[k,b]
    @tensor Wabcd[a,b,c,d] -= eris_ovvv[k,c,b,d] * t1[k,a]
    Wabcd .+= permutedims(eris_vvvv,(1,3,2,4))

    return Wabcd
end

function Wvoov(t1, t2, moeris)
    nocc = size(t1, 1)
    eris_ovvv = moeris[1:nocc, nocc+1:end, nocc+1:end, nocc+1:end]
    eris_ovoo = moeris[1:nocc, nocc+1:end, 1:nocc, 1:nocc]
    eris_ovvo = moeris[1:nocc, nocc+1:end, nocc+1:end, 1:nocc]
    eris_ovov = moeris[1:nocc, nocc+1:end, 1:nocc, nocc+1:end]
    

    @tensor Wakic[a,k,i,c] := eris_ovvv[k,c,a,d] * t1[i,d]
    @tensor Wakic[a,k,i,c] -= eris_ovoo[k,c,l,i] * t1[l,a]
    Wakic .+= permutedims(eris_ovvo,(3,1,4,2))
    @tensor Wakic[a,k,i,c] -= 0.5 * eris_ovov[l,d,k,c] * t2[i,l,d,a]
    @tensor Wakic[a,k,i,c] -= 0.5 * eris_ovov[l,c,k,d] * t2[i,l,a,d]
    @tensor Wakic[a,k,i,c] -= eris_ovov[l,d,k,c] * t1[i,d] * t1[l,a]
    @tensor Wakic[a,k,i,c] += eris_ovov[l,d,k,c] * t2[i,l,a,d]

    return Wakic
end

function Wvovo(t1, t2, moeris)
    nocc = size(t1, 1)
    eris_ovvv = moeris[1:nocc, nocc+1:end, nocc+1:end, nocc+1:end]
    eris_ovoo = moeris[1:nocc, nocc+1:end, 1:nocc, 1:nocc]
    eris_oovv = moeris[1:nocc, 1:nocc, nocc+1:end, nocc+1:end]
    eris_ovov = moeris[1:nocc, nocc+1:end, 1:nocc, nocc+1:end]
    

    @tensor Wakci[a,k,c,i] := eris_ovvv[k,d,a,c] * t1[i,d]
    @tensor Wakci[a,k,c,i] -= eris_ovoo[l,c,k,i] * t1[l,a]
    Wakci .+= permutedims(eris_oovv,(3,1,4,2))
    @tensor Wakci[a,k,c,i] -= 0.5 * eris_ovov[l,c,k,d] * t2[i,l,d,a]
    @tensor Wakci[a,k,c,i] -= eris_ovov[l,c,k,d] * t1[i,d] * t1[l,a]

    return Wakci
end

# Here, I put CCSD singles residual equation.

function res_singles(fmo, moeris, t1, t2)

    nocc = size(t1,1)

    f_ov = fmo[1:nocc, nocc+1:end]

    F_oo = Foo(t1, t2, fmo, moeris)
    F_vv = Fvv(t1, t2, fmo, moeris)
    F_ov = Fov(t1, fmo, moeris)

    V_ovvo = moeris[1:nocc, nocc+1:end, nocc+1:end, 1:nocc]
    V_oovv = moeris[1:nocc, 1:nocc, nocc+1:end, nocc+1:end]
    V_ovvv = moeris[1:nocc, nocc+1:end, nocc+1:end, nocc+1:end]
    V_ooov = moeris[1:nocc, 1:nocc, 1:nocc, nocc+1:end]

    r1 = conj.(f_ov)

    @tensor r1[i,a] += -2 * f_ov[k,c] * t1[k,a] * t1[i,c]

    @tensor r1[i,a] += F_vv[a,c] * t1[i,c]

    @tensor r1[i,a] += -F_oo[k,i] * t1[k,a]

    @tensor r1[i,a] += 2 * F_ov[k,c] * t2[k,i,c,a]

    @tensor r1[i,a] += -F_ov[k,c] * t2[i,k,c,a]

    @tensor r1[i,a] += F_ov[k,c] * t1[i,c] * t1[k,a]

    @tensor r1[i,a] += 2 * V_ovvo[k,c,a,i] * t1[k,c]

    @tensor r1[i,a] += -V_oovv[k,i,a,c] * t1[k,c]

    @tensor r1[i,a] += 2 * V_ovvv[k,d,a,c] * t2[i,k,c,d]

    @tensor r1[i,a] += -V_ovvv[k,c,a,d] * t2[i,k,c,d]

    @tensor r1[i,a] += 2 * V_ovvv[k,d,a,c] * t1[k,d] * t1[i,c]

    @tensor r1[i,a] += -V_ovvv[k,c,a,d] * t1[k,d] * t1[i,c]

    @tensor r1[i,a] += -2 * V_ooov[k,i,l,c] * t2[k,l,a,c]

    @tensor r1[i,a] += V_ooov[l,i,k,c] * t2[k,l,a,c]

    @tensor r1[i,a] += -2 * V_ooov[k,i,l,c] * t1[l,c] * t1[k,a]

    @tensor r1[i,a] += V_ooov[l,i,k,c] * t1[l,c] * t1[k,a]

    return r1
end

# Here, I put CCSD doubles residual equation.

function res_doubles(fmo, moeris, t1, t2)
    nocc = size(t1, 1)
    eris_oovv = moeris[1:nocc, 1:nocc, nocc+1:end, nocc+1:end]
    eris_ovvv = moeris[1:nocc, nocc+1:end, nocc+1:end, nocc+1:end]
    eris_ovvo = moeris[1:nocc, nocc+1:end, nocc+1:end, 1:nocc]
    eris_ooov = moeris[1:nocc, 1:nocc, 1:nocc, nocc+1:end]
    eris_ovov = moeris[1:nocc, nocc+1:end, 1:nocc, nocc+1:end]

    L_oo = Loo(t1, t2, fmo, moeris)
    L_vv = Lvv(t1, t2, fmo, moeris)

    W_oooo = Woooo(t1, t2, moeris)
    W_voov = Wvoov(t1, t2, moeris)
    W_vovo = Wvovo(t1, t2, moeris)
    W_vvvv = Wvvvv(t1, moeris)

    @tensor r2 = permutedims(conj.(eris_ovov), (1, 3, 2, 4))
    
    tau = similar(t2)
    @tensor tau[i,j,a,b] := t2[i,j,a,b] + t1[i,a] * t1[j,b]

    @tensor r2[i,j,a,b] += W_oooo[k,l,i,j] * tau[k,l,a,b]

    @tensor r2[i,j,a,b] += W_vvvv[a,b,c,d] * tau[i,j,c,d]

    tmp = similar(t2)
    @tensor tmp[i,j,a,b] := L_vv[a,c] * t2[i,j,c,b]
    r2 .+= tmp .+ permutedims(tmp, (2,1,4,3))

    @tensor tmp[i,j,a,b] := L_oo[k,i] * t2[k,j,a,b]
    r2 .-= tmp .+ permutedims(tmp, (2,1,4,3))

    @tensor tmp[i,j,a,b] := 2 * W_voov[a,k,i,c] * t2[k,j,c,b]
    @tensor tmp[i,j,a,b] -= W_vovo[a,k,c,i] * t2[k,j,c,b]
    r2 .+= tmp .+ permutedims(tmp, (2,1,4,3))

    @tensor tmp[i,j,a,b] := W_voov[a,k,i,c] * t2[k,j,b,c]
    r2 .-= tmp .+ permutedims(tmp, (2,1,4,3))

    @tensor tmp[i,j,a,b] := W_vovo[b,k,c,i] * t2[k,j,a,c]
    r2 .-= tmp .+ permutedims(tmp, (2,1,4,3))

    @tensor tmp2[a,b,i,c] := eris_oovv[k,i,b,c] * -t1[k,a]
    tmp2 .+= permutedims(conj.(eris_ovvv), (2, 4, 1, 3))
    @tensor tmp[i,j,a,b] := tmp2[a,b,i,c] * t1[j,c]
    r2 .+= tmp .+ permutedims(tmp, (2,1,4,3))

    @tensor tmp2[a,k,i,j] := eris_ovvo[k,c,a,i] * t1[j,c]
    tmp2 .+= permutedims(conj.(eris_ooov), (4, 2, 3, 1))
    @tensor tmp[i,j,a,b] := tmp2[a,k,i,j] * t1[k,b]
    r2 .-= tmp .+ permutedims(tmp, (2,1,4,3))

    return r2
end

