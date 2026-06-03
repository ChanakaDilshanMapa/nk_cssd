export pack_amplitudes, unpack_amplitudes, ccsd_residual

function pack_amplitudes(t1, t2)
    return vcat(vec(t1), vec(t2))
end

function unpack_amplitudes(x, nocc, nvir)
    nt1 = nocc * nvir

    t1 = reshape(view(x, 1:nt1), nocc, nvir)

    t2 = reshape(
        view(x, nt1+1:length(x)),
        nocc, nocc, nvir, nvir
    )

    return t1, t2
end

function ccsd_residual(x, fmo, moeris, nocc, nvir)

    t1, t2 = unpack_amplitudes(x, nocc, nvir)

    r1 = res_singles(fmo, moeris, t1, t2)
    r2 = res_doubles(fmo, moeris, t1, t2)

    return vcat(vec(r1), vec(r2))
end