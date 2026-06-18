export pack_amplitudes, unpack_amplitudes, ccsd_residual

function pack_amplitudes(t1, t2)
    return vcat(vec(t1), vec(t2))
end

function unpack_amplitudes(t, nocc, nvir)
    nt1 = nocc * nvir

    t1 = reshape(view(t, 1:nt1), nocc, nvir)

    t2 = reshape(
        view(t, nt1+1:length(t)),
        nocc, nocc, nvir, nvir
    )

    return t1, t2
end

function ccsd_residual(t, fmo, moeris, nocc, nvir)

    t1, t2 = unpack_amplitudes(t, nocc, nvir)

    r1 = res_singles(fmo, moeris, t1, t2)
    r2 = res_doubles(fmo, moeris, t1, t2)

    return vcat(vec(r1), vec(r2))
end

# Here on I will write the prep function for the pnk_ccsd

export P_action, apply_Pinv

function P_action(delt, fmo, nocc, nvir)

    dt1, dt2 = unpack_amplitudes(delt, nocc, nvir)

    p1 = P1_inv_action(fmo, dt1)
    p2 = P2_inv_action(fmo, dt2)

    return pack_amplitudes(p1, p2)
end

function apply_Pinv(r, fmo, nocc, nvir, m)

    P = v -> P_action(v, fmo, nocc, nvir)

    return gmres(P, r, m)
end