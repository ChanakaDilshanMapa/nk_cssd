export P1_inv_action, P2_inv_action

function P1_inv_action(fmo, delt1)
    nocc = size(delt1, 1)
    foo = fmo[1:nocc, 1:nocc]
    fvv = fmo[nocc+1:end, nocc+1:end]

    @tensor Pdelt1[i,a] := fvv[a,c] * delt1[i,c] - foo[k,i] * delt1[k,a]
    
    return vec(Pdelt1)
end

function P2_inv_action(fmo, delt2)
    nocc = size(delt2, 1)
    foo = fmo[1:nocc, 1:nocc]
    fvv = fmo[nocc+1:end, nocc+1:end]

    @tensor Pdelt2[i,j,a,b] := fvv[a,c] * delt2[i,j,c,b] + fvv[b,d] * delt2[i,j,a,d] - foo[i,k] * delt2[k,j,a,b] - foo[j,l] * delt2[i,l,a,b]
    
    return vec(Pdelt2)
end