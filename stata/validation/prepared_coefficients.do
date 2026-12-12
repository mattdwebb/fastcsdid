version 16
clear all
set more off
set type double
adopath ++ ".."
run "../fastcsdid.ado"
import delimited "frozen/fixture.csv", clear
tempname b se jk M J
foreach method in none reg ipw dr {
    local cov
    if "`method'"!="none" local cov covariates(x z)
    foreach control in never not_yet {
        forvalues weighted=0/1 {
            local weight
            if `weighted' local weight weights(w)
            quietly fastcsdid y, time(time) gvar(g) cluster(cluster) method(`method') control(`control') `cov' `weight' jackknife
            scalar `b'=_b[ATT]
            scalar `se'=e(native_se)
            scalar `jk'=e(jk_se)
            matrix `M'=e(attgt)
            matrix `J'=e(deleted)
            quietly fastcsdid y, time(time) gvar(g) cluster(cluster) method(`method') control(`control') `cov' `weight' pointonly jackknife
            assert abs(_b[ATT]-scalar(`b'))<1e-10
            assert abs(e(jk_se)-scalar(`jk'))<1e-10
            assert missing(e(native_se)) & e(point_only)==1
            mata: assert(max(abs(st_matrix("`M'")-st_matrix("e(attgt)")))<1e-10)
            mata: assert(max(abs(st_matrix("`J'")-st_matrix("e(deleted)")))<1e-10)
            mata: Z=st_data(.,tokens("y time g cluster w x z"))
            if !`weighted' mata: Z[,5]=J(rows(Z),1,1)
            if "`method'"=="none" mata: Z=Z[,1..5]
            mata: fcs_delete_support(Z,"`method'","`control'",0,.,MM=.,"changing",DD=.,SS=.)
            mata: assert(rows(DD)==12 & all(DD[,3]:==0)); assert(max(abs(DD[,2]-st_matrix("`J'")))<1e-10)
            mata: assert(rows(SS)>0)
        }
    }
}

// A disappearing cohort retains its supported aggregate under changing support.
preserve
drop if inlist(cluster,2,3,4)
mata:
Z=st_data(.,tokens("y time g cluster w x z"))
fcs_delete_support(Z,"dr","never",0,.,MM=.,"changing",DD=.,SS=.)
assert(rows(DD)==9 & all(DD[,3]:==0))
assert(any(DD[,4]:==1))
fcs_delete_support(Z,"dr","never",0,.,MM=.,"fixed",DD=.,SS=.)
assert(rows(DD)==9 & any(DD[,3]:==3))
end
restore

// Every alternative recomputes the nonlinear nuisance models. The coefficient
// kernel and native calculation must return the same cell estimates.
mata:
Z=st_data(.,tokens("y time g cluster w x z"))
ids=uniqrows(sort(Z[,4],1)); a=J(rows(ids),1,0)
for(i=1;i<=rows(ids);i++) a[i]=select(Z[,3],Z[,4]:==ids[i])[1]
for(draw=0;draw<5;draw++) {
    labels=a[mod((0..rows(ids)-1):+draw,rows(ids))':+1]
    for(i=1;i<=rows(ids);i++) Z[selectindex(Z[,4]:==ids[i]),3]=J(sum(Z[,4]:==ids[i]),1,labels[i])
    fcs_point(Z,"dr","not_yet",0,.,M=.,A=.,IF=.,CV=.,0)
    fcs_point_estimate(Z,"dr","not_yet",0,.,PM=.,PA=.,0)
    assert(max(abs(M-PM))<1e-10 & abs(A[1,3]-PA[1,3])<1e-10)
}
// Explicitly transformed outcomes bind fresh primitives.
Z[,1]=Z[,1]-.7:*(Z[,3]:>0):*(Z[,2]:>=Z[,3])
fcs_point(Z,"dr","never",0,.,M=.,A=.,IF=.,CV=.,0)
fcs_point_estimate(Z,"dr","never",0,.,PM=.,PA=.,0)
assert(max(abs(M-PM))<1e-10 & abs(A[1,3]-PA[1,3])<1e-10)
// Rank failure and propensity separation cannot become successful coefficients.
Z[,7]=Z[,6]
fcs_point_estimate(Z,"dr","never",0,.,PM=.,PA=.,0)
assert(PA[1,3]>=.)
fcs_delete_support(Z,"dr","never",0,.,MM=.,"changing",DD=.,SS=.)
assert(rows(DD)==12 & all(DD[,3]:==1) & all(DD[,2]:>=.))
Z=st_data(.,tokens("y time g cluster w x z")); Z[,6]=Z[,3]:>0
fcs_point_estimate(Z,"ipw","never",0,.,PM=.,PA=.,0)
assert(PA[1,3]>=.)
// No treated group still returns every failed batch position.
Z[,3]=J(rows(Z),1,0)
fcs_delete_support(Z,"dr","never",0,.,MM=.,"changing",DD=.,SS=.)
assert(rows(DD)==12 & all(DD[,3]:==1))
end

import delimited "../../python/tests/fixtures/partial_deletion.csv", clear
mata:
Z=st_data(.,tokens("y time g cluster w x z"))
fcs_delete_support(Z,"dr","never",0,.,MM=.,"changing",DD=.,SS=.)
assert(rows(DD)==13 & all(DD[,3]:==0) & DD[13,4]==1)
assert(DD[13,5]>0 & DD[13,5]<rows(MM))
fcs_delete_support(select(Z,Z[,4]:!=13),"dr","never",0,.,MM=.,"changing",DD=.,SS=.)
assert(rows(DD)==12 & all(DD[,3]:==1))
end
display "FASTCSDID_PREPARED_COEFFICIENTS_PASS"
